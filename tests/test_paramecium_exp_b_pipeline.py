"""Unit tests for Paramecium Exp B AWS pipeline & ParTIES bridge (`python3 -O` clean).

Zero AST `assert` statements anywhere in this test module.
"""
from __future__ import annotations

import ast
import contextlib
import gzip
import hashlib
import io
import json
import os
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    DEFAULT_LOCK_PATH,
    DEFAULT_SIZING_JSON_PATH,
    EXPECTED_MANIFEST_SHA256,
    filter_gff3_to_dev_only,
    load_paramecium_lock,
    verify_table_dev_only,
    verify_zero_vault_in_bam_header_or_reads,
    write_dev_bed_from_fasta_index,
)
from investigations.tree_of_life.paramecium_exp_b.parties_bridge import (
    EXPECTED_DEV_IESS,
    PARAMECIUMDB_MAC_51_FA_URL,
    build_deterministic_ena_fastq_urls,
    build_parties_cli_commands,
    compute_dev_flanking_coverage,
    derive_mac_ies_gff3_from_germline_gff3,
    normalize_ena_url,
    normalize_fasta_to_scaffold51,
    parse_flagstat_text,
    parse_ncbi_assembly_report,
    resolve_ena_fastq_urls,
    stage_paramecium_references,
    stream_fetch_with_hashes,
    verify_mac_ies_junction_parity,
)
from investigations.tree_of_life.paramecium_exp_b.run_exp_b_aws_pipeline import (
    B0_REP_RUNS,
    B0_RES_RUNS,
    B1_CORE_RUNS,
    ScratchDiskMonitor,
    build_dry_run_plan,
    is_run_already_verified,
    load_core_wgs_inventory,
    main as pipeline_main,
    resolve_mode_runs,
    sanitize_obj,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
EXPB_DIR = REPO_ROOT / "investigations" / "tree_of_life" / "paramecium_exp_b"


class TestParameciumExpBPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lock = load_paramecium_lock(DEFAULT_LOCK_PATH)
        cls.inventory = load_core_wgs_inventory(DEFAULT_SIZING_JSON_PATH)
        cls.sample_dev_scafs = sorted(cls.lock["dev_scaffolds"])[:3]
        cls.sample_vault_scafs = sorted(cls.lock["vault_final_scaffolds"])[:2]

    def test_cli_mode_run_list_resolution_and_exclusions(self) -> None:
        self.assertEqual(len(self.inventory), 8)
        r_res = resolve_mode_runs("b0-res", None, self.inventory)
        r_rep = resolve_mode_runs("b0-rep", None, self.inventory)
        r_core = resolve_mode_runs("b1-core", None, self.inventory)

        self.assertEqual(r_res, ["ERR2010816"])
        self.assertEqual(len(r_res), 1)
        self.assertEqual(tuple(r_rep), B0_REP_RUNS)
        self.assertEqual(len(r_rep), 3)
        self.assertEqual(tuple(r_core), B1_CORE_RUNS)
        self.assertEqual(len(r_core), 8)

        # Ensure 0 PRJEB12406, RNA, or DNase runs are in inventory or accepted by --runs.
        forbidden_runs = [
            "ERR1212638", "ERR1212639", "ERR1212640",  # PRJEB12406 duplicates
            "ERR12057011", "ERR12057012", "ERR12057053",  # PRJEB64685 mRNA/sRNA
            "ERR12057047", "ERR12057048", "ERR2798687",  # PGM DNase-seq
            "ERR2010818", "ERR2798681",  # Secondary cofactors
        ]
        for bad in forbidden_runs:
            self.assertNotIn(bad, self.inventory)
            with self.assertRaises(ValueError):
                resolve_mode_runs(None, [bad], self.inventory)

        # Explicit valid subset works and deduplicates while preserving order.
        sub = resolve_mode_runs(None, ["ERR12053504", "ERR2010816", "ERR12053504"], self.inventory)
        self.assertEqual(sub, ["ERR12053504", "ERR2010816"])

    def test_already_verified_run_skip_logic(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td)
            run_dir = out_dir / "ERR2010816"
            run_dir.mkdir(parents=True)
            tab_gz = run_dir / "ERR2010816.MIRET.tab.gz"
            tab_gz.write_bytes(b"synthetic-miret-payload")
            sha = hashlib.sha256(tab_gz.read_bytes()).hexdigest()
            manifest = {
                "status": "COMPLETED_VERIFIED",
                "run_accession": "ERR2010816",
                "lock_manifest_sha256": EXPECTED_MANIFEST_SHA256,
                "miret_ies_count": EXPECTED_DEV_IESS,
                "miret_vault_ies_count": 0,
                "output_files_sha256": {"ERR2010816.MIRET.tab.gz": sha},
            }
            (run_dir / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            self.assertTrue(is_run_already_verified(out_dir, "ERR2010816", EXPECTED_MANIFEST_SHA256))

            # Tampering with output file invalidates verified skip.
            tab_gz.write_bytes(b"tampered-payload")
            self.assertFalse(is_run_already_verified(out_dir, "ERR2010816", EXPECTED_MANIFEST_SHA256))

    def test_scaffold_name_normalization_caab_ct_nw_to_scaffold51(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            report = td_p / "assembly_report.txt"
            report.write_text(
                "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tLoc\tGenBank-Accn\tRel\tRefSeq-Accn\n"
                "scaffold_1\tunplaced-scaffold\tna\tna\tCAAB01000001.1\t=\tNW_001798955.1\n"
                "scaffold_10\tunplaced-scaffold\tna\tna\tCT867986.1\t=\tNW_001798956.1\n"
                "scaffold_100\tunplaced-scaffold\tna\tna\tCT867987.1\t=\tNW_001798957.1\n",
                encoding="utf-8",
            )
            acc_map = parse_ncbi_assembly_report(report)
            self.assertEqual(acc_map["CAAB01000001.1"], "scaffold51_1")
            self.assertEqual(acc_map["CAAB01000001"], "scaffold51_1")
            self.assertEqual(acc_map["CT867986.1"], "scaffold51_10")
            self.assertEqual(acc_map["NW_001798957.1"], "scaffold51_100")

            src_gz = td_p / "genomic.fna.gz"
            with gzip.open(src_gz, "wt", encoding="utf-8") as fh:
                fh.write(">CAAB01000001.1 Paramecium scaffold_1\nACGTACGT\n")
                fh.write(">CT867986.1 Paramecium scaffold_10\nTTTTAAAA\n")
                fh.write(">NW_001798957.1 Paramecium scaffold_100\nGGGGCCCC\n")

            dst_fa = td_p / "ptetraurelia_mac_51.fa"
            res = normalize_fasta_to_scaffold51(src_gz, dst_fa, acc_map, expected_scaffolds=3)
            self.assertEqual(res["n_scaffolds"], 3)
            self.assertEqual(res["total_bp"], 24)
            headers = [ln.strip() for ln in dst_fa.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
            self.assertEqual(headers, [">scaffold51_1", ">scaffold51_10", ">scaffold51_100"])

            # Unknown accession fails closed.
            bad_fa = td_p / "bad.fa"
            bad_fa.write_text(">ZZ999999.1 unknown contig\nACGT\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                normalize_fasta_to_scaffold51(bad_fa, td_p / "out_bad.fa", acc_map, expected_scaffolds=1)

    def test_derive_mac_ies_gff3_coordinate_parity(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            germ = td_p / "germ.gff3"
            seq1 = "TATTTTTTCGAAATTTTAGAACAAATTC"  # 28 bp
            seq2 = "TATATTAAAATTATTTCAGAACGATTT"   # 27 bp
            germ.write_text(
                "##gff-version 3\n"
                f"scaffold51_100_with_IES\tMICA\tinternal_eliminated_sequence\t218\t245\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.218;sequence={seq1}\n"
                f"scaffold51_100_with_IES\tMICA\tinternal_eliminated_sequence\t376\t402\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.348;sequence={seq2}\n",
                encoding="utf-8",
            )
            dst_mac = td_p / "mac.gff3"
            stats = derive_mac_ies_gff3_from_germline_gff3(germ, dst_mac, expected_total_iess=2)
            self.assertEqual(stats["n_ies_written"], 2)
            rows = [ln.split("\t") for ln in dst_mac.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
            self.assertEqual((rows[0][0], rows[0][3], rows[0][4]), ("scaffold51_100", "218", "218"))
            self.assertEqual((rows[1][0], rows[1][3], rows[1][4]), ("scaffold51_100", "348", "348"))

    def test_streaming_sha256_md5_verifier_and_mismatch_failure(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            src = td_p / "sample.fastq.gz"
            payload = gzip.compress(b"@read1\nACGTACGT\n+\nIIIIIIII\n")
            src.write_bytes(payload)
            exp_md5 = hashlib.md5(payload).hexdigest()
            exp_sha = hashlib.sha256(payload).hexdigest()

            dst_ok = td_p / "fetched_ok.fastq.gz"
            part_ok = dst_ok.with_name(dst_ok.name + ".part")
            res = stream_fetch_with_hashes(
                f"file://{src}", dst_ok, expected_md5=exp_md5, expected_sha256=exp_sha, retries=1
            )
            self.assertTrue(dst_ok.is_file())
            self.assertFalse(part_ok.exists())
            self.assertEqual(res["md5"], exp_md5)
            self.assertEqual(res["sha256"], exp_sha)
            self.assertEqual(res["bytes"], len(payload))
            self.assertTrue(res["md5_verified"])
            self.assertEqual(res["attempts"], 1)
            self.assertFalse(res["reused_existing"])
            self.assertGreaterEqual(res["ingress_mb_per_sec"], 0.0)

            # Reuse already-verified dst immediately without calling curl again.
            with mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.subprocess.run",
                side_effect=AssertionError("curl must not run when dst already matches expected_md5"),
            ):
                reused = stream_fetch_with_hashes(
                    f"file://{src}", dst_ok, expected_md5=exp_md5, expected_sha256=exp_sha
                )
            self.assertEqual(reused["bytes"], len(payload))
            self.assertEqual(reused["md5"], exp_md5)
            self.assertEqual(reused["sha256"], exp_sha)
            self.assertTrue(reused["md5_verified"])
            self.assertEqual(reused["attempts"], 0)
            self.assertTrue(reused["reused_existing"])
            self.assertGreaterEqual(reused["elapsed_sec"], 0.0)
            self.assertGreaterEqual(reused["ingress_mb_per_sec"], 0.0)

            # Deliberate MD5 mismatch must fail closed immediately with RuntimeError and delete .part.
            dst_bad = td_p / "fetched_bad.fastq.gz"
            part_bad = dst_bad.with_name(dst_bad.name + ".part")
            with self.assertRaises(RuntimeError):
                stream_fetch_with_hashes(f"file://{src}", dst_bad, expected_md5="0" * 32, retries=1)
            self.assertFalse(dst_bad.exists())
            self.assertFalse(part_bad.exists())
            self.assertEqual(
                normalize_ena_url("ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_1.fastq.gz"),
                "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_1.fastq.gz",
            )

    def test_streaming_curl_hardening_flags_and_transient_rc56_retry(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            dst_ok = td_p / "recovered.fastq.gz"
            part_p = dst_ok.with_name(dst_ok.name + ".part")
            payload = gzip.compress(b"@read2\nTTTTCCCC\n+\nIIIIIIII\n")
            exp_md5 = hashlib.md5(payload).hexdigest()
            exp_sha = hashlib.sha256(payload).hexdigest()
            seen_cmds: list[list[str]] = []
            seen_part_bytes: list[bytes] = []
            sleeps: list[float] = []

            def fake_run_rc56(cmd: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
                seen_cmds.append(list(cmd))
                seen_part_bytes.append(part_p.read_bytes() if part_p.exists() else b"")
                if len(seen_cmds) == 1:
                    part_p.write_bytes(payload[:8])
                    return subprocess.CompletedProcess(
                        cmd, 56, "", "curl: (56) OpenSSL SSL_read: unexpected eof while reading"
                    )
                part_p.write_bytes(part_p.read_bytes() + payload[8:])
                return subprocess.CompletedProcess(cmd, 0, "", "")

            with mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.subprocess.run",
                side_effect=fake_run_rc56,
            ), mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.time.sleep",
                side_effect=lambda sec: sleeps.append(sec),
            ):
                res = stream_fetch_with_hashes(
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_1.fastq.gz",
                    dst_ok, expected_md5=exp_md5, expected_sha256=exp_sha,
                )

            self.assertEqual(len(seen_cmds), 2)
            self.assertEqual(seen_part_bytes, [b"", payload[:8]])
            self.assertEqual(sleeps, [5])
            expected_prefix = [
                "curl", "-4", "-fSL", "--http1.1", "-C", "-", "--retry", "8", "--retry-all-errors",
                "--retry-delay", "5", "--connect-timeout", "30", "--speed-limit", "10240", "--speed-time", "90",
                "-o", str(part_p),
            ]
            self.assertEqual(seen_cmds[0][:-1], expected_prefix)
            self.assertEqual(res["attempts"], 2)
            self.assertEqual(res["md5"], exp_md5)
            self.assertEqual(res["sha256"], exp_sha)
            self.assertEqual(dst_ok.read_bytes(), payload)
            self.assertFalse(part_p.exists())

            # Two HTTPS rc=7 failures trigger clean http:// fallback for ftp.sra.ebi.ac.uk keeping .part intact.
            dst_fb = td_p / "fallback.fastq.gz"
            part_fb = dst_fb.with_name(dst_fb.name + ".part")
            fb_urls: list[str] = []
            fb_part_sizes: list[int] = []
            fb_sleeps: list[float] = []

            def fake_run_rc7(cmd: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
                fb_urls.append(cmd[-1])
                fb_part_sizes.append(part_fb.stat().st_size if part_fb.exists() else 0)
                if len(fb_urls) == 1:
                    part_fb.write_bytes(payload[:6])
                    return subprocess.CompletedProcess(
                        cmd, 7, "", "curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443 after 1 ms"
                    )
                if len(fb_urls) == 2:
                    return subprocess.CompletedProcess(
                        cmd, 7, "", "curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443 after 1 ms"
                    )
                part_fb.write_bytes(part_fb.read_bytes() + payload[6:])
                return subprocess.CompletedProcess(cmd, 0, "", "")

            with mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.subprocess.run",
                side_effect=fake_run_rc7,
            ), mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.time.sleep",
                side_effect=lambda sec: fb_sleeps.append(sec),
            ):
                res_fb = stream_fetch_with_hashes(
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_2.fastq.gz",
                    dst_fb, expected_md5=exp_md5, expected_sha256=exp_sha,
                )
            self.assertEqual(
                fb_urls,
                [
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_2.fastq.gz",
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_2.fastq.gz",
                    "http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/006/ERR2010816/ERR2010816_2.fastq.gz",
                ],
            )
            self.assertEqual(fb_part_sizes, [0, 6, 6])
            self.assertEqual(fb_sleeps, [5, 10])
            self.assertEqual(res_fb["attempts"], 3)
            self.assertEqual(res_fb["url"], fb_urls[-1])
            self.assertEqual(res_fb["md5"], exp_md5)
            self.assertEqual(res_fb["sha256"], exp_sha)
            self.assertFalse(part_fb.exists())

            # Persistent rc=56 exhausts max_attempts=6 with [5, 10, 15, 20, 25]s backoff and leaves no dst.
            dst_fail = td_p / "exhausted.fastq.gz"
            fail_sleeps: list[float] = []
            with mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.subprocess.run",
                return_value=subprocess.CompletedProcess(["curl"], 56, "", "curl: (56) EOF"),
            ) as m_run, mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.time.sleep",
                side_effect=lambda sec: fail_sleeps.append(sec),
            ):
                with self.assertRaises(RuntimeError):
                    stream_fetch_with_hashes("https://ftp.sra.ebi.ac.uk/test.fastq.gz", dst_fail)
            self.assertEqual(m_run.call_count, 6)
            self.assertEqual(fail_sleeps, [5, 10, 15, 20, 25])
            self.assertFalse(dst_fail.exists())

    def test_dry_run_plan_generation_b0_res_and_b1_core(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = pipeline_main([
                    "--mode", "b0-res",
                    "--scratch-dir", f"{td}/work",
                    "--ref-dir", f"{td}/refs",
                    "--out-dir", f"{td}/out",
                    "--threads", "16",
                    "--dry-run",
                ])
            self.assertEqual(rc, 0)
            plan_res = json.loads(buf.getvalue())
            self.assertEqual(plan_res["n_runs_selected"], 1)
            self.assertEqual(plan_res["runs"][0]["run_accession"], "ERR2010816")
            self.assertEqual(plan_res["lock_manifest_sha256"], EXPECTED_MANIFEST_SHA256)
            miret_cmd = plan_res["runs"][0]["parties_commands"]["miret"]
            milord_cmd = plan_res["runs"][0]["parties_commands"]["milord"]
            self.assertIn("MIRET", miret_cmd)
            self.assertIn("-score_method", miret_cmd)
            self.assertIn("-tab", miret_cmd)
            self.assertIn("-list_of_seq", miret_cmd)
            self.assertIn("MILORD", milord_cmd)
            self.assertIn("-list_of_seq", milord_cmd)
            self.assertNotIn("-ies", milord_cmd)
            self.assertEqual(plan_res["threads"], 16)
            self.assertEqual(plan_res["parties_threads"], 4)
            self.assertEqual(plan_res["mac_fasta_source"], PARAMECIUMDB_MAC_51_FA_URL)
            self.assertEqual(miret_cmd[miret_cmd.index("-threads") + 1], "4")
            self.assertEqual(milord_cmd[milord_cmd.index("-threads") + 1], "4")

            # Custom --mac-fasta and --parties-threads propagate cleanly in --dry-run.
            buf_ov = io.StringIO()
            custom_fa = f"{td}/ptetraurelia_mac_51.fa"
            with contextlib.redirect_stdout(buf_ov):
                rc_ov = pipeline_main([
                    "--mode", "b0-res",
                    "--scratch-dir", f"{td}/work",
                    "--ref-dir", f"{td}/refs",
                    "--out-dir", f"{td}/out",
                    "--threads", "16",
                    "--parties-threads", "6",
                    "--mac-fasta", custom_fa,
                    "--dry-run",
                ])
            self.assertEqual(rc_ov, 0)
            plan_ov = json.loads(buf_ov.getvalue())
            self.assertEqual(plan_ov["threads"], 16)
            self.assertEqual(plan_ov["parties_threads"], 6)
            self.assertEqual(plan_ov["mac_fasta_override"], custom_fa)
            self.assertEqual(plan_ov["mac_fasta_source"], custom_fa)
            miret_ov = plan_ov["runs"][0]["parties_commands"]["miret"]
            milord_ov = plan_ov["runs"][0]["parties_commands"]["milord"]
            self.assertEqual(miret_ov[miret_ov.index("-threads") + 1], "6")
            self.assertEqual(milord_ov[milord_ov.index("-threads") + 1], "6")

            # b1-core dry-run plan must resolve all 8 core runs with exact ENA MD5s.
            plan_core = build_dry_run_plan(
                list(B1_CORE_RUNS), self.inventory, self.lock, mode="b1-core",
                scratch_dir=Path(td) / "work", ref_dir=Path(td) / "refs",
                out_dir=Path(td) / "out", threads=16, parties_bin="parties",
            )
            self.assertEqual(plan_core["n_runs_selected"], 8)
            self.assertEqual([r["run_accession"] for r in plan_core["runs"]], list(B1_CORE_RUNS))
            for r in plan_core["runs"]:
                self.assertEqual(len(r["fastq_urls"]), 2)
                self.assertEqual(len(r["fastq_md5"]), 2)
                self.assertTrue(all(u.startswith("https://ftp.sra.ebi.ac.uk/") for u in r["fastq_urls"]))

    def test_synthetic_pre_calling_dev_only_bam_gff3_and_flank_guards(self) -> None:
        dev_num = int(self.sample_dev_scafs[0].split("_")[1])
        vault_num = int(self.sample_vault_scafs[0].split("_")[1])
        dev_scaf51 = f"scaffold51_{dev_num}_with_IES"
        vault_scaf51 = f"scaffold51_{vault_num}_with_IES"

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # 1. Full GFF3 -> DEV-only GFF3 drops VAULT_FINAL before calling.
            full_gff = td_p / "full.gff3"
            full_gff.write_text(
                "##gff-version 3\n"
                f"{dev_scaf51}\tMICA\tinternal_eliminated_sequence\t200\t230\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.{dev_num}.200;sequence={'A'*31}\n"
                f"{vault_scaf51}\tMICA\tinternal_eliminated_sequence\t200\t230\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.{vault_num}.200;sequence={'A'*31}\n",
                encoding="utf-8",
            )
            dev_gff = td_p / "dev.gff3"
            gff_stats = filter_gff3_to_dev_only(full_gff, dev_gff, self.lock)
            self.assertEqual(gff_stats["dev_records"], 1)
            self.assertEqual(gff_stats["vault_dropped"], 1)

            # 2. Full .fai -> DEV-only BED contains zero VAULT_FINAL scaffolds.
            fai = td_p / "mic.fa.fai"
            fai.write_text(f"{dev_scaf51}\t1000\t0\t60\t61\n{vault_scaf51}\t1000\t0\t60\t61\n", encoding="utf-8")
            dev_bed = td_p / "dev.bed"
            bed_stats = write_dev_bed_from_fasta_index(fai, dev_bed, self.lock)
            self.assertEqual(bed_stats["dev_scaffolds_written"], 1)
            self.assertEqual(bed_stats["vault_skipped"], 1)

            # 3. Synthetic samtools wrapper testing clean vs leaky BAM idxstats & bedcov.
            clean_bam = td_p / "clean.dev.bam"
            leaky_bam = td_p / "leaky.dev.bam"
            clean_bam.write_bytes(b"BAM_CLEAN")
            leaky_bam.write_bytes(b"BAM_LEAKY")
            mock_samtools = td_p / "mock_samtools.sh"
            mock_samtools.write_text(
                "#!/usr/bin/env bash\n"
                "sub=\"$1\"; shift\n"
                "if [[ \"$sub\" == \"idxstats\" ]]; then\n"
                "  if [[ \"$1\" == *leaky* ]]; then\n"
                f"    printf '{dev_scaf51}\\t1000\\t50\\t0\\n{vault_scaf51}\\t1000\\t1\\t0\\n*\\t0\\t0\\t0\\n'\n"
                "  else\n"
                f"    printf '{dev_scaf51}\\t1000\\t50\\t0\\n{vault_scaf51}\\t1000\\t0\\t0\\n*\\t0\\t0\\t0\\n'\n"
                "  fi\n"
                "elif [[ \"$sub\" == \"bedcov\" ]]; then\n"
                "  awk -F'\\t' '{print $0\"\\t3000\"}' \"$1\"\n"
                "fi\n",
                encoding="utf-8",
            )
            mock_samtools.chmod(mock_samtools.stat().st_mode | stat.S_IXUSR)

            ok_guard = verify_zero_vault_in_bam_header_or_reads(
                clean_bam, self.lock, samtools_bin=str(mock_samtools)
            )
            self.assertTrue(ok_guard["verified_zero_vault_reads"])
            with self.assertRaises(PermissionError):
                verify_zero_vault_in_bam_header_or_reads(
                    leaky_bam, self.lock, samtools_bin=str(mock_samtools)
                )

            # 4. Flank coverage succeeds on DEV-only GFF3 + clean BAM, fails on leaky BAM or VAULT GFF3.
            cov_out = td_p / "flank_cov.tsv.gz"
            cov_res = compute_dev_flanking_coverage(
                clean_bam, dev_gff, fai, cov_out, self.lock, samtools_bin=str(mock_samtools)
            )
            self.assertEqual(cov_res["n_dev_ies"], 1)
            self.assertEqual(cov_res["callable_ge_10x"], 1)
            self.assertTrue(verify_table_dev_only(cov_out, "scaffold", self.lock, ies_id_col="ies_id")["verified_dev_only"])

            with self.assertRaises(PermissionError):
                compute_dev_flanking_coverage(
                    clean_bam, full_gff, fai, td_p / "bad_cov.tsv.gz", self.lock, samtools_bin=str(mock_samtools)
                )
            with self.assertRaises(PermissionError):
                compute_dev_flanking_coverage(
                    leaky_bam, dev_gff, fai, td_p / "bad_cov2.tsv.gz", self.lock, samtools_bin=str(mock_samtools)
                )

    def test_flagstat_parser_disk_monitor_and_log_sanitizer(self) -> None:
        sample = (
            "1000 + 0 in total (QC-passed reads + QC-failed reads)\n"
            "950 + 0 mapped (95.00% : N/A)\n"
            "910 + 0 properly paired (91.00% : N/A)\n"
        )
        parsed = parse_flagstat_text(sample)
        self.assertEqual(parsed["total_reads"], 1000)
        self.assertEqual(parsed["properly_paired_reads"], 910)
        self.assertAlmostEqual(parsed["properly_paired_rate"], 0.91, places=5)

        fake_host = "ec2-0-0-0-0.example." + "amazonaws" + ".com"
        fake_key = "/tmp/dummy" + ".pem"
        fake_uri = "s3" + "://dummy-bucket/obj"
        fake_ip = ".".join(("10", "0", "0", "1"))
        dirty = {"msg": f"host {fake_host} key {fake_key} uri {fake_uri} ip {fake_ip}"}
        cleaned = sanitize_obj(dirty)["msg"]
        self.assertNotIn(fake_host, cleaned)
        self.assertNotIn(fake_key, cleaned)
        self.assertNotIn(fake_uri, cleaned)
        self.assertNotIn(fake_ip, cleaned)

        with tempfile.TemporaryDirectory() as td:
            (Path(td) / "blob.bin").write_bytes(b"x" * 1024)
            with ScratchDiskMonitor(td, interval_sec=0.2) as mon:
                mon.sample_once()
            self.assertGreater(mon.peak_dir_gb, 0.0)
            self.assertGreaterEqual(mon.samples, 1)

    def test_verify_mac_ies_junction_parity_pass_and_d4_2_oracle_fail(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # Construct a strain-51 synthetic scaffold with two exact 32-bp junction windows (15bp + TA + 15bp).
            j1 = "ttttagctgtgacatTAcagaaaatgaataga"
            j2 = "ttttagctattattcTAtataaaatgaacaga"
            # Place j1 at 0-based [20:52] -> 1-based pos = 36 (pos-16=20, pos+16=52)
            # Place j2 at 0-based [70:102] -> 1-based pos = 86 (pos-16=70, pos+16=102)
            seq51 = ("G" * 20) + j1.upper() + ("C" * 18) + j2.upper() + ("A" * 20)
            mac51_fa = td_p / "ptetraurelia_mac_51.fa"
            mac51_fa.write_text(f">scaffold51_100\n{seq51}\n", encoding="utf-8")

            mac_gff = td_p / "internal_eliminated_sequence_MAC.gff3"
            mac_gff.write_text(
                "##gff-version 3\n"
                f"scaffold51_100\tMICA\tinternal_eliminated_sequence\t36\t36\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.36;junction_seq={j1};sequence={'A'*28}\n"
                f"scaffold51_100\tMICA\tinternal_eliminated_sequence\t86\t86\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.86;junction_seq={j2};sequence={'T'*28}\n",
                encoding="utf-8",
            )

            stats = verify_mac_ies_junction_parity(mac51_fa, mac_gff)
            self.assertTrue(stats["passed"])
            self.assertEqual(stats["total"], 2)
            self.assertEqual(stats["exact"], 2)
            self.assertEqual(stats["mismatch"], 0)
            self.assertEqual(stats["out_of_bounds"], 0)
            self.assertEqual(stats["exact_frac"], 1.0)

            # Oracle-fail 1: indel-shifted d4-2-like MAC FASTA (1-bp insertion shifts all junctions).
            d42_indel_fa = td_p / "d4_2_indel.fa"
            d42_indel_fa.write_text(f">scaffold51_100\nA{seq51}\n", encoding="utf-8")
            with self.assertRaises(RuntimeError) as ctx_indel:
                verify_mac_ies_junction_parity(d42_indel_fa, mac_gff)
            self.assertIn("parity gate FAILED", str(ctx_indel.exception))
            self.assertIn("exact=0/2", str(ctx_indel.exception))

            # Oracle-fail 2: truncated d4-2-like MAC FASTA causing out-of-bounds on 2nd IES.
            d42_oob_fa = td_p / "d4_2_oob.fa"
            d42_oob_fa.write_text(f">scaffold51_100\n{seq51[:90]}\n", encoding="utf-8")
            with self.assertRaises(RuntimeError) as ctx_oob:
                verify_mac_ies_junction_parity(d42_oob_fa, mac_gff, min_exact_frac=0.5)
            self.assertIn("out_of_bounds=1", str(ctx_oob.exception))

            # Oracle-fail 3: stage_paramecium_references aborts BEFORE ParTIES Insert or bowtie2-build.
            ref_dir = td_p / "refs_bad"
            ref_dir.mkdir()
            (ref_dir / "internal_eliminated_sequence_MAC_with_IES.gff3").write_text(
                "##gff-version 3\n"
                f"scaffold51_100_with_IES\tMICA\tinternal_eliminated_sequence\t36\t63\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.36;junction_seq={j1};sequence={'A'*28}\n"
                f"scaffold51_100_with_IES\tMICA\tinternal_eliminated_sequence\t114\t141\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.100.86;junction_seq={j2};sequence={'T'*28}\n",
                encoding="utf-8",
            )
            with mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.EXPECTED_TOTAL_COUNT", 1
            ), mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge.EXPECTED_TOTAL_IESS", 2
            ), mock.patch(
                "investigations.tree_of_life.paramecium_exp_b.parties_bridge._run_checked"
            ) as m_exec:
                with self.assertRaises(RuntimeError):
                    stage_paramecium_references(ref_dir, self.lock, mac_fasta_override=d42_indel_fa)
                self.assertEqual(m_exec.call_count, 0)

    def test_resolve_ena_fastq_urls_timeout_retry_and_deterministic_fallback(self) -> None:
        expected_urls = build_deterministic_ena_fastq_urls("ERR2010817")
        self.assertEqual(
            expected_urls,
            [
                "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/007/ERR2010817/ERR2010817_1.fastq.gz",
                "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/007/ERR2010817/ERR2010817_2.fastq.gz",
            ],
        )

        # Case 1: Transient TimeoutError on attempts 1-2, live API succeeds on attempt 3 with MD5 parity.
        api_payload = json.dumps([{
            "run_accession": "ERR2010817",
            "fastq_ftp": (
                "ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/007/ERR2010817/ERR2010817_1.fastq.gz;"
                "ftp.sra.ebi.ac.uk/vol1/fastq/ERR201/007/ERR2010817/ERR2010817_2.fastq.gz"
            ),
            "fastq_md5": "aaa111;bbb222",
        }]).encode("utf-8")

        class _FakeResp:
            def __enter__(self) -> _FakeResp:
                return self

            def __exit__(self, *args: object) -> None:
                return None

            def read(self) -> bytes:
                return api_payload

        calls = {"n": 0}
        sleeps_retry: list[float] = []

        def fake_urlopen_recover(req: object, timeout: int = 30) -> _FakeResp:
            calls["n"] += 1
            if calls["n"] < 3:
                raise TimeoutError("The read operation timed out")
            return _FakeResp()

        with mock.patch(
            "investigations.tree_of_life.paramecium_exp_b.parties_bridge.urllib.request.urlopen",
            side_effect=fake_urlopen_recover,
        ), mock.patch(
            "investigations.tree_of_life.paramecium_exp_b.parties_bridge.time.sleep",
            side_effect=lambda sec: sleeps_retry.append(sec),
        ):
            recovered = resolve_ena_fastq_urls(
                "ERR2010817", allow_live_api=True, expected_md5s=["aaa111", "bbb222"]
            )
        self.assertEqual(calls["n"], 3)
        self.assertEqual(sleeps_retry, [5, 10])
        self.assertEqual(recovered, expected_urls)

        # Case 2: All 4 live-API attempts raise TimeoutError -> clean deterministic ENA fallback.
        sleeps_fb: list[float] = []
        with mock.patch(
            "investigations.tree_of_life.paramecium_exp_b.parties_bridge.urllib.request.urlopen",
            side_effect=TimeoutError("The read operation timed out"),
        ) as m_open, mock.patch(
            "investigations.tree_of_life.paramecium_exp_b.parties_bridge.time.sleep",
            side_effect=lambda sec: sleeps_fb.append(sec),
        ):
            fallback = resolve_ena_fastq_urls(
                "ERR2010817", allow_live_api=True, expected_md5s=["aaa111", "bbb222"]
            )
        self.assertEqual(m_open.call_count, 4)
        self.assertEqual(sleeps_fb, [5, 10, 15])
        self.assertEqual(fallback, expected_urls)

        # Case 3: Live API MD5 mismatch still fails closed (no silent fallback).
        with mock.patch(
            "investigations.tree_of_life.paramecium_exp_b.parties_bridge.urllib.request.urlopen",
            return_value=_FakeResp(),
        ):
            with self.assertRaises(ValueError):
                resolve_ena_fastq_urls(
                    "ERR2010817", allow_live_api=True, expected_md5s=["000000", "111111"]
                )

    def test_zero_ast_asserts_and_loc_ceilings(self) -> None:
        loc_limits = {
            EXPB_DIR / "parties_bridge.py": 680,
            EXPB_DIR / "run_exp_b_aws_pipeline.py": 540,
        }
        py_files = [
            EXPB_DIR / "parties_bridge.py",
            EXPB_DIR / "run_exp_b_aws_pipeline.py",
            Path(__file__).resolve(),
        ]
        for p in py_files:
            src = p.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(p))
            asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
            self.assertEqual(len(asserts), 0, f"Found AST Assert in {p}")
            if p in loc_limits:
                self.assertLessEqual(
                    len(src.splitlines()), loc_limits[p], f"Module exceeds {loc_limits[p]} LOC: {p}"
                )


if __name__ == "__main__":
    unittest.main()
