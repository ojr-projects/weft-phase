"""Fast (<2 min) worst-case adversarial unit probe for EXP T-TSS Stage 1 (P1).

Verifies all 9 P1 adversarial invariants under ``OMP_NUM_THREADS=1 python3 -O``:
1. Placebo-1 zero-evolution shifted-TSS invariance (a & b' == 0.0; broken oracles |t| > 5).
2. Bitwise hole-mask invariance on (-35, 11) + CDS holes across pos_lab + B0-B3 + p0/p1.
3. Exact coarse-turn + fine-register telescoping |g - (g_turn + g_reg)| <= 1e-12.
4. Smooth 180 bp GC/CAPs hump adversarial stress (max |q_incoh| <= 1e-5) + Steer 243(b).
5. Theorem 2.1 PSF forward-blurring recovery at sigma_D = 2.2 bp.
6. Exact 0-bp +/- strand symmetry in starts_adapter and map_adapter (incl. odd/even PE, SAM/BW/SE).
7. Molecule-deduplicated 50/50 Poisson thinning vs naive pre-dedup leakage.
8. 4-shard bowtie2 (AS_best, AS_second) MapReduce merger parity vs single-pool Top-2.
9. guard.py hard-refusals + blinded Stage-1A ceiling, clustering, nulls, gates, and S1 plots.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import ast
from pathlib import Path
import tempfile
import unittest

import numpy as np

from scipy.optimize import check_grad
from investigations.tree_of_life.pos_lab.masking_gls import base_coordinates, holes_to_base_mask
from investigations.tree_of_life.pos_lab.profiles import PositioningProfiles
from investigations.tree_of_life.t_tss.ceiling_and_gates import check_dev_pseudosplit_coupling, check_practical_effect_floors, evaluate_stage1a_ceiling, holm_bonferroni_gate, run_block_signflip_and_swap_nulls, two_way_cluster_se
from investigations.tree_of_life.t_tss.forecast_softmax import _masked_softmax, build_baseline_design_tensors, build_frame_h_window_and_mask, build_psf_matrix, compute_allelic_observability_profile, decompose_log_score_turn_and_register, evaluate_tier3_matched_group_aggregate, fit_baseline_p0, fit_rotational_beta, oracle_fail_broken_estimator_b, oracle_fail_naive_tss_relative, predict_rotational_p1, project_triad_helmert_rank2, score_frame_h_evolutionary_swap
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.map_adapter import PromoterAnchor, extract_bigwig_dyad_profiles, extract_pe_midpoint_histograms, extract_se_shifted_histograms, merge_sharded_sam_top2, validate_assay_for_tier
from investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics import _fast_p1_obs, _norm_p0_masked, build_homologous_rotational_features, build_rotational_features, evaluate_frame_h_pair_arm, evaluate_wheat_triad_arm
from investigations.tree_of_life.t_tss.pos_lab_bridge import build_promoter_holes_half_open, compare_tss_dual_barrier_steer243, extract_promoter_rotational_fields, scan_rival_periods, summarize_tss_dual_barrier_steer243, verify_pos_lab_readonly
from investigations.tree_of_life.t_tss.run_p4_dev_calibration_and_discovery import _pooled_obj4_inference
from investigations.tree_of_life.t_tss.starts_adapter import call_chromatin_free_tss_clusters, evaluate_frame_repsplit, extract_promoter_sequence, parse_cigar_stats, parse_ctss_file, parse_gff_protein_coding_genes, parse_sam_bam_5prime, poisson_thin_molecules_dedup, reverse_complement
from investigations.tree_of_life.t_tss.stipulation_s1_plots import plot_stipulation_s1_calibration_overlay, plot_stipulation_s1_evolutionary_displacement

REPO_ROOT = Path(__file__).resolve().parents[1]
BASES = np.array(["A", "C", "G", "T"])


def _rand_dna(rng: np.random.Generator, length: int, gc_prob: float = 0.45) -> str:
    p_at, p_gc = 0.5 * (1.0 - gc_prob), 0.5 * gc_prob
    return "".join(BASES[rng.choice(4, size=length, p=[p_at, p_gc, p_gc, p_at])].tolist())


def _gaussian_rows(offs: np.ndarray, centers: np.ndarray, sigma: float) -> np.ndarray:
    w = np.exp(-0.5 * ((offs[None, :] - centers[:, None]) / sigma) ** 2)
    return w / np.sum(w, axis=1, keepdims=True)


class _MockBigWig:
    def __init__(self, tracks: dict[str, np.ndarray]) -> None:
        self._tracks = tracks

    def chroms(self) -> dict[str, int]:
        return {k: int(v.size) for k, v in self._tracks.items()}

    def values(self, chrom: str, start: int, end: int, numpy: bool = True) -> np.ndarray:
        return self._tracks[chrom][start:end]


class TestTTssP1Adversarial(unittest.TestCase):
    """Comprehensive P1 adversarial verification suite."""

    def test_01_placebo1_invariance_and_broken_oracles(self) -> None:
        """Test 1: Placebo-1 exact 0.0 on (a) & (b') over R=25 draws; broken oracles |t| > 5."""
        offs = np.arange(20.0, 161.0, 1.0)
        rng = np.random.default_rng(202601)
        n_loci = 180
        beta = np.array([1.2, 0.35, 0.0], dtype=np.float64)
        max_dg, max_dmu = 0.0, 0.0
        broken_b_ts: list[float] = []
        broken_naive_ts: list[float] = []

        for _ in range(25):
            u_star = rng.uniform(60.0, 120.0, size=n_loci)
            delta_tss = rng.normal(0.0, 14.0, size=n_loci)
            env = np.exp(-0.5 * ((offs[None, :] - u_star[:, None]) / 12.0) ** 2)
            cos10 = np.cos(2.0 * np.pi * (offs[None, :] - u_star[:, None]) / 10.3)
            rot = np.stack([env, cos10, np.zeros_like(env)], axis=-1)
            p0_a = _gaussian_rows(offs, np.full(n_loci, 90.0), sigma=20.0)
            p0_b = _gaussian_rows(offs, 90.0 + delta_tss, sigma=20.0)
            y_shared = _gaussian_rows(offs, u_star, sigma=8.0) * 120.0

            res = score_frame_h_evolutionary_swap(
                offsets_bp=offs, y_counts_a=y_shared, y_counts_b=y_shared,
                p0_lat_a=p0_a, p0_lat_b=p0_b, rot_features_a=rot, rot_features_b=rot, beta=beta,
            )
            max_dg = max(max_dg, float(np.max(np.abs(res["delta_g_evo"]))))
            max_dmu = max(max_dmu, float(np.max(np.abs(res["delta_mu_swap_rot"]))))

            _, p1_a = predict_rotational_p1(p0_a, rot, beta)
            _, p1_b = predict_rotational_p1(p0_b, rot, beta)
            ob = oracle_fail_broken_estimator_b(
                offsets_bp=offs, y_counts_a=y_shared, y_counts_b=y_shared,
                p0_obs_a=p0_a, p0_obs_b=p0_b, p1_obs_a=p1_a, p1_obs_b=p1_b,
            )
            on = oracle_fail_naive_tss_relative(
                offsets_bp=offs, y_counts_a=y_shared, y_counts_b=y_shared,
                p0_obs_a=p0_a, p0_obs_b=p0_b, p1_obs_a=p1_a, p1_obs_b=p1_b, delta_tss_bp=delta_tss,
            )
            broken_b_ts.append(abs(float(ob["t_stat"])))
            broken_naive_ts.append(abs(float(on["t_stat"])))

        self.assertLessEqual(max_dg, 1e-12)
        self.assertLessEqual(max_dmu, 1e-12)
        self.assertGreater(min(broken_b_ts), 5.0)
        self.assertGreater(min(broken_naive_ts), 5.0)

        h2 = build_frame_h_window_and_mask(0.0, 60.0, mode="H2_intersected")
        self.assertTrue(h2["eligible"])
        self.assertGreaterEqual(h2["window_width_bp"], 81)
        self.assertEqual(h2["window_hom_bp"], (80.0, 160.0))

    def test_02_bitwise_hole_mask_invariance(self) -> None:
        """Test 2: Randomizing bases inside (-35, 11) and CDS holes gives <= 1e-13 drift."""
        rng = np.random.default_rng(202602)
        half_win, n_ev = 550, 8
        offs = np.arange(20.0, 161.0, 1.0)
        seqs_orig = [_rand_dna(rng, 2 * half_win + 1) for _ in range(n_ev)]
        cds_list = [[(115.0, 260.0)] if (i % 2 == 0) else [(130.0, 300.0)] for i in range(n_ev)]
        holes_per_ev = [
            build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,), core_mask_inclusive=(-35, 10), cds_intervals_rel_bp=cds_list[i])
            for i in range(n_ev)
        ]

        seqs_mut: list[str] = []
        for s, ev_holes in zip(seqs_orig, holes_per_ev):
            chars = list(s)
            for lo, hi in ev_holes:
                for rel_b in range(int(lo), int(hi)):
                    idx = rel_b + half_win
                    if 0 <= idx < len(chars):
                        alt = [b for b in ("A", "C", "G", "T") if b != chars[idx]]
                        chars[idx] = alt[int(rng.integers(0, 3))]
            seqs_mut.append("".join(chars))

        f1 = extract_promoter_rotational_fields(seqs_orig, per_event_holes=holes_per_ev, candidate_offsets_bp=offs, half_win=half_win)
        f2 = extract_promoter_rotational_fields(seqs_mut, per_event_holes=holes_per_ev, candidate_offsets_bp=offs, half_win=half_win)
        for key in ("re_z", "im_z", "q_incoh", "q_incoh_linear", "gc_local", "poly_at_local"):
            a, b = f1[key], f2[key]
            fin = np.isfinite(a) & np.isfinite(b)
            self.assertTrue(np.array_equal(np.isfinite(a), np.isfinite(b)))
            self.assertLessEqual(float(np.max(np.abs(a[fin] - b[fin]))), 1e-13)

        b1 = build_baseline_design_tensors(seqs_orig, per_event_holes=holes_per_ev, candidate_offsets_bp=offs, half_win=half_win)
        b2 = build_baseline_design_tensors(seqs_mut, per_event_holes=holes_per_ev, candidate_offsets_bp=offs, half_win=half_win)
        for key in ("B0", "B1", "B2", "B3"):
            self.assertLessEqual(float(np.max(np.abs(b1[key] - b2[key]))), 1e-13)

        counts = _gaussian_rows(offs, np.full(n_ev, 80.0), sigma=15.0) * 100.0
        psf = build_psf_matrix(offs, 2.0)
        fit1 = fit_baseline_p0(b1["B0_B1_B2_B3"], counts, psf_kernel=psf, maxiter=40)
        fit2 = fit_baseline_p0(b2["B0_B1_B2_B3"], counts, psf_kernel=psf, maxiter=40)
        self.assertLessEqual(float(np.max(np.abs(fit1["p0_obs"] - fit2["p0_obs"]))), 1e-13)

        rot1 = np.stack([f1["q_incoh"], f1["re_z"], f1["im_z"]], axis=-1)
        rot2 = np.stack([f2["q_incoh"], f2["re_z"], f2["im_z"]], axis=-1)
        beta = np.array([0.4, 0.25, -0.15])
        _, p1_o1 = predict_rotational_p1(fit1["p0_lat"], rot1, beta, psf_kernel=psf)
        _, p1_o2 = predict_rotational_p1(fit2["p0_lat"], rot2, beta, psf_kernel=psf)
        self.assertLessEqual(float(np.max(np.abs(p1_o1 - p1_o2))), 1e-13)

    def test_03_exact_coarse_fine_telescoping(self) -> None:
        """Test 3: Algebraic telescoping |g - (g_turn + g_reg)| <= 1e-12."""
        rng = np.random.default_rng(202603)
        offs = np.arange(20.0, 161.0, 1.0)
        n_ev = 50
        p0 = _gaussian_rows(offs, rng.uniform(65.0, 105.0, size=n_ev), sigma=18.0)
        rot = rng.normal(0.0, 0.5, size=(n_ev, offs.size, 3))
        beta = np.array([0.55, 0.30, -0.25])
        counts = rng.multinomial(200, p0[0], size=n_ev).astype(np.float64)

        for sig in (0.0, 2.2):
            psf = None if sig == 0.0 else build_psf_matrix(offs, sig)
            dec = decompose_log_score_turn_and_register(counts, p0, rot, beta, psf_kernel=psf, offsets_bp=offs)
            self.assertLessEqual(dec["max_telescoping_error"], 1e-12)

        rot_b = rng.normal(0.0, 0.5, size=(n_ev, offs.size, 3))
        sw = score_frame_h_evolutionary_swap(
            offsets_bp=offs, y_counts_a=counts, y_counts_b=counts, p0_lat_a=p0, p0_lat_b=p0,
            rot_features_a=rot, rot_features_b=rot_b, beta=beta,
            psf_kernel_a=build_psf_matrix(offs, 2.2), psf_kernel_b=build_psf_matrix(offs, 2.2),
        )
        evo_err = float(np.max(np.abs(sw["delta_g_evo"] - (sw["delta_g_turn_evo"] + sw["delta_g_reg_evo"]))))
        self.assertLessEqual(evo_err, 1e-12)

    def test_04_smooth_180bp_gc_caps_stress_and_steer243(self) -> None:
        """Test 4: Smooth 180 bp wave max |q_incoh| <= 1e-5, zero false promotion, Steer 243(b)."""
        half_win = 550
        offs = np.arange(20.0, 161.0, 1.0)
        t_step = np.arange(-half_win, half_win, dtype=np.float64) + 0.5
        smooth_wave = 0.80 * np.cos(2.0 * np.pi * (t_step - 40.0) / 180.0) + 0.30 * (t_step / 250.0)
        fields = extract_promoter_rotational_fields(
            smooth_wave[None, :],
            per_event_holes=[build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,))],
            candidate_offsets_bp=offs,
            half_win=half_win,
        )
        self.assertLessEqual(float(np.max(np.abs(fields["q_incoh"][fields["valid_mask"]]))), 1e-5)

        rng = np.random.default_rng(202604)
        n_prom, seq_len = 36, 2 * half_win + 1
        pos_grid = np.arange(-half_win, half_win + 1, dtype=np.float64)
        gc_prof = 0.45 + 0.22 * np.cos(2.0 * np.pi * (pos_grid - 65.0) / 180.0)
        seqs = [
            "".join(np.where(rng.random(seq_len) < gc_prof, np.where(rng.random(seq_len) < 0.5, "G", "C"), np.where(rng.random(seq_len) < 0.5, "A", "T")).tolist())
            for _ in range(n_prom)
        ]
        holes = [build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,)) for _ in range(n_prom)]
        base = build_baseline_design_tensors(seqs, per_event_holes=holes, candidate_offsets_bp=offs, half_win=half_win)
        rot_f = extract_promoter_rotational_fields(seqs, per_event_holes=holes, candidate_offsets_bp=offs, half_win=half_win)
        true_logits = 1.5 * base["B1"][:, :, 0] - 0.8 * ((offs[None, :] - 85.0) / 45.0) ** 2
        true_p = np.exp(true_logits - np.max(true_logits, axis=1, keepdims=True))
        true_p /= np.sum(true_p, axis=1, keepdims=True)
        counts = np.array([rng.multinomial(250, true_p[i]) for i in range(n_prom)], dtype=np.float64)
        tr, te = slice(0, 18), slice(18, n_prom)
        b_fit = fit_baseline_p0(base["B0_B1_B2"][tr], counts[tr], l2_reg=1e-2, maxiter=80)
        rot_mat = np.stack([rot_f["q_incoh"], rot_f["re_z"], rot_f["im_z"]], axis=-1)
        r_fit = fit_rotational_beta(b_fit["p0_lat"], rot_mat[tr], counts[tr], l2_reg=1e-1, maxiter=60)
        l_te = np.einsum("ngp,p->ng", base["B0_B1_B2"][te], b_fit["theta"])
        p0_te = np.exp(l_te - np.max(l_te, axis=1, keepdims=True))
        p0_te /= np.sum(p0_te, axis=1, keepdims=True)
        _, p1_te = predict_rotational_p1(p0_te, rot_mat[te], r_fit["beta"])
        y_te_n = counts[te] / np.sum(counts[te], axis=1, keepdims=True)
        heldout_g = float(np.mean(np.sum(y_te_n * (np.log(np.maximum(p1_te, 1e-300)) - np.log(np.maximum(p0_te, 1e-300))), axis=1)))
        self.assertLess(heldout_g, 0.005)

        arr_offs = np.arange(-500.0, 501.0, 5.0)
        sig_env = 0.20 * np.exp(-np.abs(arr_offs - 80.0) / 140.0) * (1.0 + 0.4 * np.cos(2.0 * np.pi * (arr_offs - 80.0) / 165.0))
        prof = PositioningProfiles(x_bp=arr_offs, q_incoh=sig_env, valid_mask=np.ones(arr_offs.size, dtype=bool))
        s243_a = summarize_tss_dual_barrier_steer243(prof, n_boot=0)
        self.assertEqual(s243_a["ci_interpretation"], "STATISTICAL_ONLY_STEER243_OPTION_B")
        self.assertGreaterEqual(s243_a["systematic_model_uncertainty_min_bp"], 15.0)
        self.assertFalse(compare_tss_dual_barrier_steer243(s243_a, dict(s243_a, d_plus1_bp=float(s243_a["d_plus1_bp"]) + 12.0))["claim_admissible"])
        self.assertTrue(compare_tss_dual_barrier_steer243(s243_a, dict(s243_a, d_plus1_bp=float(s243_a["d_plus1_bp"]) + 22.0))["claim_admissible"])

    def test_05_theorem21_psf_forward_blurring_recovery(self) -> None:
        """Test 5: At sigma_D = 2.2 bp (>1.9301 bp), unblurred flips negative while blurred recovers >0."""
        offs = np.arange(20.0, 161.0, 1.0)
        n_ev = 40
        p0_lat = _gaussian_rows(offs, np.full(n_ev, 90.0), sigma=28.0)
        phases = np.linspace(0.0, 10.3, n_ev, endpoint=False)
        rot = np.cos(2.0 * np.pi * (offs[None, :] - phases[:, None]) / 10.3)[:, :, None]
        beta_true = np.array([0.55], dtype=np.float64)
        psf_22 = build_psf_matrix(offs, 2.2)

        _, p1_unblurred = predict_rotational_p1(p0_lat, rot, beta_true, psf_kernel=None)
        _, p1_blurred = predict_rotational_p1(p0_lat, rot, beta_true, psf_kernel=psf_22)
        p0_blurred = (p0_lat @ psf_22.T)
        p0_blurred /= np.sum(p0_blurred, axis=1, keepdims=True)
        y_norm = p1_blurred

        g_unblurred = float(np.mean(np.sum(y_norm * (np.log(p1_unblurred) - np.log(p0_lat)), axis=1)))
        g_blurred = float(np.mean(np.sum(y_norm * (np.log(p1_blurred) - np.log(p0_blurred)), axis=1)))
        self.assertLess(g_unblurred, 0.0)
        self.assertGreater(g_blurred, 0.0)

    def test_06_plus_minus_strand_symmetry(self) -> None:
        """Test 6: Exact 0-bp +/- strand symmetry under RC in starts & map adapters (BED/GFF/SAM/BW/SE)."""
        rng = np.random.default_rng(202606)
        contig_len = 3000
        seq_fwd = _rand_dna(rng, contig_len)
        seq_rc = reverse_complement(seq_fwd)
        sg = SplitGuard.from_dict({"syn": {"dev_chroms": ["chr1"], "vault_final_chroms": ["chr2"]}})
        tss_f, tss_r = 1200, contig_len - 1 - 1200
        cds_f = [(1280, 1340), (1400, 1520)]
        cds_r = [(contig_len - e, contig_len - s) for s, e in reversed(cds_f)]
        frags_f = [(1205, 1352), (1206, 1352), (1210, 1358), (1195, 1325), (1250, 1397)]
        frags_r = [(contig_len - e, contig_len - s) for s, e in frags_f]

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bed_f, bed_r = tmp / "f.bed", tmp / "r.bed"
            bed_f.write_text(f"chr1\t{tss_f}\t{tss_f + 1}\tt1\t20\t+\nchr1\t{tss_f + 3}\t{tss_f + 4}\tt2\t8\t+\nchr2\t100\t101\tbad\t99\t+\n", encoding="utf-8")
            bed_r.write_text(f"chr1\t{tss_r}\t{tss_r + 1}\tt1\t20\t-\nchr1\t{tss_r - 3}\t{tss_r - 2}\tt2\t8\t-\nchr2\t100\t101\tbad\t99\t-\n", encoding="utf-8")
            gff_f, gff_r = tmp / "f.gff3", tmp / "r.gff3"
            gff_f.write_text("\n".join(f"chr1\tsrc\tCDS\t{s + 1}\t{e}\t.\t+\t0\tParent=G1" for s, e in cds_f) + "\nchr2\tsrc\tCDS\t100\t200\t.\t+\t0\tParent=GV\n", encoding="utf-8")
            gff_r.write_text("\n".join(f"chr1\tsrc\tCDS\t{s + 1}\t{e}\t.\t-\t0\tParent=G1" for s, e in cds_r) + "\n", encoding="utf-8")

            ctss_f = parse_ctss_file(bed_f, species_key="syn", split_guard=sg)
            ctss_r = parse_ctss_file(bed_r, species_key="syn", split_guard=sg)
            self.assertNotIn(("chr2", "+"), ctss_f)
            genes_f = parse_gff_protein_coding_genes(gff_f, species_key="syn", split_guard=sg)
            genes_r = parse_gff_protein_coding_genes(gff_r, species_key="syn", split_guard=sg)
            calls_f = call_chromatin_free_tss_clusters(ctss_f, genes=genes_f, fasta_seqs={"chr1": seq_fwd})
            calls_r = call_chromatin_free_tss_clusters(ctss_r, genes=genes_r, fasta_seqs={"chr1": seq_rc})
            self.assertEqual(calls_f[0].promoter_seq, calls_r[0].promoter_seq)
            self.assertEqual(calls_f[0].utr5_len_bp, calls_r[0].utr5_len_bp)
            self.assertEqual(calls_f[0].cds_intervals_rel_bp, calls_r[0].cds_intervals_rel_bp)
            self.assertAlmostEqual(calls_f[0].iqr_bp, calls_r[0].iqr_bp, places=12)
            self.assertEqual(evaluate_frame_repsplit(calls_f, ctss_f)["n_rep2_confirmed"], 1)

            # SAM 5'-end parser: 5'-G cap-trim + short_insert_max_bp=60 filter + AS-XS
            sam5 = tmp / "proseq.sam"
            sam5.write_text(
                f"p1\t99\tchr1\t1200\t40\t35M\t=\t1215\t50\tG{'A'*34}\t{'I'*35}\tAS:i:0\tXS:i:-20\tMD:Z:0C34\n"
                f"p2\t99\tchr1\t1200\t40\t35M\t=\t1260\t95\t{'A'*35}\t{'I'*35}\tAS:i:0\tXS:i:-20\n"
                f"p3\t99\tchr2\t1200\t40\t35M\t=\t1215\t50\t{'A'*35}\t{'I'*35}\tAS:i:0\tXS:i:-20\n",
                encoding="utf-8",
            )
            c5 = parse_sam_bam_5prime(sam5, species_key="syn", split_guard=sg, paired_end=True, short_insert_max_bp=60)
            self.assertEqual(c5, {("chr1", "+"): {1200: 1.0}})  # 1200(1-based)=1199(0-based) + 1(5'-G trim) = 1200; p2>60bp & p3 chr2 excluded!

            tsv_f, tsv_r = tmp / "pe_f.tsv", tmp / "pe_r.tsv"
            tsv_f.write_text("\n".join(f"chr1\t{s}\t{e}" for s, e in frags_f) + "\nchr2\t100\t247\n", encoding="utf-8")
            tsv_r.write_text("\n".join(f"chr1\t{s}\t{e}" for s, e in frags_r) + "\n", encoding="utf-8")
            anc_f, anc_r = [PromoterAnchor("G1", "chr1", "+", tss_f)], [PromoterAnchor("G1", "chr1", "-", tss_r)]
            mp_f = extract_pe_midpoint_histograms(tsv_f, anc_f, species_key="syn", split_guard=sg, half_win=250)
            mp_r = extract_pe_midpoint_histograms(tsv_r, anc_r, species_key="syn", split_guard=sg, half_win=250)
            self.assertEqual(float(np.max(np.abs(mp_f["core_142_152"] - mp_r["core_142_152"]))), 0.0)
            self.assertEqual(float(np.max(np.abs(mp_f["mono_120_170"] - mp_r["mono_120_170"]))), 0.0)

            # BigWig symmetry + cut_offset_bp=-1 & SE-MNase symmetry + Tier-1/2 hard refusal
            sig_f = rng.uniform(0.0, 1.0, size=contig_len)
            bw_f = extract_bigwig_dyad_profiles(tmp / "f.bw", anc_f, species_key="syn", split_guard=sg, half_win=200, cut_offset_bp=-1, bw_reader=_MockBigWig({"chr1": sig_f, "chr2": sig_f}))
            bw_r = extract_bigwig_dyad_profiles(tmp / "r.bw", anc_r, species_key="syn", split_guard=sg, half_win=200, cut_offset_bp=-1, bw_reader=_MockBigWig({"chr1": sig_f[::-1]}))
            self.assertEqual(float(np.max(np.abs(bw_f["dyad_profiles"] - bw_r["dyad_profiles"]))), 0.0)

            sam_f, sam_r = tmp / "se_f.sam", tmp / "se_r.sam"
            sam_f.write_text(f"r1\t0\tchr1\t1211\t42\t36M\t*\t0\t0\t{'A'*36}\t{'I'*36}\n", encoding="utf-8")
            sam_r.write_text(f"r1\t16\tchr1\t{contig_len - 1246 + 1}\t42\t36M\t*\t0\t0\t{'T'*36}\t{'I'*36}\n", encoding="utf-8")
            se_f = extract_se_shifted_histograms(sam_f, anc_f, species_key="syn", split_guard=sg, shift_bp=73, half_win=250)
            se_r = extract_se_shifted_histograms(sam_r, anc_r, species_key="syn", split_guard=sg, shift_bp=73, half_win=250)
            self.assertEqual(float(np.max(np.abs(se_f["se_shifted"] - se_r["se_shifted"]))), 0.0)
            with self.assertRaises(PermissionError):
                validate_assay_for_tier(se_f, "TIER_2")
            with self.assertRaises(PermissionError):
                validate_assay_for_tier(se_f, "TIER_1B")

    def test_07_molecule_dedup_poisson_thinning(self) -> None:
        """Test 7: Dedup-before-split cancels PCR sampling correlation; naive split leaks."""
        rng = np.random.default_rng(202607)
        dedup_corrs: list[float] = []
        naive_corrs: list[float] = []
        for draw in range(30):
            m1_d, m2_d, m1_n, m2_n = [], [], [], []
            for loc in range(80):
                base_pos = 1000 + loc * 500
                uniq = [("chr1", "+", base_pos + int(rng.normal(0.0, 4.0)), base_pos + 120 + k) for k in range(8)]
                raw_reads = [m for m in uniq for _ in range(12)]
                h1, h2, meta = poisson_thin_molecules_dedup(raw_reads, seed=10000 + draw * 200 + loc)
                self.assertEqual(meta["n_unique_molecules"], len(set(uniq)))
                d1, d2 = h1.get(("chr1", "+"), {}), h2.get(("chr1", "+"), {})
                if d1 and d2:
                    m1_d.append(sum(p * w for p, w in d1.items()) / sum(d1.values()) - base_pos)
                    m2_d.append(sum(p * w for p, w in d2.items()) / sum(d2.values()) - base_pos)
                bits = rng.integers(0, 2, size=len(raw_reads))
                n1 = [m[2] - base_pos for m, b in zip(raw_reads, bits) if b == 0]
                n2 = [m[2] - base_pos for m, b in zip(raw_reads, bits) if b == 1]
                if n1 and n2:
                    m1_n.append(float(np.mean(n1)))
                    m2_n.append(float(np.mean(n2)))
            dedup_corrs.append(float(np.corrcoef(m1_d, m2_d)[0, 1]))
            naive_corrs.append(float(np.corrcoef(m1_n, m2_n)[0, 1]))

        self.assertLess(abs(float(np.mean(dedup_corrs))), 0.12)
        self.assertGreater(float(np.mean(naive_corrs)), 0.80)

    def test_08_four_shard_bowtie2_top2_mapreduce(self) -> None:
        """Test 8: 4-shard Top-2 (AS_best, AS_second) merger matches single-pool exact Top-2."""
        sg = SplitGuard()

        def _pair(qname: str, chrom: str, pos1: int, flen: int, as_s: int, xs_s: int | None = None) -> str:
            xs = f"\tXS:i:{xs_s}" if xs_s is not None else ""
            p2 = pos1 + flen - 50
            return (
                f"{qname}\t99\t{chrom}\t{pos1}\t42\t50M\t=\t{p2}\t{flen}\t{'A'*50}\t{'I'*50}\tAS:i:{as_s}{xs}\n"
                f"{qname}\t147\t{chrom}\t{p2}\t42\t50M\t=\t{pos1}\t{-flen}\t{'A'*50}\t{'I'*50}\tAS:i:{as_s}\n"
            )

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            s0, s1, s2, s3, sp = tmp / "sh0.sam", tmp / "sh1.sam", tmp / "sh2.sam", tmp / "sh3.sam", tmp / "single.sam"
            t0 = _pair("q01", "1A", 1001, 147, -1) + _pair("q02", "1A", 2001, 148, -1) + _pair("q03", "2A", 3001, 147, -1) + _pair("q04", "3A", 4001, 146, -1, xs_s=-4)
            t1 = _pair("q01", "1B", 1050, 147, -12) + _pair("q02", "1B", 2050, 148, -3)
            t2 = _pair("q06", "7D", 5001, 150, 0)
            t3 = _pair("q03", "5A", 3050, 147, -2) + _pair("q05", "5A", 6001, 147, 0) + _pair("q06", "6D", 5050, 150, -10)
            for fp, txt in ((s0, t0), (s1, t1), (s2, t2), (s3, t3)):
                fp.write_text(txt, encoding="utf-8")
            # Single-pool query-name-sorted ground truth
            all_lines = sorted((t0 + t1 + t2 + t3).splitlines(keepends=True), key=lambda ln: ln.split("\t", 1)[0])
            sp.write_text("".join(all_lines), encoding="utf-8")

            ret_4, cnt_4 = merge_sharded_sam_top2([s0, s1, s2, s3], species_key="taes_cs", split_guard=sg, min_as_gap=10)
            ret_1, cnt_1 = merge_sharded_sam_top2([sp], species_key="taes_cs", split_guard=sg, min_as_gap=10)
            self.assertEqual([r["qname"] for r in ret_4], ["q01", "q06"])
            self.assertEqual([(r["qname"], r["chrom"], r["start0"], r["end0"], r["as_best"], r["as_second"]) for r in ret_4],
                             [(r["qname"], r["chrom"], r["start0"], r["end0"], r["as_best"], r["as_second"]) for r in ret_1])
            self.assertEqual(cnt_4, cnt_1)
            self.assertEqual(cnt_4["n_rejected_as_gap"], 3)
            self.assertEqual(cnt_4["n_rejected_non_dev"], 1)

    def test_09_guards_ceilings_gates_plots_and_hygiene(self) -> None:
        """Test 9: guard.py refusals, Stage-1A tiers, CGM SE, nulls, coupling, Holm, S1 plots, LOC/AST."""
        sg = SplitGuard()
        for sp, bad_chr in [("hg38", "chr2"), ("hg38", "CHR2"), ("hg38", "2"), ("hg38", "NC_000002.12"), ("spar", "chrII"), ("taes_cs", "5A"), ("mm10", "chr2"), ("hg38", "chrX"), ("hg38", "Mit")]:
            self.assertFalse(sg.is_dev_chrom(sp, bad_chr))
            with self.assertRaises(PermissionError):
                sg.require_dev_chrom(sp, bad_chr)
        for bad_path in ("/d/Conringia_planisiliqua.fa", "/d/PRJNA893232/a.fq", "/d/GSE274066/f.bam", "/d/V2024_TSSanno.gff3", "/d/arm1b_vault_final/x.tsv", "/d/VAL_DEV/c.bed"):
            with self.assertRaises(PermissionError):
                check_path_allowed(bad_path)
        self.assertTrue(verify_pos_lab_readonly(strict=True)["all_zero_asserts"])

        rng = np.random.default_rng(202609)
        offs = np.arange(20.0, 161.0, 1.0)
        p_true = _gaussian_rows(offs, rng.uniform(55.0, 125.0, size=60), sigma=6.0)
        c1 = np.array([rng.multinomial(120, p_true[i]) for i in range(60)], dtype=np.float64)
        c2 = np.array([rng.multinomial(120, p_true[i]) for i in range(60)], dtype=np.float64)
        self.assertEqual(evaluate_stage1a_ceiling(offs, c1, c2, is_chemical_or_benzonase=True)["assigned_tier"], "TIER_1A")
        self.assertEqual(evaluate_stage1a_ceiling(offs, c1, c2, counts_core_half1=c1, counts_core_half2=c2, naked_dna_bias_fraction=0.08)["assigned_tier"], "TIER_1B")
        t1b_bias = evaluate_stage1a_ceiling(offs, c1, c2, counts_core_half1=c1, counts_core_half2=c2, naked_dna_bias_fraction=0.22)
        self.assertEqual(t1b_bias["assigned_tier"], "TIER_2")
        self.assertEqual(t1b_bias["regime_4a_status"], "UNMEASURABLE")
        self.assertEqual(evaluate_stage1a_ceiling(offs, c1, c2, assay_tier_cap="TIER3_AGGREGATE_ONLY")["assigned_tier"], "TIER_3_AGGREGATE_ONLY")

        vals = rng.normal(0.02, 0.05, size=80)
        cgm = two_way_cluster_se(vals, [f"OG{i % 20}" for i in range(80)], [f"BR{i // 20}" for i in range(80)])
        self.assertEqual((cgm["df"], cgm["scope"]), (3, "panel_restricted"))
        nulls = run_block_signflip_and_swap_nulls(
            vals, [i // 4 for i in range(80)], n_perm=100, seed=9,
            gc_covariate=rng.uniform(0.3, 0.7, size=80), breadth_covariate=rng.uniform(1.0, 20.0, size=80),
            swap_score_fn=lambda idx: float(np.mean(vals[idx] * rng.choice([-1.0, 1.0], size=80))),
        )
        self.assertIn("b4_swap_p_one_sided", nulls)

        self.assertTrue(check_dev_pseudosplit_coupling(rng.normal(0.0, 1.0, size=(400, 24)), n_splits=25, seed=1)["passed"])
        self.assertFalse(check_dev_pseudosplit_coupling(rng.normal(0.0, 1.0, size=(400, 1)) + 0.3 * rng.normal(0.0, 1.0, size=(400, 24)), n_splits=25, seed=1)["passed"])
        hb = holm_bonferroni_gate({"obj2": 0.010, "obj4": 0.020, "skipped": None}, alpha_one_sided=0.025)
        self.assertFalse(hb["rejected"]["obj2"])
        self.assertTrue(check_practical_effect_floors(objective="obj2", g_bar_nats=0.006)["passed"])
        self.assertFalse(check_practical_effect_floors(objective="obj4", delta_g_evo_nats=0.004, r_obs=0.05)["passed"])
        tri = project_triad_helmert_rank2(np.array([1.0, 2.0]), np.array([0.5, 1.0]), np.array([0.2, 0.4]))
        self.assertLessEqual(float(np.max(np.abs(tri["helmert_matrix"] @ tri["helmert_matrix"].T - np.eye(2)))), 1e-12)

        with tempfile.TemporaryDirectory() as td:
            p_cal, p_evo = Path(td) / "s1_cal.png", Path(td) / "s1_evo.png"
            r_cal = plot_stipulation_s1_calibration_overlay(
                p_cal, offsets_bp=offs, physical_tracks={"H3Q85C": p_true[0], "Naked DNA": np.ones_like(offs)},
                p0_profile=np.ones_like(offs), p1_profile=p_true[0], q_incoh_profile=np.exp(-0.5 * ((offs - 85.0) / 25.0) ** 2),
                re_z_profile=np.cos(2.0 * np.pi * offs / 10.3), rival_periods_bp=np.linspace(5.5, 25.0, 77),
                rival_gains_nats=np.exp(-0.5 * ((np.linspace(5.5, 25.0, 77) - 10.3) / 0.5) ** 2) * 0.02,
                metrics_summary={"g_total": 0.015, "a_dw_emp": 0.55},
            )
            r_evo = plot_stipulation_s1_evolutionary_displacement(
                p_evo, offsets_bp=offs, phys_profiles_a=c1, phys_profiles_b=c2,
                pred_delta_mu_swap=rng.normal(0.0, 3.0, size=60),
                placebo1_diagnostics={"Est (a)": 0.0, "Est (b')": 0.0, "Broken (b) |t|": 42.0},
                clade_forest_rows=[{"clade": "Yeast PE", "delta_g_evo": 0.008, "ci95_low": 0.002, "ci95_high": 0.014, "scope": "panel_restricted"}],
            )
            self.assertTrue(p_cal.is_file() and p_cal.stat().st_size > 1000 and len(r_cal["sha256"]) == 64)
            self.assertTrue(p_evo.is_file() and p_evo.stat().st_size > 1000 and len(r_evo["sha256"]) == 64)

        for rel in (
            "investigations/tree_of_life/t_tss/guard.py", "investigations/tree_of_life/t_tss/pos_lab_bridge.py",
            "investigations/tree_of_life/t_tss/forecast_softmax.py", "investigations/tree_of_life/t_tss/starts_adapter.py",
            "investigations/tree_of_life/t_tss/map_adapter.py", "investigations/tree_of_life/t_tss/ceiling_and_gates.py",
            "investigations/tree_of_life/t_tss/stipulation_s1_plots.py", "investigations/tree_of_life/t_tss/p4_nulls_and_diagnostics.py",
            "investigations/tree_of_life/t_tss/run_p4_dev_calibration_and_discovery.py", "tests/test_t_tss_p1_adversarial.py",
        ):
            src = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertLessEqual(len(src.splitlines()), 650, msg=f"{rel} exceeds 650 LOC")
            self.assertEqual(sum(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(src))), 0, msg=f"{rel} has AST assert")

    def test_10_end_to_end_genomic_placebo1_gradients_and_tier3(self) -> None:
        """Test 10: End-to-end genomic Placebo-1 (even & odd delta, H1/H2), gradients, Tier-3."""
        rng = np.random.default_rng(202610)
        genome = _rand_dna(rng, 2500)
        c_a, dyad_genomic, half_win = 1000, 1085, 550
        # Verify exact 1101-bp +/- strand index 550 alignment
        s_plus = extract_promoter_sequence(genome, c_a, "+", half_win=half_win)
        s_minus = extract_promoter_sequence(genome, c_a, "-", half_win=half_win)
        self.assertIsNotNone(s_plus)
        self.assertEqual((len(s_plus or ""), len(s_minus or "")), (1101, 1101))
        self.assertEqual(((s_plus or "")[550], (s_minus or "")[550], (s_minus or "")[550 + 37]), (genome[c_a], reverse_complement(genome[c_a]), reverse_complement(genome[c_a - 37])))

        # End-to-end Placebo-1 for BOTH even (+14) and odd (+15) delta_tss and BOTH H1 & H2
        beta = np.array([0.5, 0.3, -0.2], dtype=np.float64)
        for c_b in (1014, 1015):
            for mode in ("H1_midpoint", "H2_intersected"):
                fh = build_frame_h_window_and_mask(float(c_a), float(c_b), mode=mode)
                seq_anc = extract_promoter_sequence(genome, fh["c_anchor"], "+", half_win=half_win)
                self.assertIsNotNone(seq_anc)
                offs_anc = fh["offsets_rel_anchor_bp"]
                holes_anc = fh["union_holes_rel_anchor"]
                rf = extract_promoter_rotational_fields([seq_anc or ""], per_event_holes=[holes_anc], candidate_offsets_bp=offs_anc, half_win=half_win)
                ba = build_baseline_design_tensors([seq_anc or ""], per_event_holes=[holes_anc], candidate_offsets_bp=offs_anc, half_win=half_win, tss_offsets_bp=[fh["tss_offset_a_rel_anchor"]])
                bb = build_baseline_design_tensors([seq_anc or ""], per_event_holes=[holes_anc], candidate_offsets_bp=offs_anc, half_win=half_win, tss_offsets_bp=[fh["tss_offset_b_rel_anchor"]])
                y_fix = _gaussian_rows(fh["offsets_hom_bp"], np.array([float(dyad_genomic)]), sigma=6.0) * 150.0
                fa = fit_baseline_p0(ba["B0_B1_B2"], y_fix, maxiter=30)
                fb = fit_baseline_p0(bb["B0_B1_B2"], y_fix, maxiter=30)
                rot = np.stack([rf["q_incoh"], rf["re_z"], rf["im_z"]], axis=-1)
                sw = score_frame_h_evolutionary_swap(
                    offsets_bp=fh["offsets_hom_bp"], y_counts_a=y_fix, y_counts_b=y_fix,
                    p0_lat_a=fa["p0_lat"], p0_lat_b=fb["p0_lat"], rot_features_a=rot, rot_features_b=rot,
                    beta=beta, valid_mask=rf["valid_mask"],
                )
                self.assertEqual((float(sw["delta_g_evo"][0]), float(sw["delta_mu_swap_rot"][0])), (0.0, 0.0))

        # Verify exact L-BFGS-B gradient (K=None with masked y>0 AND K=PSF) & zero-y safety
        x_t = rng.normal(size=(6, 20, 3))
        y_t = rng.uniform(0.0, 2.0, size=(6, 20))
        y_t[:, 0] = 0.0
        vm = np.ones((6, 20), dtype=bool)
        vm[:, :4] = False
        yn = y_t / np.sum(y_t, axis=1, keepdims=True)
        x_ok = np.where(vm[:, :, None], x_t, 0.0)
        y_eff = np.where(vm, yn, 0.0)
        s_y = np.sum(y_eff, axis=1, keepdims=True)
        err_no_psf = check_grad(
            lambda th: -float(np.sum(np.where(y_eff > 0, y_eff * np.log(np.maximum(_masked_softmax(np.einsum("ngp,p->ng", x_ok, th), vm), 1e-300)), 0.0))) / 6.0,
            lambda th: np.einsum("ng,ngp->p", (s_y * _masked_softmax(np.einsum("ngp,p->ng", x_ok, th), vm) - y_eff) / 6.0, x_ok),
            np.array([0.2, -0.3, 0.1]),
        )
        self.assertLess(err_no_psf, 1e-6)
        # Tier-3 matched-group uses strictly predicted Delta_mu (zero outcome peeking!)
        pred_t3 = rng.normal(0.0, 2.0, size=60)
        t3_a = evaluate_tier3_matched_group_aggregate(pred_t3, np.zeros(60), np.zeros(60), group_size=15)
        self.assertEqual(t3_a["diff_in_diff_bp"], 0.0)
        obs = compute_allelic_observability_profile(np.arange(20.0, 161.0), [80.0], frag_len_bp=[145, 149], frag_len_weights=[0.5, 0.5])
        self.assertTrue(obs["passes_zero_core_snp_filter"] and bool(obs["observable_mask_80"][60]))

    def test_11_audit_regressions_guards_adapters_and_plots(self) -> None:
        """Test 11: Regression tests for all P1 audit fixes across guard/bridge/adapters/gates/plots."""
        # Guard: prefix/substring immunity, missing explicit lock, alias override, hyphenated tokens
        sg_live = SplitGuard()
        if (REPO_ROOT / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json").is_file():
            self.assertTrue(len(sg_live.species_keys()) >= 18 and "mm9" in sg_live.species_keys() and "mm10" in sg_live.species_keys())
        sg_sub = SplitGuard.from_dict({"human": {"dev_chroms": ["chr1"], "vault_final_chroms": ["chr2"]}}, include_fallbacks=True)
        self.assertTrue(sg_sub.is_dev_chrom("hg38", "chr1"))
        for bad in ("chr10", "chr11", "chr18", "chr1_KI270706v1_random", "NC_000002.12", "chr3"):
            self.assertFalse(sg_sub.is_dev_chrom("hg38", bad))
        with self.assertRaises(FileNotFoundError):
            SplitGuard(lock_path="/tmp/nonexistent_t_tss_lock_99999.json")
        with self.assertRaises(PermissionError):
            check_path_allowed("/data/vault-final/x.bed")

        # pos_lab_bridge: exact 46-base mask [-35, +10] + N-base exact KM row-independence + block-invariant dg_approx
        bc = base_coordinates(550, is_half=False)
        bm = holes_to_base_mask(bc, build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,), core_mask_inclusive=(-35, 10)))
        self.assertEqual(int(np.sum(bm)), 46)
        self.assertTrue(bool(bm[550 - 35]) and bool(bm[550 + 10]) and (not bool(bm[550 - 36])) and (not bool(bm[550 + 11])))
        rng = np.random.default_rng(202611)
        s1 = list(_rand_dna(rng, 1101))
        s1[550 + 75 : 550 + 80] = list("NNNNN")
        s1_str, s2_str = "".join(s1), _rand_dna(rng, 1101)
        offs = np.arange(20.0, 161.0, 1.0)
        solo = extract_promoter_rotational_fields([s1_str], candidate_offsets_bp=offs, half_win=550)
        batch = extract_promoter_rotational_fields([s1_str, s2_str], candidate_offsets_bp=offs, half_win=550)
        fin = solo["valid_mask"][0] & batch["valid_mask"][0]
        self.assertLessEqual(float(np.max(np.abs(solo["q_incoh"][0, fin] - batch["q_incoh"][0, fin]))), 1e-13)
        p0_u = np.full((6, offs.size), 1.0 / offs.size)
        y_u = np.full((6, offs.size), 10.0)
        r_nob = scan_rival_periods([s2_str] * 6, candidate_offsets_bp=offs, physical_counts=y_u, p0_probs=p0_u, half_win=550)
        r_blk = scan_rival_periods([s2_str] * 6, candidate_offsets_bp=offs, physical_counts=y_u, p0_probs=p0_u, half_win=550, block_ids=[0, 0, 1, 1, 2, 2])
        self.assertLessEqual(float(np.max(np.abs(r_nob["delta_g_approx"] - r_blk["delta_g_approx"]))), 1e-13)

        # starts_adapter: H+S cigar, deletion MD:Z, and exact - strand 5'-G trim three_prime mirror symmetry
        self.assertEqual(parse_cigar_stats("5H2S30M3S4H"), (30, 2, 3))
        sg_syn = SplitGuard.from_dict({"syn": {"dev_chroms": ["chr1"]}})
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            sam_sym = tmp / "sym5p.sam"
            sam_sym.write_text(
                f"f1\t99\tchr1\t1001\t40\t35M\t=\t1016\t50\tG{'A'*34}\t{'I'*35}\tAS:i:0\tXS:i:-20\tMD:Z:0C34\n"
                f"r1\t83\tchr1\t1966\t40\t35M\t=\t1951\t-50\t{'T'*34}C\t{'I'*35}\tAS:i:0\tXS:i:-20\tMD:Z:34G0\n"
                f"d1\t83\tchr1\t1966\t40\t35M\t=\t1951\t-50\t{'T'*34}C\t{'I'*35}\tAS:i:0\tXS:i:-20\tMD:Z:34^A0\n",
                encoding="utf-8",
            )
            _, mols = parse_sam_bam_5prime(sam_sym, species_key="syn", split_guard=sg_syn, paired_end=True, return_molecules=True)
            self.assertEqual(mols[0], ("chr1", "+", 1001, 1049))
            self.assertEqual(mols[1], ("chr1", "-", 1998, 1950))  # exact 2999-1001 & 2999-1049 mirror!
            self.assertEqual(mols[2], ("chr1", "-", 1999, 1950))  # deletion ^A0 NOT trimmed!
            # map_adapter: unsorted QNAME shard raises ValueError loudly
            bad_sh = tmp / "unsorted.sam"
            bad_sh.write_text(f"q10\t99\tchr1\t100\t42\t50M\t=\t197\t147\t{'A'*50}\t{'I'*50}\tAS:i:0\n"
                              f"q02\t99\tchr1\t100\t42\t50M\t=\t197\t147\t{'A'*50}\t{'I'*50}\tAS:i:0\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                merge_sharded_sam_top2([bad_sh], species_key="syn", split_guard=sg_syn)
            # ceiling_and_gates + stipulation_s1_plots NaN guards
            with self.assertRaises(ValueError):
                two_way_cluster_se(np.array([1.0, np.nan, 2.0]), ["a", "b", "c"], ["x", "y", "x"])
            p_nan = tmp / "nan_evo.png"
            pred_nan = np.concatenate([[np.nan], rng.normal(0.0, 1.0, size=19)])
            r_nan = plot_stipulation_s1_evolutionary_displacement(
                p_nan, offsets_bp=offs, phys_profiles_a=np.ones((20, offs.size)), phys_profiles_b=np.ones((20, offs.size)),
                pred_delta_mu_swap=pred_nan, placebo1_diagnostics={"a": 0.0}, clade_forest_rows=[],
            )
            self.assertEqual(sum(r_nan["strata_counts"]), 19)

    def test_12_p4_v04_homologous_cut73_wheat_tier3_and_b4_vectorization(self) -> None:
        """Test 12: Homologous col_to_phys projection (0bp drift + gap mask), cut73/wheat TIER_3, B4 vectorization."""
        rng = np.random.default_rng(202612)
        offs = np.arange(20.0, 161.0, 1.0)
        n_ev = 24
        seqs_a = [_rand_dna(rng, 1101) for _ in range(n_ev)]
        seqs_b = [_rand_dna(rng, 1101) for _ in range(n_ev)]
        holes = [[(-35.0, 11.0)]] * n_ev
        c2p_a = np.tile(np.arange(20, 161, dtype=np.int16), (n_ev, 1))
        c2p_b = np.tile(np.arange(24, 165, dtype=np.int16), (n_ev, 1))
        c2p_a[:, 10] = -32768
        rf_hom_b = build_homologous_rotational_features(seqs_b, holes, c2p_b, model_variant="m2", regime="4B", offsets_w=offs, feature_scales=[1.0, 1.0, 1.0])
        rf_phys_b = build_rotational_features(seqs_b, holes, model_variant="m2", regime="4B", offsets_bp=np.arange(24.0, 165.0, 1.0), feature_scales=[1.0, 1.0, 1.0])
        self.assertLessEqual(float(np.max(np.abs(rf_hom_b["rot_features"] - rf_phys_b["rot_features"]))), 1e-13)
        rf_hom_a = build_homologous_rotational_features(seqs_a, holes, c2p_a, model_variant="m2", regime="4B", offsets_w=offs, feature_scales=[1.0, 1.0, 1.0])
        self.assertFalse(bool(np.any(rf_hom_a["valid_mask"][:, 10])))

        # Vectorized _fast_p1_obs parity vs predict_rotational_p1 (<= 1e-13)
        p0 = _gaussian_rows(offs, np.full(n_ev, 85.0), sigma=20.0)
        beta = np.array([0.4, 0.25, 0.15])
        vm = rf_hom_a["valid_mask"] & rf_hom_b["valid_mask"]
        tlog = np.einsum("ngr,r->ng", np.where(vm[:, :, None], rf_hom_b["rot_features"], 0.0), beta)
        for psf in (None, build_psf_matrix(offs, 3.0)):
            _, p1_ref = predict_rotational_p1(p0, rf_hom_b["rot_features"], beta, psf_kernel=psf, valid_mask=vm)
            p1_fast = _fast_p1_obs(_norm_p0_masked(p0, vm), tlog, vm, psf)
            self.assertLessEqual(float(np.max(np.abs(p1_ref - p1_fast))), 1e-13)

        # TIER_3 routing for Mammal cut73 & Wheat triads: Placebo-1==0, suppresses per-promoter & _raw_delta_g
        ya = np.array([rng.multinomial(60, p0[i]) for i in range(n_ev)], dtype=np.float64)
        yb = np.array([rng.multinomial(60, p0[i]) for i in range(n_ev)], dtype=np.float64)
        yd = np.array([rng.multinomial(60, p0[i]) for i in range(n_ev)], dtype=np.float64)
        rt_t3 = {"assigned_tier": "TIER_3_AGGREGATE_ONLY", "allow_individual_4a": False, "allow_individual_4b": False, "allow_tier3_aggregate": True, "hard_refuse_discovery": False}
        blks = np.asarray([f"chr1:{i // 4}" for i in range(n_ev)], dtype=str)
        ogs = np.asarray([f"OG{i}" for i in range(n_ev)], dtype=str)
        pair_res = evaluate_frame_h_pair_arm(
            {"pair_key": "PAIR_MET_03_MMUL_CFAM_CD4", "track": "cut73", "stratum": "all", "offsets_w": offs, "seq_a": seqs_a, "seq_b": seqs_b, "y_a": ya, "y_b": yb, "c_tss_a": np.zeros(n_ev), "c_tss_b": np.zeros(n_ev), "delta_tss_bp": np.zeros(n_ev), "col_to_phys_a_w20_160": c2p_a, "col_to_phys_b_w20_160": c2p_b, "union_core_holes": holes, "block_ids": blks, "orthogroup_ids": ogs},
            beta_frozen=beta, feature_scales=[1.0, 1.0, 1.0], model_variant="m2", regime="4B", sigma_meas_a=6.0, sigma_meas_b=6.0, tier_routing=rt_t3, n_perm=10, seed=12,
        )
        self.assertTrue(pair_res["per_promoter_suppressed_by_tier3_routing"] and pair_res["placebo1_and_oracle"]["exact_zero_passed"] and "_raw_delta_g" not in pair_res and pair_res["feature_projection_mode"] == "homologous_col_to_phys")
        tr_res = evaluate_wheat_triad_arm(
            {"offsets_w": offs, "seq_a": seqs_a, "seq_b": seqs_b, "seq_d": seqs_a, "y_a": ya, "y_b": yb, "y_d": yd, "c_tss_a": np.zeros(n_ev), "c_tss_b": np.zeros(n_ev), "c_tss_d": np.zeros(n_ev), "union_core_holes": holes, "block_ids": blks, "triad_ids": ogs},
            beta_frozen=beta, feature_scales=[1.0, 1.0, 1.0], model_variant="m2", sigma_meas_bp=6.0, tier_routing=rt_t3, n_perm=10, seed=12,
        )
        self.assertTrue(tr_res["per_promoter_suppressed_by_tier3_routing"] and tr_res["placebo1_and_oracle"]["exact_zero_passed"] and "_raw_delta_g" not in tr_res)

        # Panel-restricted branch-stratified OG-SE avoids G_br=2 -> df=1 trap while reporting CGM alongside
        inf = _pooled_obj4_inference(rng.normal(0.01, 0.02, size=60), np.asarray([f"OG{i % 30}" for i in range(60)]), np.asarray(["BR1"] * 30 + ["BR2"] * 30))
        self.assertEqual(inf["panel_restricted_branch_stratified_og_se"]["df"], 29)
        self.assertEqual((inf["cgm_two_way_generalizable_se"]["g_branch"], inf["cgm_two_way_generalizable_se"]["df"]), (2, 1))


if __name__ == "__main__":
    unittest.main()
