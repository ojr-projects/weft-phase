"""Strict numerical parity & invariance tests for Rust `corduroy` vs Python `weft_phase v1.1.0`."""
from __future__ import annotations

import unittest
import numpy as np
from scipy.signal.windows import dpss

import corduroy
from weft_phase.analysis import (
    _compare_paired_a1,
    _collect_local_pools_across_chroms,
    _encode_chrom_seq_and_kmers,
    _encode_windows_from_seqb,
    run_mapfree_scan as py_run_mapfree_scan,
)
from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0_IDX,
    N_ON,
    T_STEP_146,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    wrap_deg,
)


def _make_seq(length: int, seed: int = 123) -> str:
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(np.array(list("ACGT")), size=length).tolist())


class TestCorduroyParity(unittest.TestCase):
    def test_dpss0_parity(self) -> None:
        for length in (146, 147, 251, 501):
            w_py = dpss(length, 1.0, Kmax=1)[0]
            w_rs = corduroy.dpss0_rs(length, 1.0)
            diff = float(np.max(np.abs(w_rs - w_py)))
            self.assertLess(diff, 1e-13, f"dpss0 mismatch at L={length}: {diff}")

    def test_build_masked_gls_matrix_parity(self) -> None:
        for t_coords in (T_STEP_146, T_STEP_147_HALF):
            for m_rad in (5.0, 6.0, 10.0, 12.0, 15.0):
                for taper in ("dpss", "boxcar"):
                    p_py = build_masked_gls_matrix(t_coords, ALL_FREQS, mask_radius=m_rad, taper=taper, nw=1.0)
                    p_rs = corduroy.build_masked_gls_matrix_rs(t_coords, ALL_FREQS, mask_radius=m_rad, taper=taper, nw=1.0)
                    diff = float(np.max(np.abs(p_rs - p_py)))
                    self.assertLess(diff, 1e-13, f"GLS matrix mismatch M={m_rad} taper={taper}: {diff}")

    def test_proj_gls_batch_parity(self) -> None:
        tmpls = load_mouse_templates()
        rng = np.random.default_rng(77)
        for is_half, m_rad, t_coords, win_len in ((False, 5, T_STEP_146, 147), (True, 6, T_STEP_147_HALF, 148)):
            tmpl = tmpls[m_rad]
            p_mat = build_masked_gls_matrix(t_coords, ALL_FREQS, mask_radius=float(m_rad), taper="dpss", nw=1.0)
            enc = rng.integers(0, 5, size=(64, win_len), dtype=np.uint8)
            w_list = [tmpl["w_ww"].conj(), tmpl["w12"].conj()]
            z_py = proj_gls_batch(enc, p_mat, w_list)
            z_rs = corduroy.proj_gls_batch_rs(enc, p_mat, w_list)
            for ch in range(2):
                diff = float(np.max(np.abs(z_rs[ch] - z_py[ch])))
                self.assertLess(diff, 1e-13, f"proj_gls_batch mismatch is_half={is_half} ch={ch}: {diff}")

            # Empty batch check
            enc_empty = np.empty((0, win_len), dtype=np.uint8)
            z_py0 = proj_gls_batch(enc_empty, p_mat, w_list)
            z_rs0 = corduroy.proj_gls_batch_rs(enc_empty, p_mat, w_list)
            for ch in range(2):
                self.assertEqual(z_rs0[ch].shape, z_py0[ch].shape)

    def test_match_local_ktwins_invariants_and_bruteforce_parity(self) -> None:
        for is_half in (False, True):
            seq = _make_seq(8000, seed=55 + int(is_half))
            seq_b, k2, k3 = _encode_chrom_seq_and_kmers(seq)
            win_ok = np.ones(len(seq), dtype=bool)
            win_ok[1200:1600] = False
            raw = np.arange(300, 7500, 213, dtype=np.int64)
            raw = raw[(win_ok[raw] & win_ok[raw + 1]) if is_half else win_ok[raw]]

            # Restrict valid positions via k-mer pool matching brute force when nt <= 8
            kp, kidx, flat_tw, lens, n_unm = corduroy.match_local_ktwins_rs(
                raw, seq_b, win_ok, is_half=is_half, k_twins=8, d_min=200, d_max=500, seed=101
            )
            kp2, _, flat_tw2, lens2, n_unm2 = corduroy.match_local_ktwins_rs(
                raw, seq_b, win_ok, is_half=is_half, k_twins=8, d_min=200, d_max=500, seed=101
            )
            self.assertTrue(np.array_equal(kp, kp2))
            self.assertTrue(np.array_equal(flat_tw, flat_tw2))
            self.assertTrue(np.array_equal(lens, lens2))
            self.assertEqual(n_unm, n_unm2)

            ends = np.cumsum(lens)
            starts = ends - lens
            for i, p in enumerate(kp.tolist()):
                tw = flat_tw[int(starts[i]) : int(ends[i])]
                self.assertEqual(np.unique(tw).size, tw.size)
                dists = np.abs(tw - p)
                self.assertTrue(np.all((dists >= 200) & (dists <= 500)))
                self.assertTrue(np.all(win_ok[tw]))
                if is_half:
                    self.assertTrue(np.all(win_ok[tw + 1]))
                    self.assertTrue(np.all(k2[tw] == k2[p]))
                else:
                    self.assertTrue(np.all(k3[tw - 1] == k3[p - 1]))

            # High k_twins=1000 captures ALL valid controls => exact set equality with Python pools
            kp_all, _, f_all, l_all, _ = corduroy.match_local_ktwins_rs(
                raw, seq_b, win_ok, is_half=is_half, k_twins=1000, d_min=200, d_max=500, seed=101
            )
            py_kp, _, py_pools, _, _ = _collect_local_pools_across_chroms(
                ["chr1"], {"chr1": seq}, {"chr1": win_ok}, {"chr1": raw}, None, False,
                is_half, 200, 500, 1000, np.random.default_rng(101),
            )
            self.assertTrue(np.array_equal(kp_all, py_kp["chr1"]))
            e_all = np.cumsum(l_all)
            s_all = e_all - l_all
            for i in range(kp_all.size):
                rs_set = set(f_all[int(s_all[i]) : int(e_all[i])].tolist())
                py_set = set(py_pools["chr1"][i].tolist())
                self.assertEqual(rs_set, py_set)

    def test_run_a1_from_matched_exact_parity(self) -> None:
        tmpls = load_mouse_templates()
        rng = np.random.default_rng(999)
        for is_half, m_rad in ((False, 5), (True, 6)):
            seqs = {"chr1": _make_seq(250_000, seed=11), "chr2": _make_seq(250_000, seed=12)}
            win_ok = {c: np.ones(len(s), dtype=bool) for c, s in seqs.items()}
            seqb = {c: BASE_LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)] for c, s in seqs.items()}

            matched = {}
            groups = {}
            for ci, c in enumerate(sorted(seqs.keys())):
                ev = np.arange(500, 240_000, 310, dtype=np.int64)
                kp, kidx, ft, lns, _ = corduroy.match_local_ktwins_rs(
                    ev, seqb[c], win_ok[c], is_half=is_half, k_twins=8, d_min=200, d_max=500, seed=300 + ci
                )
                matched[c] = (kp, ft, lns)
                groups[c] = (np.arange(kp.size, dtype=np.int32) % 25) + 1  # >= 20 donor groups

            for use_grp in (False, True):
                t_step = T_STEP_147_HALF if is_half else T_STEP_146
                r_end = 75 if is_half else 74
                p_mat = build_masked_gls_matrix(t_step, ALL_FREQS, mask_radius=float(m_rad), taper="dpss", nw=1.0)
                w_list = [tmpls[m_rad]["w_ww"].conj(), tmpls[m_rad]["w12"].conj()]

                mb_acc: dict[int, list[np.ndarray]] = {}
                for ci, c in enumerate(sorted(seqs.keys())):
                    kp, ft, lns = matched[c]
                    z_ev = proj_gls_batch(_encode_windows_from_seqb(seqb[c], kp, r_end), p_mat, w_list)
                    z_tw = proj_gls_batch(_encode_windows_from_seqb(seqb[c], ft, r_end), p_mat, w_list)
                    ends = np.cumsum(lns)
                    starts = ends - lns
                    for i in range(kp.size):
                        mb_id = int(groups[c][i]) if use_grp else (ci * 1_000_000 + int(kp[i]) // 10_000)
                        if mb_id not in mb_acc:
                            mb_acc[mb_id] = [np.zeros(ALL_FREQS.size, dtype=np.complex128), np.zeros(ALL_FREQS.size, dtype=np.complex128)]
                        s0, e0 = int(starts[i]), int(ends[i])
                        for ch in range(2):
                            mb_acc[mb_id][ch] += z_ev[ch][i] - z_tw[ch][s0:e0].mean(axis=0)

                sorted_ids = sorted(mb_acc.keys())
                B = len(sorted_ids)
                n_perm = 200
                signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
                rs = corduroy.run_a1_from_matched_rs(
                    seqb,
                    matched,
                    groups_dict=(groups if use_grp else None),
                    mask_radius=m_rad,
                    is_half=is_half,
                    n_perm=n_perm,
                    n_boot=200,
                    seed=42,
                    explicit_signs=signs,
                )
                n_pairs = sum(v[0].size for v in matched.values())
                self.assertEqual(rs["n_a1_pairs"], n_pairs)
                self.assertEqual(rs["n_clusters"], B)

                for ch, m_name in ((0, "WW-SS"), (1, "rank12")):
                    Z_mb = np.vstack([mb_acc[mid][ch] for mid in sorted_ids])
                    z_bar = Z_mb.sum(axis=0) / n_pairs
                    s1_py = np.abs(z_bar) ** 2
                    r_nb_py, d_nb_py = narrowband_metrics(s1_py[:N_ON], s1_py[N_ON:])
                    phi_py = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
                    p_s1 = np.abs((signs @ Z_mb) / n_pairs) ** 2
                    p_fwer_py = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_py[:N_ON])))) / (n_perm + 1.0))
                    p_f0_py = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_py[F0_IDX]))) / (n_perm + 1.0))
                    var_mb = float(np.sum(np.abs(Z_mb[:, F0_IDX]) ** 2)) / (n_pairs ** 2)
                    snr_py = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_mb, 1e-18)))

                    rc = rs[m_name]
                    self.assertLess(float(np.max(np.abs(np.asarray(rc["s1_spectrum_raw"]) - s1_py))), 1e-13)
                    self.assertAlmostEqual(rc["R_nb_raw"], r_nb_py, delta=1e-12)
                    self.assertAlmostEqual(rc["Delta_nb_raw"], d_nb_py, delta=1e-13)
                    self.assertAlmostEqual(rc["snr_z_f0_raw"], snr_py, delta=1e-12)
                    self.assertAlmostEqual(abs(wrap_deg(rc["phi_pred_deg_raw"] - phi_py)), 0.0, delta=1e-11)
                    self.assertAlmostEqual(rc["p_FWER"], round(p_fwer_py, 5), places=5)
                    self.assertAlmostEqual(rc["p_f0"], round(p_f0_py, 5), places=5)

    def test_compare_paired_a1_exact_parity(self) -> None:
        rng = np.random.default_rng(2026)
        B_tot = 40
        cell_ids = np.arange(0, 35, dtype=np.int64)
        nak_ids = np.arange(5, B_tot, dtype=np.int64)
        cell_n = rng.integers(10, 120, size=cell_ids.size).astype(np.float64)
        nak_n = rng.integers(5, 80, size=nak_ids.size).astype(np.float64)
        F = ALL_FREQS.size
        cell_z = rng.normal(size=(cell_ids.size, F)) + 1j * rng.normal(size=(cell_ids.size, F))
        nak_z = rng.normal(size=(nak_ids.size, F)) + 1j * rng.normal(size=(nak_ids.size, F))

        # Build identical swaps for deterministic check
        n_perm = 300
        all_ids = sorted(set(cell_ids.tolist()) | set(nak_ids.tolist()))
        swaps = rng.integers(0, 2, size=(n_perm, len(all_ids))).astype(np.float64)

        zc_dict = {int(m): cell_z[i] for i, m in enumerate(cell_ids.tolist())}
        nc_dict = {int(m): float(cell_n[i]) for i, m in enumerate(cell_ids.tolist())}
        zn_dict = {int(m): nak_z[i] for i, m in enumerate(nak_ids.tolist())}
        nn_dict = {int(m): float(nak_n[i]) for i, m in enumerate(nak_ids.tolist())}

        # Compute exact Python swap directly with same `swaps`
        z0 = np.zeros(F, dtype=np.complex128)
        Zc = np.vstack([zc_dict.get(m, z0) for m in all_ids])
        Zn = np.vstack([zn_dict.get(m, z0) for m in all_ids])
        nc = np.array([nc_dict.get(m, 0.0) for m in all_ids], dtype=np.float64)
        nn = np.array([nn_dict.get(m, 0.0) for m in all_ids], dtype=np.float64)
        zc_bar = Zc.sum(axis=0) / nc.sum()
        zn_bar = Zn.sum(axis=0) / nn.sum()
        obs_diff = float(abs(zc_bar[F0_IDX]) - abs(zn_bar[F0_IDX]))
        u_c = zc_bar[F0_IDX] / abs(zc_bar[F0_IDX])
        proj_diff = float(np.real((zc_bar[F0_IDX] - zn_bar[F0_IDX]) * np.conj(u_c)))
        nc_p = np.maximum((1.0 - swaps) @ nc + swaps @ nn, 1.0)
        nn_p = np.maximum((1.0 - swaps) @ nn + swaps @ nc, 1.0)
        zc_p = ((1.0 - swaps) @ Zc + swaps @ Zn) / nc_p[:, None]
        zn_p = ((1.0 - swaps) @ Zn + swaps @ Zc) / nn_p[:, None]
        v_scale = (1.0 / nc.sum() + 1.0 / nn.sum()) / (1.0 / nc_p + 1.0 / nn_p)
        p_s1 = (np.abs(zc_p - zn_p) ** 2) * v_scale[:, None]
        obs_s1 = np.abs(zc_bar - zn_bar) ** 2
        p_swap_py = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(obs_s1[:N_ON])))) / (n_perm + 1.0))
        p_f0_py = float((1 + np.sum(p_s1[:, F0_IDX] >= float(obs_s1[F0_IDX]))) / (n_perm + 1.0))

        rs_sw = corduroy.compare_paired_a1_rs(
            cell_ids, cell_n, cell_z, nak_ids, nak_n, nak_z,
            n_perm=n_perm, n_boot=200, seed=101, explicit_swaps=swaps,
        )
        self.assertEqual(rs_sw["n_clusters"], len(all_ids))
        self.assertAlmostEqual(rs_sw["amp_diff_cell_minus_naked_raw"], obs_diff, delta=1e-12)
        self.assertAlmostEqual(rs_sw["proj_diff_along_cell_phase_raw"], proj_diff, delta=1e-12)
        self.assertAlmostEqual(rs_sw["p_swap_raw"], p_swap_py, delta=1e-12)
        self.assertAlmostEqual(rs_sw["p_f0_swap_raw"], p_f0_py, delta=1e-12)

        # Also smoke-check `_compare_paired_a1` schema compatibility
        py_sw = _compare_paired_a1(zc_dict, nc_dict, zn_dict, nn_dict, n_perm=100, n_boot=100, seed=101)
        self.assertEqual(rs_sw["n_clusters"], py_sw["n_clusters"])

    def test_end_to_end_scan_parity_modes(self) -> None:
        rng = np.random.default_rng(314)
        length = 450_000
        arr = rng.choice(np.array(list("ACGT")), size=length)
        evs = np.arange(400, length - 400, 320, dtype=np.int64)
        for c in evs:
            for d in range(-70, 71):
                if abs(d) <= 6:
                    continue
                ph = np.cos(2.0 * np.pi * d / 10.3)
                if ph > 0.3 and rng.random() < 0.65:
                    arr[c + d] = "G" if rng.random() < 0.5 else "C"
                elif ph < -0.3 and rng.random() < 0.65:
                    arr[c + d] = "A" if rng.random() < 0.5 else "T"

        seqs = {"chr1": "".join(arr.tolist())}
        win_ok = {"chr1": np.ones(length, dtype=bool)}
        events = {"chr1": evs}
        naked = {"chr1": np.arange(450, length - 450, 330, dtype=np.int64)}

        r_py = py_run_mapfree_scan(
            seqs, events, win_ok, mask_radius=6, is_half=True, k_twins=8,
            naked_events_by_c=naked, n_perm=200, n_boot=200, seed=42,
        )
        r_rs = corduroy.run_mapfree_scan(
            seqs, events, win_ok, mask_radius=6, is_half=True, k_twins=8,
            naked_events_by_c=naked, n_perm=200, n_boot=200, seed=42,
        )
        self.assertEqual(r_rs["event_qc"]["n_thinned"], r_py["event_qc"]["n_thinned"])
        self.assertEqual(r_rs["A1"]["n_a1_pairs"], r_py["A1"]["n_a1_pairs"])
        self.assertTrue(r_rs["A1"]["rank12"]["passes_joint_A1_gate"])
        self.assertTrue(r_py["A1"]["rank12"]["passes_joint_A1_gate"])
        self.assertEqual(r_rs["A1"]["rank12"]["sign"], "OUT")
        self.assertAlmostEqual(abs(wrap_deg(r_rs["A1"]["rank12"]["phi_pred_deg"] - r_py["A1"]["rank12"]["phi_pred_deg"])), 0.0, delta=6.0)
        self.assertLess(r_rs["paired_cell_vs_naked_A1"]["p_swap"], 0.02)

        # Sparse band fallback trigger test ([200, 1500] triggered via sparse valid mask)
        evs_sp = evs[evs < length - 1500]
        win_sparse = {"chr1": np.zeros(length, dtype=bool)}
        win_sparse["chr1"][evs_sp] = True
        for offset in (300, 900, 1200):
            win_sparse["chr1"][evs_sp + offset] = True
        # Give each event twins mostly at +900..+1300 so [200, 500] K_eff < 4.0 triggers fallback
        for offset in (900, 1000, 1100, 1200, 1300):
            idx = evs_sp + offset
            win_sparse["chr1"][idx] = True
            for i_c, c in enumerate(evs_sp):
                arr[idx[i_c] - 1 : idx[i_c] + 2] = arr[c - 1 : c + 2]
        seqs_sp = {"chr1": "".join(arr.tolist())}
        rs_fb = corduroy.run_mapfree_scan(seqs_sp, {"chr1": evs_sp}, win_sparse, mask_radius=5, k_twins=8, n_perm=100, n_boot=100, seed=7)
        py_fb = py_run_mapfree_scan(seqs_sp, {"chr1": evs_sp}, win_sparse, mask_radius=5, k_twins=8, n_perm=100, n_boot=100, seed=7)
        self.assertTrue(rs_fb["A1"]["band_fallback_triggered"])
        self.assertTrue(py_fb["A1"]["band_fallback_triggered"])
        self.assertEqual(rs_fb["A1"]["control_band_bp"], [200, 1500])

    def test_chunk_boundary_groups_fallback_controls_and_validation(self) -> None:
        # 1. Multi-chunk (> 10,000 events) parity in run_a1_from_matched_rs
        tmpls = load_mouse_templates()
        rng = np.random.default_rng(1234)
        length = 300_000
        seq = _make_seq(length, seed=88)
        seqb = {"chr1": BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]}
        win_ok = np.ones(length, dtype=bool)
        ev_dense = np.arange(500, 290_000, 23, dtype=np.int64)  # ~12,587 events > chunk_sz=10,000
        kp, _, ft, lns, _ = corduroy.match_local_ktwins_rs(
            ev_dense, seqb["chr1"], win_ok, is_half=False, k_twins=4, d_min=200, d_max=400, seed=19
        )
        self.assertGreater(kp.size, 10_500)
        matched = {"chr1": (kp, ft, lns)}

        p_mat = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss", nw=1.0)
        w_list = [tmpls[5]["w_ww"].conj(), tmpls[5]["w12"].conj()]
        z_ev = proj_gls_batch(_encode_windows_from_seqb(seqb["chr1"], kp, 74), p_mat, w_list)
        z_tw = proj_gls_batch(_encode_windows_from_seqb(seqb["chr1"], ft, 74), p_mat, w_list)
        ends = np.cumsum(lns)
        starts = ends - lns
        mb_acc: dict[int, list[np.ndarray]] = {}
        for i in range(kp.size):
            mb_id = int(kp[i]) // 10_000
            if mb_id not in mb_acc:
                mb_acc[mb_id] = [np.zeros(ALL_FREQS.size, dtype=np.complex128), np.zeros(ALL_FREQS.size, dtype=np.complex128)]
            s0, e0 = int(starts[i]), int(ends[i])
            for ch in range(2):
                mb_acc[mb_id][ch] += z_ev[ch][i] - z_tw[ch][s0:e0].mean(axis=0)
        sorted_ids = sorted(mb_acc.keys())
        signs = rng.choice(np.array([-1.0, 1.0]), size=(50, len(sorted_ids)))
        rs_chunk = corduroy.run_a1_from_matched_rs(
            seqb, matched, mask_radius=5, is_half=False, n_perm=50, n_boot=50, seed=7, explicit_signs=signs
        )
        z_sum_r12 = np.vstack([mb_acc[mid][1] for mid in sorted_ids]).sum(axis=0) / kp.size
        s1_r12_py = np.abs(z_sum_r12) ** 2
        self.assertLess(float(np.max(np.abs(np.asarray(rs_chunk["rank12"]["s1_spectrum_raw"]) - s1_r12_py))), 1e-13)

        # 2. use_groups (>= 20 groups) + paired naked gmb_acc 10-kb swap vs (< 20 groups) fallback
        evs_g = np.arange(500, 290_000, 350, dtype=np.int64)
        grps_25 = (np.arange(evs_g.size, dtype=np.int32) % 25) + 1
        grps_5 = (np.arange(evs_g.size, dtype=np.int32) % 5) + 1
        nak_g = np.arange(650, 290_000, 360, dtype=np.int64)
        rs_grp = corduroy.run_mapfree_scan(
            {"chr1": seq}, {"chr1": evs_g}, {"chr1": win_ok},
            groups_by_c={"chr1": grps_25}, naked_events_by_c={"chr1": nak_g}, n_perm=50, n_boot=50, seed=11,
        )
        self.assertEqual(rs_grp["A1"]["cluster_unit"], "user_groups")
        self.assertEqual(rs_grp["A1"]["n_clusters"], 25)
        self.assertIn("paired_cell_vs_naked_A1", rs_grp)
        self.assertGreaterEqual(rs_grp["paired_cell_vs_naked_A1"]["n_clusters"], 20)

        rs_fb_grp = corduroy.run_mapfree_scan(
            {"chr1": seq}, {"chr1": evs_g}, {"chr1": win_ok},
            groups_by_c={"chr1": grps_5}, n_perm=50, n_boot=50, seed=11,
        )
        self.assertEqual(rs_fb_grp["A1"]["cluster_unit"], "10kb_macroblocks")

        # 3. controls_by_c mode
        ctrls = np.arange(550, 290_000, 350, dtype=np.int64)
        rs_ctrl = corduroy.run_mapfree_scan(
            {"chr1": seq}, {"chr1": evs_g}, {"chr1": win_ok},
            controls_by_c={"chr1": ctrls}, n_perm=50, n_boot=50, seed=11,
        )
        self.assertEqual(rs_ctrl["A1"]["k_twins_requested"], 1)
        self.assertIsNone(rs_ctrl["A1"]["control_band_bp"])

        # 4. PyO3 ValueError validation on invalid inputs (no Rust panics)
        with self.assertRaises(ValueError):
            corduroy.match_local_ktwins_rs(evs_g, seqb["chr1"], win_ok[:100], k_twins=8)
        with self.assertRaises(ValueError):
            corduroy.match_local_ktwins_rs(evs_g, seqb["chr1"], win_ok, d_min=0, d_max=500)
        with self.assertRaises(ValueError):
            corduroy.run_mapfree_scan({"chr1": seq}, {"chr1": evs_g}, {"chr1": win_ok}, mask_radius=99)


if __name__ == "__main__":
    unittest.main()
