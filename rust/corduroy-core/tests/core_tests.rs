use std::collections::BTreeMap;

use corduroy_core::{
    all_freqs, build_masked_gls_matrix, dpss0, encode_ascii, greedy_thin_positions,
    load_mouse_templates, proj_gls_batch_flat, proj_gls_batch_windows, run_mapfree_scan_core,
    t_step_146, LocalKmerIndex, ScanConfig, Taper,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

#[test]
fn test_dpss0_unit_norm_and_symmetry() {
    for &len in &[146usize, 147, 251, 501] {
        let w = dpss0(len, 1.0);
        assert_eq!(w.len(), len);
        let norm_sq: f64 = w.iter().map(|&x| x * x).sum();
        assert!((norm_sq - 1.0).abs() < 1e-13, "norm_sq={norm_sq}");
        for i in 0..len / 2 {
            assert!((w[i] - w[len - 1 - i]).abs() < 1e-13);
            assert!(w[i] > 0.0);
        }
    }
}

#[test]
fn test_templates_loaded() {
    let tmpls = load_mouse_templates();
    for m in &[5, 6, 10, 12, 15] {
        assert!(tmpls.contains_key(m), "missing template M={m}");
    }
}

#[test]
fn test_proj_flat_matches_windows_exact() {
    let tmpl = &load_mouse_templates()[&5];
    let p_mat = build_masked_gls_matrix(t_step_146(), all_freqs(), 5.0, Taper::Dpss, 1.0);
    let mut rng = ChaCha8Rng::seed_from_u64(123);
    let bases = b"ACGTN";
    let seq: Vec<u8> = (0..1000).map(|_| bases[rng.gen_range(0..5)]).collect();
    let seq_b = encode_ascii(&seq);
    let positions = vec![120i64, 250, 500, 777];

    let flat_res = proj_gls_batch_flat(
        &seq_b,
        &positions,
        -73,
        &p_mat,
        &[tmpl.w_ww_conj, tmpl.w12_conj],
    );

    let win_len = 147usize;
    let mut wins = Vec::with_capacity(positions.len() * win_len);
    for &p in &positions {
        let st = (p - 73) as usize;
        wins.extend_from_slice(&seq_b[st..st + win_len]);
    }
    let win_res = proj_gls_batch_windows(
        &wins,
        positions.len(),
        win_len,
        &p_mat,
        &[tmpl.w_ww_conj, tmpl.w12_conj],
    );

    for ch in 0..2 {
        assert_eq!(flat_res[ch].len(), win_res[ch].len());
        for (a, b) in flat_res[ch].iter().zip(win_res[ch].iter()) {
            assert!((*a - *b).norm() < 1e-14);
        }
    }
}

#[test]
fn test_local_kmer_ktwins_invariants() {
    let mut rng = ChaCha8Rng::seed_from_u64(77);
    let bases = b"ACGT";
    let l = 6000usize;
    let seq: Vec<u8> = (0..l).map(|_| bases[rng.gen_range(0..4)]).collect();
    let seq_b = encode_ascii(&seq);
    let win_ok = vec![1u8; l];

    for &is_half in &[false, true] {
        let idx = LocalKmerIndex::build(&seq_b, &win_ok, is_half);
        let raw: Vec<i64> = (1000..5000).step_by(211).collect();
        let mt1 = idx.sample_k_twins(&raw, 8, 200, 500, 99);
        let mt2 = idx.sample_k_twins(&raw, 8, 200, 500, 99);
        assert_eq!(mt1.kept_pos, mt2.kept_pos);
        assert_eq!(mt1.flat_twins, mt2.flat_twins);
        assert_eq!(mt1.lens, mt2.lens);

        let mut off = 0usize;
        for (i, &p) in mt1.kept_pos.iter().enumerate() {
            let ln = mt1.lens[i] as usize;
            assert!((1..=8).contains(&ln));
            let tws = &mt1.flat_twins[off..off + ln];
            off += ln;
            let mut uniq = tws.to_vec();
            uniq.sort_unstable();
            uniq.dedup();
            assert_eq!(uniq.len(), tws.len(), "duplicate twin selected");
            let code_ev = idx.codes[p as usize];
            for &tw in tws {
                let d = (tw - p).abs();
                assert!((200..=500).contains(&d), "bad dist {d}");
                assert_eq!(idx.codes[tw as usize], code_ev);
            }
        }
    }
}

#[test]
fn test_greedy_thin_and_synthetic_scan_recovery() {
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let l = 350_000usize;
    let mut seq = Vec::with_capacity(l);
    let bases = b"ACGT";
    for _ in 0..l {
        seq.push(bases[rng.gen_range(0..4)]);
    }
    let mut evs = Vec::new();
    for c in (400..l - 400).step_by(350) {
        evs.push(c as i64);
        for d in -70i64..=70 {
            if d.abs() <= 5 {
                continue;
            }
            let pos = (c as i64 + d) as usize;
            let phase = (2.0 * std::f64::consts::PI * (d as f64) / 10.3).cos();
            if phase > 0.3 && rng.gen::<f64>() < 0.7 {
                seq[pos] = if rng.gen::<bool>() { b'A' } else { b'T' };
            } else if phase < -0.3 && rng.gen::<f64>() < 0.7 {
                seq[pos] = if rng.gen::<bool>() { b'G' } else { b'C' };
            }
        }
    }

    let thinned = greedy_thin_positions(&evs, 200, 17);
    assert!(thinned.windows(2).all(|w| w[1] - w[0] >= 200));

    let mut seqs = BTreeMap::new();
    seqs.insert("chr1".to_string(), seq);
    let mut win_ok = BTreeMap::new();
    win_ok.insert("chr1".to_string(), vec![1u8; l]);
    let mut events_by_c = BTreeMap::new();
    events_by_c.insert("chr1".to_string(), evs);

    let cfg = ScanConfig {
        mask_radius: 5,
        is_half: false,
        k_twins: 8,
        n_perm: 200,
        n_boot: 200,
        ..Default::default()
    };
    let out = run_mapfree_scan_core(&seqs, false, &events_by_c, &win_ok, None, None, None, &cfg);
    let r12 = out.a1.rank12.expect("rank12 present");
    assert!(r12.passes_joint_a1_gate, "expected synthetic periodic pass, got R_nb={} p={}", r12.r_nb, r12.p_fwer);
    // Placing WW (A/T) at cos(2*pi*d/10.3) > 0 peaks WW at dyad => Minor-Groove-IN (~180 deg)
    assert!(r12.phi_pred_deg.abs() > 155.0, "expected ~180 deg (WW peak at dyad = IN), got {}", r12.phi_pred_deg);
}

#[test]
fn test_ktwins_edge_boundaries_and_large_dmax() {
    let l = 2000usize;
    let seq_b = vec![0u8; l]; // all 'A'
    let win_ok = vec![1u8; l];

    for &is_half in &[false, true] {
        let idx = LocalKmerIndex::build(&seq_b, &win_ok, is_half);
        let hi_lim = if is_half { l - 80 } else { l - 76 } as i64;
        // Boundary positions: p=79 (invalid), p=80 (p < d_max), p=280 (left boundary 80), hi_lim-1 (valid), hi_lim (invalid)
        let pos = vec![79i64, 80, 120, 280, hi_lim - 1, hi_lim];
        let mt = idx.sample_k_twins(&pos, 5000, 200, 500, 13);
        assert_eq!(mt.kept_pos, vec![80, 120, 280, hi_lim - 1]);
        assert_eq!(mt.n_unmatchable, 2);

        // Check p=80 has no left twins and only [280, 580]
        let mut off = 0usize;
        for (i, &p) in mt.kept_pos.iter().enumerate() {
            let ln = mt.lens[i] as usize;
            let tws = &mt.flat_twins[off..off + ln];
            off += ln;
            for &tw in tws {
                let d = (tw - p).abs();
                assert!((200..=500).contains(&d));
                assert!((80..hi_lim).contains(&tw));
            }
            if p == 80 {
                assert!(tws.iter().all(|&tw| tw >= 280 && tw <= 580));
                assert_eq!(tws.len(), 301);
            }
            if p == 280 {
                assert!(tws.contains(&80));
            }
        }

        // Regression test: d_max > u32::MAX must NOT truncate to u32 and lose right twins
        let mt_huge = idx.sample_k_twins(&[500i64], 5000, 200, 5_000_000_000, 13);
        assert_eq!(mt_huge.kept_pos, vec![500]);
        let expected_left = 300 - 80 + 1; // [80..=300]
        let expected_right = (hi_lim - 1) - 700 + 1; // [700..=hi_lim-1]
        assert_eq!(mt_huge.lens[0] as i64, expected_left + expected_right);
    }
}

#[test]
fn test_empty_and_small_edge_inputs_no_panic() {
    let tmpl = &load_mouse_templates()[&5];
    let p_mat = build_masked_gls_matrix(t_step_146(), all_freqs(), 5.0, Taper::Dpss, 1.0);
    let empty_w = proj_gls_batch_windows(&[], 0, 147, &p_mat, &[tmpl.w_ww_conj]);
    assert_eq!(empty_w.len(), 1);
    assert!(empty_w[0].is_empty());

    let empty_f = proj_gls_batch_flat(&[0u8; 200], &[], -73, &p_mat, &[tmpl.w_ww_conj]);
    assert_eq!(empty_f.len(), 1);
    assert!(empty_f[0].is_empty());

    let no_ch = proj_gls_batch_flat(&[0u8; 200], &[100], -73, &p_mat, &[]);
    assert!(no_ch.is_empty());

    let mut seqs = BTreeMap::new();
    seqs.insert("chr1".to_string(), vec![b'A'; 500]);
    let mut win_ok = BTreeMap::new();
    win_ok.insert("chr1".to_string(), vec![1u8; 500]);
    let mut events_by_c = BTreeMap::new();
    events_by_c.insert("chr1".to_string(), Vec::<i64>::new());
    let out = run_mapfree_scan_core(&seqs, false, &events_by_c, &win_ok, None, None, None, &ScanConfig::default());
    assert_eq!(out.a1.n_a1_pairs, 0);
    assert!(out.a1.warning.is_some());
}
