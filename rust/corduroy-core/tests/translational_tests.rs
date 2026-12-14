use std::collections::BTreeMap;

use corduroy_core::{
    expand_win147_to_win501, run_translational_scan_core, TranslationalConfig,
    TranslationalTemplate,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn make_dyad_genome(l: usize, seed: u64) -> (Vec<u8>, Vec<i64>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let bases = b"ACGT";
    let mut seq: Vec<u8> = (0..l).map(|_| bases[rng.gen_range(0..4)]).collect();
    let mut evs = Vec::new();
    for c in (400..l - 400).step_by(1100) {
        evs.push(c as i64);
        // Core-wide GC richness + 10.3 bp WW-SS modulation in [-70, +70], AT-rich linker at [85, 115]
        for d in -115i64..=115 {
            if d.abs() <= 6 {
                continue;
            }
            let pos = (c as i64 + d) as usize;
            if d.abs() <= 70 {
                let ph = (2.0 * std::f64::consts::PI * (d as f64) / 10.3).cos();
                let p_gc = 0.62 + 0.25 * ph;
                if rng.gen::<f64>() < p_gc {
                    seq[pos] = if rng.gen::<bool>() { b'G' } else { b'C' };
                } else {
                    seq[pos] = if rng.gen::<bool>() { b'A' } else { b'T' };
                }
            } else if d.abs() >= 85 && d.abs() <= 115 && rng.gen::<f64>() < 0.72 {
                seq[pos] = if rng.gen::<bool>() { b'A' } else { b'T' };
            }
        }
    }
    (seq, evs)
}

#[test]
fn test_expand_win147_to_win501_exact() {
    let mut w147 = vec![1u8; 700];
    w147[400] = 0; // implies base at [327..=473] invalid => center p with [p-250..=p+250] intersecting [327..=473]? Actually w501 requires all q in [p-177..=p+177] valid
    let w501 = expand_win147_to_win501(&w147);
    assert_eq!(w501[251], 0);
    assert_eq!(w501[448], 0);
    for p in 252..=448 {
        if (400i32 - (p as i32)).abs() <= 177 {
            assert_eq!(w501[p], 0, "p={p} should be invalid");
        }
    }
    let w_all = vec![1u8; 700];
    let w501_all = expand_win147_to_win501(&w_all);
    assert_eq!(w501_all[251], 0);
    assert_eq!(w501_all[252], 1);
    assert_eq!(w501_all[447], 1);
    assert_eq!(w501_all[448], 0);
}

#[test]
fn test_translational_core_linker_shift_and_strand_flip() {
    let l = 1_200_000usize;
    let (seq, evs) = make_dyad_genome(l, 2026);
    let mut seqs = BTreeMap::new();
    seqs.insert("chr1".to_string(), seq);
    let mut win501 = BTreeMap::new();
    win501.insert("chr1".to_string(), expand_win147_to_win501(&vec![1u8; l]));

    let mut ev_map = BTreeMap::new();
    ev_map.insert("chr1".to_string(), evs.clone());
    let cfg = TranslationalConfig {
        n_perm: 150,
        n_boot: 100,
        ..Default::default()
    };

    // Build ground-truth template directly from unshifted dyads
    let dyad_res = run_translational_scan_core(&seqs, false, &ev_map, None, &win501, None, &cfg);
    assert_eq!(dyad_res.q1.call, "CORE_ENRICHED_ROTATIONAL", "q1={:?}", dyad_res.q1);
    assert!(dyad_res.q1.delta_gc_core_minus_flank.estimate > 0.05);
    assert!(dyad_res.q1.delta_incoh_core_minus_flank.estimate > 0.0);

    let tmpl = TranslationalTemplate {
        gc_401: dyad_res.delta_gc.clone(),
        poly_at_401: dyad_res.delta_poly_at.clone(),
        incoh_81: dyad_res.delta_p_incoh.clone(),
        coh_81: dyad_res.p_coh.clone(),
    };

    // Shifted dyads (+73 on '+' strand vs '-73' on '-' strand => both put dyad at +73 downstream!)
    let mut rng = ChaCha8Rng::seed_from_u64(77);
    let mut sh_pos = Vec::new();
    let mut sh_str = Vec::new();
    for &c in &evs {
        if rng.gen::<bool>() {
            sh_pos.push(c - 73);
            sh_str.push(1i8);
        } else {
            sh_pos.push(c + 73);
            sh_str.push(-1i8);
        }
    }
    let mut ev_sh = BTreeMap::new();
    ev_sh.insert("chr1".to_string(), sh_pos.clone());
    let mut st_sh = BTreeMap::new();
    st_sh.insert("chr1".to_string(), sh_str.clone());

    let sh_res = run_translational_scan_core(&seqs, false, &ev_sh, Some(&st_sh), &win501, Some(&tmpl), &cfg);
    let dg = sh_res.q2.d_hat_gc_bp.unwrap();
    let di = sh_res.q2.d_hat_incoh_bp.unwrap();
    assert!((dg - 73.0).abs() <= 5.0, "expected +73, got dg={dg}");
    assert!((di - 73.0).abs() <= 10.0, "expected +73, got di={di}");

    // Flip all strands => exact d_hat negation (-73) & exact AA-TT negation!
    let mut st_flip = BTreeMap::new();
    st_flip.insert("chr1".to_string(), sh_str.iter().map(|&s| -s).collect());
    let fl_res = run_translational_scan_core(&seqs, false, &ev_sh, Some(&st_flip), &win501, Some(&tmpl), &cfg);
    let dg_fl = fl_res.q2.d_hat_gc_bp.unwrap();
    assert!((dg_fl + 73.0).abs() <= 5.0, "expected -73 after strand flip, got {dg_fl}");
    for x in 1..=180 {
        let a = sh_res.delta_aa_minus_tt[200 + x];
        let b = fl_res.delta_aa_minus_tt[200 - x];
        assert!((a + b).abs() < 0.05, "x={x} a={a} b={b}");
    }

    // Q4 symmetric ±37 bp SHL mixture
    let mut shl_pos = Vec::new();
    for (i, &c) in evs.iter().enumerate() {
        shl_pos.push(if i % 2 == 0 { c - 37 } else { c + 37 });
    }
    let mut ev_shl = BTreeMap::new();
    ev_shl.insert("chr1".to_string(), shl_pos);
    let shl_res = run_translational_scan_core(&seqs, false, &ev_shl, None, &win501, Some(&tmpl), &cfg);
    let sg = shl_res.q4.s_hat_gc_bp.unwrap();
    assert!((sg - 37.0).abs() <= 6.0, "expected s_hat ~ 37, got {sg}");
}
