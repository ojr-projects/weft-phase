use std::collections::BTreeMap;

use corduroy_core::{
    expand_win147_to_win501, run_structural_decomposition_core, DecompositionConfig,
    TranslationalCorpus,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn inject_dyad(seq: &mut [u8], center: usize, rng: &mut ChaCha8Rng, phase_shift_bp: f64) {
    for d in -80i64..=80 {
        if d.abs() <= 6 {
            continue;
        }
        let pos = (center as i64 + d) as usize;
        let ph = (2.0 * std::f64::consts::PI * ((d as f64) - phase_shift_bp) / 10.5).cos();
        let p_gc = (0.55 + 0.35 * ph).clamp(0.05, 0.95);
        if rng.gen::<f64>() < p_gc {
            seq[pos] = if rng.gen::<bool>() { b'G' } else { b'C' };
        } else {
            seq[pos] = if rng.gen::<bool>() { b'A' } else { b'T' };
        }
    }
}

#[test]
fn test_structural_decomposition_oracles() {
    let l = 4_000_000usize;
    let mut rng = ChaCha8Rng::seed_from_u64(9001);
    let bases = b"ACGT";

    // 1. Pure random null -> no block heterogeneity or spatial clustering
    let seq_null: Vec<u8> = (0..l).map(|_| bases[rng.gen_range(0..4)]).collect();
    let evs: Vec<i64> = (1000..(l - 1000)).step_by(380).map(|x| x as i64).collect();
    let w501 = expand_win147_to_win501(&vec![1u8; l]);
    let mut seqs_n = BTreeMap::new();
    seqs_n.insert("chr1".to_string(), seq_null);
    let mut win_n = BTreeMap::new();
    win_n.insert("chr1".to_string(), w501.clone());
    let mut ev_n = BTreeMap::new();
    ev_n.insert("chr1".to_string(), evs.clone());
    let cfg = DecompositionConfig {
        n_perm: 200,
        n_perm_spatial: 200,
        ..Default::default()
    };
    let corp_n = TranslationalCorpus::new(&seqs_n, false, &win_n);
    let r_null = run_structural_decomposition_core(&corp_n, &ev_n, None, None, &cfg);
    assert!(r_null.rot_a1.i2_pct < 45.0, "null I2={}", r_null.rot_a1.i2_pct);
    assert!(r_null.rot_a1.p_block_het > 0.01);
    assert!(r_null.rot_cancellation.axial_2phi_p > 0.01);

    // 2. Planted 10% spatially clustered hotspot (coords 400k..800k = 4 x 100-kb domains out of 40)
    let mut seq_hot: Vec<u8> = (0..l).map(|_| bases[rng.gen_range(0..4)]).collect();
    for &c in &evs {
        if (400_000..=800_000).contains(&c) {
            inject_dyad(&mut seq_hot, c as usize, &mut rng, 0.0);
        }
    }
    let mut seqs_h = BTreeMap::new();
    seqs_h.insert("chr1".to_string(), seq_hot);
    let corp_h = TranslationalCorpus::new(&seqs_h, false, &win_n);
    let r_hot = run_structural_decomposition_core(&corp_h, &ev_n, None, None, &cfg);
    assert!(r_hot.rot_a1.i2_pct > 50.0, "hotspot I2={}", r_hot.rot_a1.i2_pct);
    assert!(r_hot.rot_a1.p_block_het <= 0.02, "p_het={}", r_hot.rot_a1.p_block_het);
    assert!(r_hot.rot_a1.p_spatial_fwer <= 0.02, "p_sp={}", r_hot.rot_a1.p_spatial_fwer);
    assert!(r_hot.rot_a1.trimmed_10pct_retained < 0.25, "retained={}", r_hot.rot_a1.trimmed_10pct_retained);
    assert!(r_hot.rot_a1.top_hotspots[0].start_bp >= 200_000 && r_hot.rot_a1.top_hotspots[0].end_bp <= 1_100_000);

    // 3. Planted 50/50 opposite-phase (0 deg vs 180 deg) cancellation inside every block
    let mut seq_opp: Vec<u8> = (0..l).map(|_| bases[rng.gen_range(0..4)]).collect();
    for (idx, &c) in evs.iter().enumerate() {
        let shift = if idx % 2 == 0 { 0.0 } else { 5.25 };
        inject_dyad(&mut seq_opp, c as usize, &mut rng, shift);
    }
    let mut seqs_o = BTreeMap::new();
    seqs_o.insert("chr1".to_string(), seq_opp);
    let corp_o = TranslationalCorpus::new(&seqs_o, false, &win_n);
    let r_opp = run_structural_decomposition_core(&corp_o, &ev_n, None, None, &cfg);
    assert!(r_opp.rot_cancellation.coh_to_incoh_ratio < 0.25, "ratio={}", r_opp.rot_cancellation.coh_to_incoh_ratio);
    assert!(r_opp.rot_cancellation.incoh_q_p <= 0.02, "q_p={}", r_opp.rot_cancellation.incoh_q_p);
    assert!(r_opp.rot_cancellation.axial_2phi_p <= 0.02, "p_2phi={}", r_opp.rot_cancellation.axial_2phi_p);
}
