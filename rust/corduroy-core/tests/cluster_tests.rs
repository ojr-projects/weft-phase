use corduroy_core::{
    adjusted_rand_index, fit_heteroscedastic_gmm_split_halves, HeteroscedasticGmmConfig,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn box_muller(rng: &mut ChaCha8Rng) -> f64 {
    let u1: f64 = rng.gen::<f64>().clamp(1e-12, 1.0 - 1e-12);
    let u2: f64 = rng.gen::<f64>();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

fn diag_cov(vars: &[f64]) -> Vec<f64> {
    let d = vars.len();
    let mut c = vec![0.0_f64; d * d];
    for j in 0..d {
        c[j * d + j] = vars[j];
    }
    c
}

#[test]
fn test_heteroscedastic_k1_null_and_continuous_random_effects() {
    let mut rng = ChaCha8Rng::seed_from_u64(101);
    let fnames = vec!["f0".to_string(), "f1".to_string()];
    let m = 120usize;
    let uids: Vec<String> = (0..m).map(|i| format!("u{i}")).collect();

    // 1. Strict K=1 null with 100x unequal S_i (half se=0.05, half se=5.0)
    let mut y_null = Vec::with_capacity(m);
    let mut c_null = Vec::with_capacity(m);
    for i in 0..m {
        let se = if i % 2 == 0 { 0.05 } else { 5.0 };
        y_null.push(vec![0.2 + se * box_muller(&mut rng), -0.1 + se * box_muller(&mut rng)]);
        c_null.push(diag_cov(&[se * se, se * se]));
    }
    let cfg = HeteroscedasticGmmConfig {
        n_boot: 99,
        seed: 7,
        ..Default::default()
    };
    let r_null = fit_heteroscedastic_gmm_split_halves(
        "test", &fnames, &uids, &y_null, &c_null, None, m, m, m, m, &cfg,
    );
    assert_eq!(r_null.selected_k, 1, "Expected K=1 under heteroscedastic null, got {:?}", r_null.cluster_call);
    assert!(r_null.best_fit.converged, "Null K=1 fit did not converge");
    assert_eq!(r_null.cluster_call, "UNIMODAL_K1");
    assert!(r_null.p_boot_2vs1 > 0.05, "Expected non-significant boot p, got {}", r_null.p_boot_2vs1);

    // 2. Continuous K=1 random-effects (tau > 0) with 100x unequal S_i
    let mut y_cont = Vec::with_capacity(m);
    let mut c_cont = Vec::with_capacity(m);
    for i in 0..m {
        let se = if i % 2 == 0 { 0.05 } else { 2.5 };
        let z0 = 0.2 + 0.6 * box_muller(&mut rng) + se * box_muller(&mut rng);
        let z1 = -0.1 + 0.4 * box_muller(&mut rng) + se * box_muller(&mut rng);
        y_cont.push(vec![z0, z1]);
        c_cont.push(diag_cov(&[se * se, se * se]));
    }
    let r_cont = fit_heteroscedastic_gmm_split_halves(
        "test", &fnames, &uids, &y_cont, &c_cont, None, m, m, m, m, &cfg,
    );
    assert_eq!(r_cont.selected_k, 1);
    assert_ne!(r_cont.cluster_call, "REPLICATED_SUBGROUPS");

    // 3. Strongly correlated (rho = 0.90) single continuous K=1 Gaussian must NOT split into fake K=2
    let mut y_corr = Vec::with_capacity(240);
    let mut c_corr = Vec::with_capacity(240);
    let uids_corr: Vec<String> = (0..240).map(|i| format!("c{i}")).collect();
    let rho = 0.90_f64;
    let s_rho = (1.0 - rho * rho).sqrt();
    for _ in 0..240 {
        let u0 = box_muller(&mut rng);
        let u1 = box_muller(&mut rng);
        let b0 = 1.5 * u0;
        let b1 = 1.5 * (rho * u0 + s_rho * u1);
        y_corr.push(vec![b0 + 0.12 * box_muller(&mut rng), b1 + 0.12 * box_muller(&mut rng)]);
        c_corr.push(diag_cov(&[0.0144, 0.0144]));
    }
    let r_corr = fit_heteroscedastic_gmm_split_halves(
        "test_corr", &fnames, &uids_corr, &y_corr, &c_corr, None, 240, 240, 240, 240, &cfg,
    );
    assert_eq!(r_corr.selected_k, 1, "Correlated K=1 split into k={}", r_corr.selected_k);
    assert!(r_corr.best_fit.converged);
    assert_ne!(r_corr.cluster_call, "REPLICATED_SUBGROUPS");
    assert_ne!(r_corr.cluster_call, "UNREPLICATED_SUBGROUPS");
    assert!(r_corr.fits[0].components[0].tau_cov[1] > 1.5, "Expected full tau_cov off-diagonal captured");
}

#[test]
fn test_planted_two_component_heteroscedastic_gmm() {
    let mut rng = ChaCha8Rng::seed_from_u64(202);
    let fnames = vec!["rot_re".to_string(), "rot_im".to_string(), "q_adj".to_string()];
    let m = 140usize;
    let uids: Vec<String> = (0..m).map(|i| format!("u{i}")).collect();
    let (mut y_f, mut c_f, mut ya, mut ca, mut yb, mut cb) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut truth = Vec::with_capacity(m);
    for i in 0..m {
        let g = if i < 70 { 0 } else { 1 };
        truth.push(g);
        let mu = if g == 0 { [1.5, 0.2, 1.0] } else { [-1.2, 0.8, 0.3] };
        let se_f = if i % 3 == 0 { 0.35 } else { 0.15 };
        let se_h = se_f * std::f64::consts::SQRT_2;
        let mut rf = Vec::with_capacity(3);
        let mut ra = Vec::with_capacity(3);
        let mut rb = Vec::with_capacity(3);
        for j in 0..3 {
            let za = mu[j] + 0.12 * box_muller(&mut rng) + se_h * box_muller(&mut rng);
            let zb = mu[j] + 0.12 * box_muller(&mut rng) + se_h * box_muller(&mut rng);
            ra.push(za);
            rb.push(zb);
            rf.push(0.5 * (za + zb));
        }
        ya.push(ra);
        yb.push(rb);
        y_f.push(rf);
        ca.push(diag_cov(&[se_h * se_h; 3]));
        cb.push(diag_cov(&[se_h * se_h; 3]));
        c_f.push(diag_cov(&[se_f * se_f; 3]));
    }
    let cfg = HeteroscedasticGmmConfig {
        n_boot: 99,
        seed: 19,
        ..Default::default()
    };
    let r = fit_heteroscedastic_gmm_split_halves(
        "donors", &fnames, &uids, &y_f, &c_f, Some((&ya, &ca, &yb, &cb)), m, m, m, m, &cfg,
    );
    assert_eq!(r.selected_k, 2);
    assert!(r.p_boot_2vs1 <= 0.05);
    assert!(r.split_half_ari.unwrap_or(0.0) >= 0.70);
    assert!(r.cross_half_delta_ll.unwrap_or(0.0) > 0.0);
    assert_eq!(r.cluster_call, "REPLICATED_SUBGROUPS");
    let ari_truth = adjusted_rand_index(&truth, &r.unit_assignments);
    assert!(ari_truth > 0.80, "Expected truth ARI > 0.80, got {ari_truth}");
}
