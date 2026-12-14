use std::collections::BTreeMap;

use num_complex::Complex64;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::constants::{encode_ascii, on_freqs, F0, N_ON};
use crate::matching::LocalKmerIndex;
use crate::templates::load_mouse_templates;

pub(crate) const HALF_WIN: usize = 250;
pub(crate) const WIN_LEN: usize = 501; // [-250, +250]
#[allow(dead_code)]
pub(crate) const COMP_HALF: usize = 200;
pub(crate) const COMP_LEN: usize = 401; // x in [-200, +200], step 1 bp
pub(crate) const STFT_STEP: usize = 5;
pub(crate) const STFT_LEN: usize = 81; // x in [-200, +200], step 5 bp
pub(crate) const STFT_HALF_W: f64 = 40.0; // 81-bp Hann window
pub const TWIST_ANCHORS: [i32; 7] = [-50, -35, -20, 0, 20, 35, 50];

#[derive(Debug, Clone)]
pub struct TranslationalConfig {
    pub mask_radius: i32,
    pub thin_bp: i64,
    pub max_events: Option<usize>,
    pub k_twins: usize,
    pub d_min: i64,
    pub d_max: i64,
    pub use_twins: bool,
    pub n_perm: usize,
    pub n_boot: usize,
    pub seed: u64,
}

impl Default for TranslationalConfig {
    fn default() -> Self {
        Self {
            mask_radius: 6,
            thin_bp: 200,
            max_events: None,
            k_twins: 8,
            d_min: 600,
            d_max: 2000,
            use_twins: true,
            n_perm: 1000,
            n_boot: 1000,
            seed: 42,
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct TranslationalTemplate {
    pub gc_401: Vec<f64>,
    pub poly_at_401: Vec<f64>,
    pub incoh_81: Vec<f64>,
    pub coh_81: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ScalarReadout {
    pub estimate: f64,
    pub se: f64,
    pub z_score: f64,
    pub p_two_sided: f64,
    pub ci95: [f64; 2],
}

#[derive(Debug, Clone, Serialize)]
pub struct Q1Readout {
    pub delta_gc_core_minus_flank: ScalarReadout,
    pub delta_poly_at_core_minus_flank: ScalarReadout,
    pub delta_incoh_core_minus_flank: ScalarReadout,
    pub p_coh_core_mean: f64,
    pub p_coh_flank_mean: f64,
    pub p_coh_core_minus_flank: ScalarReadout,
    pub delta_gc_core_mean: ScalarReadout,
    pub delta_incoh_core_mean: ScalarReadout,
    pub call: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct Q2Readout {
    pub asym_gc_down_minus_up: ScalarReadout,
    pub asym_poly_at_down_minus_up: ScalarReadout,
    pub asym_incoh_down_minus_up: ScalarReadout,
    pub asym_aa_minus_tt_down_minus_up: ScalarReadout,
    pub aa_minus_tt_anti_sym_corr: f64,
    pub d_hat_gc_bp: Option<f64>,
    pub d_hat_gc_r: Option<f64>,
    pub d_hat_gc_ci95_bp: Option<[f64; 2]>,
    pub d_hat_incoh_bp: Option<f64>,
    pub d_hat_incoh_r: Option<f64>,
    pub d_hat_incoh_ci95_bp: Option<[f64; 2]>,
    pub d_hat_coh_bp: Option<f64>,
    pub d_hat_coh_r: Option<f64>,
    pub d_hat_coh_ci95_bp: Option<[f64; 2]>,
    pub d_hat_composite_bp: Option<f64>,
    pub d_hat_composite_ci95_bp: Option<[f64; 2]>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Q3Readout {
    pub dome_gc_inner: f64,
    pub outer_gc_core: f64,
    pub trough_gc_linker: f64,
    pub neighbor_gc_core: f64,
    pub dome_incoh_inner: f64,
    pub outer_incoh_core: f64,
    pub trough_incoh_linker: f64,
    pub neighbor_incoh_core: f64,
    pub incoh_fwhm_bp: f64,
    pub gc_fwhm_bp: f64,
    pub morphology_call: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct Q4Readout {
    pub s_hat_gc_bp: Option<f64>,
    pub s_hat_gc_ci95_bp: Option<[f64; 2]>,
    pub r2_gc_best: Option<f64>,
    pub r2_gc_s0: Option<f64>,
    pub s_hat_incoh_bp: Option<f64>,
    pub s_hat_incoh_ci95_bp: Option<[f64; 2]>,
    pub r2_incoh_best: Option<f64>,
    pub r2_incoh_s0: Option<f64>,
    pub s_hat_coh_bp: Option<f64>,
    pub s_hat_coh_ci95_bp: Option<[f64; 2]>,
    pub r2_coh_best: Option<f64>,
    pub r2_coh_s0: Option<f64>,
    pub twist_p_star_bp: Vec<f64>,
    pub twist_center_vs_outer_bp: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct TranslationalScanResult {
    pub n_input: usize,
    pub n_valid_whole501bp: usize,
    pub n_thinned: usize,
    pub n_matched_pairs: usize,
    pub n_clusters: usize,
    pub k_eff_mean: f64,
    pub x_comp: Vec<i32>,
    pub x_stft: Vec<i32>,
    pub delta_gc: Vec<f64>,
    pub delta_gc_smooth15: Vec<f64>,
    pub delta_poly_at: Vec<f64>,
    pub delta_poly_at_smooth15: Vec<f64>,
    pub delta_aa_minus_tt: Vec<f64>,
    pub delta_aa_minus_tt_smooth15: Vec<f64>,
    pub delta_p_incoh: Vec<f64>,
    pub p_coh: Vec<f64>,
    pub coh_amp: Vec<f64>,
    pub coh_phi_deg: Vec<f64>,
    pub q1: Q1Readout,
    pub q2: Q2Readout,
    pub q3: Q3Readout,
    pub q4: Q4Readout,
    pub warning: Option<String>,
}

/// Exact O(L) conversion from whole-147-bp validity mask to whole-501-bp validity mask.
pub fn expand_win147_to_win501(win147: &[u8]) -> Vec<u8> {
    let l = win147.len();
    let mut out = vec![0u8; l];
    if l < WIN_LEN + 4 {
        return out;
    }
    let mut cs = Vec::with_capacity(l + 1);
    cs.push(0i32);
    for &b in win147 {
        cs.push(cs.last().unwrap() + i32::from(b != 0));
    }
    // Base mask covers [p-73, p+73] at q => requiring q in [p-177, p+177] valid guarantees [p-250, p+250]
    let hi = l - 252;
    for p in 252..hi {
        if cs[p + 178] - cs[p - 177] == 355 {
            out[p] = 1;
        }
    }
    out
}

#[inline]
pub(crate) fn percentile_linear(sorted: &[f64], q: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return sorted[0];
    }
    let pos = (q / 100.0) * ((n - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let frac = pos - (lo as f64);
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

pub(crate) fn boxcar_smooth(vals: &[f64], half_w: usize) -> Vec<f64> {
    let n = vals.len();
    let mut out = vec![0.0_f64; n];
    for i in 0..n {
        let lo = i.saturating_sub(half_w);
        let hi = (i + half_w + 1).min(n);
        let sum: f64 = vals[lo..hi].iter().sum();
        out[i] = sum / ((hi - lo) as f64);
    }
    out
}

/// Precomputed masked weighted-GLS Hann weights for all 81 STFT positions & 7 twist anchors.
pub(crate) struct StftProjectors {
    pub(crate) active_steps: Vec<Vec<usize>>, // step s in 0..500
    pub(crate) coh_re: Vec<Vec<f64>>,
    pub(crate) coh_im: Vec<Vec<f64>>,
    pub(crate) incoh_re: Vec<[Vec<f64>; 3]>, // F0, SB_hi(1/7.5), SB_lo(1/15.0)
    pub(crate) incoh_im: Vec<[Vec<f64>; 3]>,
    pub(crate) twist_steps: Vec<Vec<usize>>,
    pub(crate) twist_re: Vec<[Vec<f64>; N_ON]>,
    pub(crate) twist_im: Vec<[Vec<f64>; N_ON]>,
}

fn solve_gls_single_window(
    t_steps: &[f64],
    keep: &[usize],
    x_center: f64,
    half_w: f64,
    freq: f64,
) -> (Vec<f64>, Vec<f64>) {
    let m = keep.len();
    let mut w = Vec::with_capacity(m);
    for &s in keep {
        let u = (t_steps[s] - x_center) / half_w;
        w.push(0.5 * (1.0 + (std::f64::consts::PI * u).cos()));
    }
    let w_sum: f64 = w.iter().sum::<f64>().max(1e-18);
    let sqw: Vec<f64> = w.iter().map(|&v| (v / w_sum).sqrt()).collect();

    let mut q = [vec![0.0_f64; m], vec![0.0_f64; m], vec![0.0_f64; m]];
    for i in 0..m {
        let rel = (t_steps[keep[i]] - x_center) / half_w;
        q[0][i] = sqw[i];
        q[1][i] = rel * sqw[i];
        q[2][i] = rel * rel * sqw[i];
    }
    for c in 0..3 {
        for prev in 0..c {
            let d: f64 = (0..m).map(|i| q[prev][i] * q[c][i]).sum();
            for i in 0..m {
                q[c][i] -= d * q[prev][i];
            }
        }
        let nrm = q[c].iter().map(|&v| v * v).sum::<f64>().sqrt().max(1e-18);
        for i in 0..m {
            q[c][i] /= nrm;
        }
    }

    let mut ctw0 = vec![0.0_f64; m];
    let mut ctw1 = vec![0.0_f64; m];
    let w2 = 2.0 * std::f64::consts::PI * freq;
    for i in 0..m {
        let arg = w2 * t_steps[keep[i]];
        ctw0[i] = arg.cos() * sqw[i];
        ctw1[i] = arg.sin() * sqw[i];
    }
    for col in &q {
        let d0: f64 = (0..m).map(|i| col[i] * ctw0[i]).sum();
        let d1: f64 = (0..m).map(|i| col[i] * ctw1[i]).sum();
        for i in 0..m {
            ctw0[i] -= d0 * col[i];
            ctw1[i] -= d1 * col[i];
        }
    }
    let g00: f64 = ctw0.iter().map(|&x| x * x).sum();
    let g01: f64 = (0..m).map(|i| ctw0[i] * ctw1[i]).sum();
    let g11: f64 = ctw1.iter().map(|&x| x * x).sum();
    let det = (g00 * g11 - g01 * g01).max(1e-18);
    let inv00 = g11 / det;
    let inv01 = -g01 / det;
    let inv11 = g00 / det;

    let mut pr = Vec::with_capacity(m);
    let mut pi = Vec::with_capacity(m);
    for i in 0..m {
        let m0 = (inv00 * ctw0[i] + inv01 * ctw1[i]) * sqw[i];
        let m1 = (inv01 * ctw0[i] + inv11 * ctw1[i]) * sqw[i];
        pr.push(m0);
        pi.push(-m1);
    }
    (pr, pi)
}

impl StftProjectors {
    fn normalize_proj(pr: &[f64], pi: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let l2 = pr
            .iter()
            .zip(pi.iter())
            .map(|(&r, &i)| r * r + i * i)
            .sum::<f64>()
            .sqrt()
            .max(1e-18);
        let inv = 1.0 / l2;
        (
            pr.iter().map(|&r| r * inv).collect(),
            pi.iter().map(|&i| i * inv).collect(),
        )
    }

    pub(crate) fn build(mask_radius: i32) -> Self {
        let t_steps: Vec<f64> = (0..(WIN_LEN - 1)).map(|s| -249.5 + (s as f64)).collect();
        let m_rad = mask_radius as f64;
        let incoh_freqs = [F0, 1.0 / 7.5, 1.0 / 15.0];

        let mut active_steps = Vec::with_capacity(STFT_LEN);
        let mut coh_re = Vec::with_capacity(STFT_LEN);
        let mut coh_im = Vec::with_capacity(STFT_LEN);
        let mut incoh_re = Vec::with_capacity(STFT_LEN);
        let mut incoh_im = Vec::with_capacity(STFT_LEN);

        for g in 0..STFT_LEN {
            let xg = (-200 + (g as i32) * (STFT_STEP as i32)) as f64;
            let keep: Vec<usize> = (0..(WIN_LEN - 1))
                .filter(|&s| {
                    let ts = t_steps[s];
                    (ts - xg).abs() < STFT_HALF_W && ts.abs() > m_rad
                })
                .collect();
            let (pr0, pi0) = solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, F0);
            let (pr1, pi1) =
                solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, incoh_freqs[1]);
            let (pr2, pi2) =
                solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, incoh_freqs[2]);
            let (npr0, npi0) = Self::normalize_proj(&pr0, &pi0);
            let (npr1, npi1) = Self::normalize_proj(&pr1, &pi1);
            let (npr2, npi2) = Self::normalize_proj(&pr2, &pi2);
            active_steps.push(keep);
            coh_re.push(pr0);
            coh_im.push(pi0);
            incoh_re.push([npr0, npr1, npr2]);
            incoh_im.push([npi0, npi1, npi2]);
        }

        let ons = on_freqs();
        let twist_half = 21.0;
        let mut twist_steps = Vec::with_capacity(TWIST_ANCHORS.len());
        let mut twist_re = Vec::with_capacity(TWIST_ANCHORS.len());
        let mut twist_im = Vec::with_capacity(TWIST_ANCHORS.len());
        for &xa in &TWIST_ANCHORS {
            let xf = xa as f64;
            let keep: Vec<usize> = (0..(WIN_LEN - 1))
                .filter(|&s| {
                    let ts = t_steps[s];
                    (ts - xf).abs() < twist_half && ts.abs() > m_rad
                })
                .collect();
            let mut tr_arr: [Vec<f64>; N_ON] = std::array::from_fn(|_| Vec::new());
            let mut ti_arr: [Vec<f64>; N_ON] = std::array::from_fn(|_| Vec::new());
            for fi in 0..N_ON {
                let (pr, pi) = solve_gls_single_window(&t_steps, &keep, xf, twist_half, ons[fi]);
                tr_arr[fi] = pr;
                ti_arr[fi] = pi;
            }
            twist_steps.push(keep);
            twist_re.push(tr_arr);
            twist_im.push(ti_arr);
        }

        Self {
            active_steps,
            coh_re,
            coh_im,
            incoh_re,
            incoh_im,
            twist_steps,
            twist_re,
            twist_im,
        }
    }
}

pub(crate) struct WindowFeatures {
    pub(crate) z_coh: [Complex64; STFT_LEN],
    pub(crate) p_incoh: [f64; STFT_LEN],
    pub(crate) gc: [f64; COMP_LEN],
    pub(crate) poly_at: [f64; COMP_LEN],
    pub(crate) aa_tt: [f64; COMP_LEN],
    pub(crate) z_twist: [[Complex64; N_ON]; 7],
}

pub(crate) fn compute_window_features(
    seq_b: &[u8],
    pos: i64,
    strand: i8,
    proj: &StftProjectors,
    w12_lut_re: &[f64; 17],
    w12_lut_im: &[f64; 17],
) -> WindowFeatures {
    let mut win = [4u8; WIN_LEN];
    if strand >= 0 {
        let st = (pos - (HALF_WIN as i64)) as usize;
        win.copy_from_slice(&seq_b[st..st + WIN_LEN]);
    } else {
        let en = (pos + (HALF_WIN as i64)) as usize;
        for k in 0..WIN_LEN {
            let b = seq_b[en - k];
            win[k] = if b < 4 { 3 - b } else { 4 };
        }
    }

    // Dinuc codes 0..500 + complex template weights
    let mut d_re = [0.0_f64; WIN_LEN - 1];
    let mut d_im = [0.0_f64; WIN_LEN - 1];
    let mut aa_tt_step = [0.0_f64; WIN_LEN - 1];
    for s in 0..(WIN_LEN - 1) {
        let b0 = win[s];
        let b1 = win[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            d_re[s] = w12_lut_re[d];
            d_im[s] = w12_lut_im[d];
            if b0 == 0 && b1 == 0 {
                aa_tt_step[s] = 1.0;
            } else if b0 == 3 && b1 == 3 {
                aa_tt_step[s] = -1.0;
            }
        }
    }

    // Composition + >=4bp AAAA/TTTT poly(dA:dT) runs on win[0..501]
    let mut poly_full = [0.0_f64; WIN_LEN];
    let mut i = 0usize;
    while i < WIN_LEN {
        let b = win[i];
        if b == 0 || b == 3 {
            let mut j = i + 1;
            while j < WIN_LEN && win[j] == b {
                j += 1;
            }
            if j - i >= 4 {
                for v in &mut poly_full[i..j] {
                    *v = 1.0;
                }
            }
            i = j;
        } else {
            i += 1;
        }
    }

    let mut gc = [0.0_f64; COMP_LEN];
    let mut poly_at = [0.0_f64; COMP_LEN];
    let mut aa_tt = [0.0_f64; COMP_LEN];
    for x_i in 0..COMP_LEN {
        let k = 50 + x_i; // offset x = -200..=+200
        let b = win[k];
        gc[x_i] = if b == 1 || b == 2 { 1.0 } else { 0.0 };
        poly_at[x_i] = poly_full[k];
        aa_tt[x_i] = 0.5 * (aa_tt_step[k - 1] + aa_tt_step[k]);
    }

    let mut z_coh = [Complex64::new(0.0, 0.0); STFT_LEN];
    let mut p_incoh = [0.0_f64; STFT_LEN];
    for g in 0..STFT_LEN {
        let steps = &proj.active_steps[g];
        let mut z0 = Complex64::new(0.0, 0.0);
        let mut z1 = Complex64::new(0.0, 0.0);
        let mut z2 = Complex64::new(0.0, 0.0);
        let cr = &proj.coh_re[g];
        let ci = &proj.coh_im[g];
        let ir0 = &proj.incoh_re[g][0];
        let ii0 = &proj.incoh_im[g][0];
        let ir1 = &proj.incoh_re[g][1];
        let ii1 = &proj.incoh_im[g][1];
        let ir2 = &proj.incoh_re[g][2];
        let ii2 = &proj.incoh_im[g][2];
        let mut z0_norm = Complex64::new(0.0, 0.0);
        for (idx, &s) in steps.iter().enumerate() {
            let wr = d_re[s];
            let wi = d_im[s];
            z0.re += wr * cr[idx] - wi * ci[idx];
            z0.im += wr * ci[idx] + wi * cr[idx];
            z0_norm.re += wr * ir0[idx] - wi * ii0[idx];
            z0_norm.im += wr * ii0[idx] + wi * ir0[idx];
            z1.re += wr * ir1[idx] - wi * ii1[idx];
            z1.im += wr * ii1[idx] + wi * ir1[idx];
            z2.re += wr * ir2[idx] - wi * ii2[idx];
            z2.im += wr * ii2[idx] + wi * ir2[idx];
        }
        z_coh[g] = z0;
        p_incoh[g] = z0_norm.norm_sqr() - 0.5 * (z1.norm_sqr() + z2.norm_sqr());
    }

    let mut z_twist = [[Complex64::new(0.0, 0.0); N_ON]; 7];
    for ai in 0..7 {
        let steps = &proj.twist_steps[ai];
        for fi in 0..N_ON {
            let tr = &proj.twist_re[ai][fi];
            let ti = &proj.twist_im[ai][fi];
            let mut z = Complex64::new(0.0, 0.0);
            for (idx, &s) in steps.iter().enumerate() {
                let wr = d_re[s];
                let wi = d_im[s];
                z.re += wr * tr[idx] - wi * ti[idx];
                z.im += wr * ti[idx] + wi * tr[idx];
            }
            z_twist[ai][fi] = z;
        }
    }

    WindowFeatures {
        z_coh,
        p_incoh,
        gc,
        poly_at,
        aa_tt,
        z_twist,
    }
}

struct MacroBlockAcc {
    n: f64,
    z_coh: Vec<Complex64>,
    incoh: Vec<f64>,
    gc: Vec<f64>,
    poly_at: Vec<f64>,
    aa_tt: Vec<f64>,
    z_twist: Vec<Complex64>, // 7 * N_ON
}

impl MacroBlockAcc {
    fn new() -> Self {
        Self {
            n: 0.0,
            z_coh: vec![Complex64::new(0.0, 0.0); STFT_LEN],
            incoh: vec![0.0_f64; STFT_LEN],
            gc: vec![0.0_f64; COMP_LEN],
            poly_at: vec![0.0_f64; COMP_LEN],
            aa_tt: vec![0.0_f64; COMP_LEN],
            z_twist: vec![Complex64::new(0.0, 0.0); 7 * N_ON],
        }
    }
}

fn scalar_rademacher_test(vals: &[f64], n_tot: f64, n_perm: usize, n_boot: usize, seed: u64) -> ScalarReadout {
    let b = vals.len();
    let sum_obs: f64 = vals.iter().sum();
    let est = sum_obs / n_tot;
    let var_mb: f64 = vals.iter().map(|&v| v * v).sum::<f64>() / (n_tot * n_tot);
    let se = var_mb.max(1e-24).sqrt();
    let z_score = est / se;

    let abs_obs = est.abs();
    let ge: usize = (0..n_perm)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut s_sum = 0.0_f64;
            for &v in vals {
                if rng.gen::<bool>() {
                    s_sum += v;
                } else {
                    s_sum -= v;
                }
            }
            usize::from((s_sum / n_tot).abs() >= abs_obs - 1e-18)
        })
        .sum();
    let p_two_sided = ((1 + ge) as f64) / ((n_perm + 1) as f64);

    let mut boots: Vec<f64> = (0..n_boot)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed.wrapping_add(1_000_003) ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
            );
            let mut s_sum = 0.0_f64;
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                s_sum += vals[ix];
            }
            s_sum / n_tot
        })
        .collect();
    boots.sort_by(|a, b| a.total_cmp(b));
    let ci95 = [percentile_linear(&boots, 2.5), percentile_linear(&boots, 97.5)];
    ScalarReadout {
        estimate: est,
        se,
        z_score,
        p_two_sided,
        ci95,
    }
}

fn eval_linear_contrasts(mbs: &[MacroBlockAcc], n_tot: f64, weights_stft: Option<&[f64]>, weights_comp: Option<&[f64]>, field: u8, n_perm: usize, n_boot: usize, seed: u64) -> ScalarReadout {
    let vals: Vec<f64> = mbs
        .iter()
        .map(|mb| match field {
            0 => {
                let w = weights_comp.unwrap();
                mb.gc.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            1 => {
                let w = weights_comp.unwrap();
                mb.poly_at.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            2 => {
                let w = weights_stft.unwrap();
                mb.incoh.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            3 => {
                let w = weights_comp.unwrap();
                mb.aa_tt.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            _ => 0.0,
        })
        .collect();
    scalar_rademacher_test(&vals, n_tot, n_perm, n_boot, seed)
}

fn leave_one_out_pcoh(z_cols: &[Complex64], n_col: &[f64]) -> f64 {
    let n_sum: f64 = n_col.iter().sum();
    let n_sq: f64 = n_col.iter().map(|&n| n * n).sum();
    let denom = (n_sum * n_sum - n_sq).max(1.0);
    let mut sum_z = Complex64::new(0.0, 0.0);
    let mut sum_norm = 0.0_f64;
    for &z in z_cols {
        sum_z += z;
        sum_norm += z.norm_sqr();
    }
    (sum_z.norm_sqr() - sum_norm) / denom
}

fn eval_pcoh_contrast(mbs: &[MacroBlockAcc], n_col: &[f64], core_mask: &[bool], flank_mask: &[bool], n_perm: usize, n_boot: usize, seed: u64) -> (f64, f64, ScalarReadout) {
    let b = mbs.len();
    let n_sum: f64 = n_col.iter().sum();
    let n_sq: f64 = n_col.iter().map(|&n| n * n).sum();
    let denom = (n_sum * n_sum - n_sq).max(1.0);

    let mut per_mb_core = vec![0.0_f64; b];
    let mut per_mb_flank = vec![0.0_f64; b];
    let n_c = core_mask.iter().filter(|&&x| x).count().max(1) as f64;
    let n_f = flank_mask.iter().filter(|&&x| x).count().max(1) as f64;

    let mut obs_c_curve = vec![0.0_f64; STFT_LEN];
    for g in 0..STFT_LEN {
        let mut sz = Complex64::new(0.0, 0.0);
        let mut sn = 0.0_f64;
        for mb in mbs {
            sz += mb.z_coh[g];
            sn += mb.z_coh[g].norm_sqr();
        }
        obs_c_curve[g] = (sz.norm_sqr() - sn) / denom;
    }
    let p_core_mean = obs_c_curve.iter().zip(core_mask).filter(|(_, &m)| m).map(|(&v, _)| v).sum::<f64>() / n_c;
    let p_flank_mean = obs_c_curve.iter().zip(flank_mask).filter(|(_, &m)| m).map(|(&v, _)| v).sum::<f64>() / n_f;
    let obs_diff = p_core_mean - p_flank_mean;

    // Permutation null under Rademacher sign flips of macro-blocks
    let core_idx: Vec<usize> = core_mask.iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect();
    let flank_idx: Vec<usize> = flank_mask.iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect();

    let perm_diffs: Vec<f64> = (0..n_perm)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let signs: Vec<f64> = (0..b).map(|_| if rng.gen::<bool>() { 1.0 } else { -1.0 }).collect();
            let mut c_sum = 0.0_f64;
            for &g in &core_idx {
                let mut sz = Complex64::new(0.0, 0.0);
                let mut sn = 0.0_f64;
                for (bi, mb) in mbs.iter().enumerate() {
                    let zg = mb.z_coh[g];
                    sz += zg * signs[bi];
                    sn += zg.norm_sqr();
                }
                c_sum += (sz.norm_sqr() - sn) / denom;
            }
            let mut f_sum = 0.0_f64;
            for &g in &flank_idx {
                let mut sz = Complex64::new(0.0, 0.0);
                let mut sn = 0.0_f64;
                for (bi, mb) in mbs.iter().enumerate() {
                    let zg = mb.z_coh[g];
                    sz += zg * signs[bi];
                    sn += zg.norm_sqr();
                }
                f_sum += (sz.norm_sqr() - sn) / denom;
            }
            (c_sum / n_c) - (f_sum / n_f)
        })
        .collect();

    let ge = perm_diffs.iter().filter(|&&d| d.abs() >= obs_diff.abs() - 1e-18).count();
    let p_two_sided = ((1 + ge) as f64) / ((n_perm + 1) as f64);

    let mut boots: Vec<f64> = (0..n_boot)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed.wrapping_add(2_000_003) ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
            );
            let mut idxs = Vec::with_capacity(b);
            let mut bn_sum = 0.0_f64;
            let mut bn_sq = 0.0_f64;
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                idxs.push(ix);
                bn_sum += n_col[ix];
                bn_sq += n_col[ix] * n_col[ix];
            }
            let bdenom = (bn_sum * bn_sum - bn_sq).max(1.0);
            let mut c_sum = 0.0_f64;
            for &g in &core_idx {
                let mut sz = Complex64::new(0.0, 0.0);
                let mut sn = 0.0_f64;
                for &ix in &idxs {
                    let zg = mbs[ix].z_coh[g];
                    sz += zg;
                    sn += zg.norm_sqr();
                }
                c_sum += (sz.norm_sqr() - sn) / bdenom;
            }
            let mut f_sum = 0.0_f64;
            for &g in &flank_idx {
                let mut sz = Complex64::new(0.0, 0.0);
                let mut sn = 0.0_f64;
                for &ix in &idxs {
                    let zg = mbs[ix].z_coh[g];
                    sz += zg;
                    sn += zg.norm_sqr();
                }
                f_sum += (sz.norm_sqr() - sn) / bdenom;
            }
            (c_sum / n_c) - (f_sum / n_f)
        })
        .collect();
    let mean_b = boots.iter().sum::<f64>() / (boots.len().max(1) as f64);
    let sd_b = (boots.iter().map(|&v| (v - mean_b) * (v - mean_b)).sum::<f64>() / ((boots.len().saturating_sub(1)).max(1) as f64)).sqrt();
    let _ = (&mut per_mb_core, &mut per_mb_flank);
    boots.sort_by(|a, b| a.total_cmp(b));
    let ci95 = [percentile_linear(&boots, 2.5), percentile_linear(&boots, 97.5)];
    let ro = ScalarReadout {
        estimate: obs_diff,
        se: sd_b,
        z_score: obs_diff / sd_b.max(1e-24),
        p_two_sided,
        ci95,
    };
    (p_core_mean, p_flank_mean, ro)
}

fn pearson_corr(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    if n < 3.0 {
        return 0.0;
    }
    let ma = a.iter().sum::<f64>() / n;
    let mb = b.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut da = 0.0;
    let mut db = 0.0;
    for (&va, &vb) in a.iter().zip(b.iter()) {
        let xa = va - ma;
        let xb = vb - mb;
        num += xa * xb;
        da += xa * xa;
        db += xb * xb;
    }
    if da <= 1e-24 || db <= 1e-24 {
        0.0
    } else {
        num / (da * db).sqrt()
    }
}

fn best_shift_comp(obs: &[f64], tmpl: &[f64], mask_r: i32) -> (f64, f64) {
    // x_i = -200 + i for i in 0..401. Shift d in -175..=175: obs(x) matches tmpl(x - d).
    let mut best_d = 0.0_f64;
    let mut best_r = f64::NEG_INFINITY;
    for d in -175i32..=175i32 {
        let mut ov_o = Vec::new();
        let mut ov_t = Vec::new();
        for x in -180i32..=180i32 {
            if x.abs() <= mask_r {
                continue;
            }
            let tx = x - d;
            if (-200..=200).contains(&tx) {
                ov_o.push(obs[(x + 200) as usize]);
                ov_t.push(tmpl[(tx + 200) as usize]);
            }
        }
        let r = pearson_corr(&ov_o, &ov_t);
        if r > best_r {
            best_r = r;
            best_d = d as f64;
        }
    }
    (best_d, best_r)
}

fn best_shift_stft(obs: &[f64], tmpl: &[f64], mask_r: i32) -> (f64, f64) {
    let mut best_d = 0.0_f64;
    let mut best_r = f64::NEG_INFINITY;
    for d in (-175i32..=175i32).step_by(STFT_STEP) {
        let mut ov_o = Vec::new();
        let mut ov_t = Vec::new();
        for x in (-180i32..=180i32).step_by(STFT_STEP) {
            if x.abs() <= mask_r {
                continue;
            }
            let tx = x - d;
            if (-200..=200).contains(&tx) {
                ov_o.push(obs[((x + 200) / 5) as usize]);
                ov_t.push(tmpl[((tx + 200) / 5) as usize]);
            }
        }
        let r = pearson_corr(&ov_o, &ov_t);
        if r > best_r {
            best_r = r;
            best_d = d as f64;
        }
    }
    (best_d, best_r)
}

fn fit_symmetric_shl_comp(obs: &[f64], tmpl: &[f64], mask_r: i32) -> (f64, f64, f64) {
    let mut best_s = 0.0_f64;
    let mut best_r2 = f64::NEG_INFINITY;
    let mut r2_s0 = 0.0_f64;
    for s in 0i32..=80i32 {
        let mut y = Vec::new();
        let mut m = Vec::new();
        for x in -170i32..=170i32 {
            if x.abs() <= mask_r {
                continue;
            }
            let x_l = x + s;
            let x_r = x - s;
            if (-200..=200).contains(&x_l) && (-200..=200).contains(&x_r) {
                y.push(obs[(x + 200) as usize]);
                m.push(0.5 * (tmpl[(x_l + 200) as usize] + tmpl[(x_r + 200) as usize]));
            }
        }
        let r = pearson_corr(&y, &m);
        let r2 = if r > 0.0 { r * r } else { -(r * r) };
        if s == 0 {
            r2_s0 = r2;
        }
        if r2 > best_r2 {
            best_r2 = r2;
            best_s = s as f64;
        }
    }
    (best_s, best_r2, r2_s0)
}

fn fit_symmetric_shl_stft(obs: &[f64], tmpl: &[f64], mask_r: i32) -> (f64, f64, f64) {
    let mut best_s = 0.0_f64;
    let mut best_r2 = f64::NEG_INFINITY;
    let mut r2_s0 = 0.0_f64;
    for s in (0i32..=80i32).step_by(STFT_STEP) {
        let mut y = Vec::new();
        let mut m = Vec::new();
        for x in (-170i32..=170i32).step_by(STFT_STEP) {
            if x.abs() <= mask_r {
                continue;
            }
            let x_l = x + s;
            let x_r = x - s;
            if (-200..=200).contains(&x_l) && (-200..=200).contains(&x_r) {
                y.push(obs[((x + 200) / 5) as usize]);
                m.push(0.5 * (tmpl[((x_l + 200) / 5) as usize] + tmpl[((x_r + 200) / 5) as usize]));
            }
        }
        let r = pearson_corr(&y, &m);
        let r2 = if r > 0.0 { r * r } else { -(r * r) };
        if s == 0 {
            r2_s0 = r2;
        }
        if r2 > best_r2 {
            best_r2 = r2;
            best_s = s as f64;
        }
    }
    (best_s, best_r2, r2_s0)
}

fn fwhm_center(vals: &[f64], xs: &[i32], mask_r: i32) -> f64 {
    let mut peak = 0.0_f64;
    for (&v, &x) in vals.iter().zip(xs.iter()) {
        if x.abs() <= 60 && x.abs() > mask_r && v > peak {
            peak = v;
        }
    }
    if peak <= 0.0 {
        return 0.0;
    }
    let half = 0.5 * peak;
    let c_idx = xs.iter().position(|&x| x == 0).unwrap_or(xs.len() / 2);
    let mut l_x = 0i32;
    for i in (0..=c_idx).rev() {
        if xs[i].abs() <= mask_r {
            continue;
        }
        if vals[i] < half {
            break;
        }
        l_x = xs[i];
    }
    let mut r_x = 0i32;
    for i in c_idx..xs.len() {
        if xs[i].abs() <= mask_r {
            continue;
        }
        if vals[i] < half {
            break;
        }
        r_x = xs[i];
    }
    (r_x - l_x) as f64
}

pub struct TranslationalCorpus {
    pub chroms: Vec<String>,
    pub chrom_to_idx: BTreeMap<String, usize>,
    pub seqb_by_c: Vec<Vec<u8>>,
    pub win501_by_c: Vec<Vec<u8>>,
    pub kmer_idx_by_c: Vec<LocalKmerIndex>,
}

impl TranslationalCorpus {
    pub fn new(
        seqs: &BTreeMap<String, Vec<u8>>,
        seqs_are_encoded: bool,
        win501_ok: &BTreeMap<String, Vec<u8>>,
    ) -> Self {
        let chroms: Vec<String> = seqs.keys().cloned().collect();
        let mut chrom_to_idx = BTreeMap::new();
        for (i, c) in chroms.iter().enumerate() {
            chrom_to_idx.insert(c.clone(), i);
        }
        let built: Vec<(Vec<u8>, Vec<u8>, LocalKmerIndex)> = chroms
            .par_iter()
            .map(|c| {
                let raw_s = &seqs[c];
                let seq_b = if seqs_are_encoded {
                    raw_s.clone()
                } else {
                    encode_ascii(raw_s)
                };
                let w_ok = win501_ok[c].clone();
                let k_idx = LocalKmerIndex::build(&seq_b, &w_ok, false);
                (seq_b, w_ok, k_idx)
            })
            .collect();
        let mut seqb_by_c = Vec::with_capacity(built.len());
        let mut win501_by_c = Vec::with_capacity(built.len());
        let mut kmer_idx_by_c = Vec::with_capacity(built.len());
        for (sb, wo, ki) in built {
            seqb_by_c.push(sb);
            win501_by_c.push(wo);
            kmer_idx_by_c.push(ki);
        }
        Self {
            chroms,
            chrom_to_idx,
            seqb_by_c,
            win501_by_c,
            kmer_idx_by_c,
        }
    }

    pub fn scan(
        &self,
        events_by_c: &BTreeMap<String, Vec<i64>>,
        strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
        template: Option<&TranslationalTemplate>,
        cfg: &TranslationalConfig,
    ) -> TranslationalScanResult {
        assert!(cfg.k_twins >= 1, "k_twins must be >= 1");
        assert!(cfg.d_min >= 1 && cfg.d_max >= cfg.d_min, "invalid band");

        // 1. Filter to win501_ok and thin within chrom while preserving exact event strand
        let mut n_in = 0usize;
        let mut n_valid = 0usize;
        let mut thinned_ev: Vec<(usize, i64, i8)> = Vec::new();
        for (ci, c) in self.chroms.iter().enumerate() {
            let raw = match events_by_c.get(c) {
                Some(v) if !v.is_empty() => v.as_slice(),
                _ => continue,
            };
            n_in += raw.len();
            let w = &self.win501_by_c[ci];
            let l = w.len() as i64;
            let str_arr = strands_by_c.and_then(|m| m.get(c)).map(|v| v.as_slice());

            // Map unique sorted valid positions (preserving first strand if exact duplicate exists)
            let mut valid_pairs: Vec<(i64, i8)> = Vec::new();
            for (i, &p) in raw.iter().enumerate() {
                if p >= 252 && p + 252 < l && w[p as usize] != 0 {
                    let s = str_arr.map(|sa| if sa[i] < 0 { -1 } else { 1 }).unwrap_or(1);
                    valid_pairs.push((p, s));
                }
            }
            n_valid += valid_pairs.len();
            if valid_pairs.is_empty() {
                continue;
            }
            valid_pairs.sort_by_key(|&(p, _)| p);
            valid_pairs.dedup_by_key(|x| x.0);

            let n_u = valid_pairs.len();
            if cfg.thin_bp <= 0 || n_u <= 1 {
                for (p, s) in valid_pairs {
                    thinned_ev.push((ci, p, s));
                }
                continue;
            }
            let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add((ci as u64) * 131 + 17));
            let mut order: Vec<usize> = (0..n_u).collect();
            for i in (1..n_u).rev() {
                let j = rng.gen_range(0..=i);
                order.swap(i, j);
            }
            let pos_only: Vec<i64> = valid_pairs.iter().map(|&(p, _)| p).collect();
            let mut used = vec![false; n_u];
            let mut kept_local = Vec::new();
            for idx in order {
                if used[idx] {
                    continue;
                }
                let p = pos_only[idx];
                kept_local.push(valid_pairs[idx]);
                let lo = pos_only.partition_point(|&v| v < p - cfg.thin_bp + 1);
                let hi = pos_only.partition_point(|&v| v < p + cfg.thin_bp);
                for u in &mut used[lo..hi] {
                    *u = true;
                }
            }
            kept_local.sort_by_key(|&(p, _)| p);
            for (p, s) in kept_local {
                thinned_ev.push((ci, p, s));
            }
        }

        let n_thinned = thinned_ev.len();
        if let Some(cap) = cfg.max_events {
            if cap > 0 && thinned_ev.len() > cap {
                let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(99991));
                let n = thinned_ev.len();
                let mut pool: Vec<usize> = (0..n).collect();
                let mut ch = Vec::with_capacity(cap);
                for i in 0..cap {
                    let j = rng.gen_range(i..n);
                    pool.swap(i, j);
                    ch.push(pool[i]);
                }
                ch.sort_unstable();
                thinned_ev = ch.into_iter().map(|i| thinned_ev[i]).collect();
            }
        }

        let x_comp: Vec<i32> = (-200..=200).collect();
        let x_stft: Vec<i32> = (-200..=200).step_by(STFT_STEP).collect();

        if thinned_ev.is_empty() {
            return empty_result(n_in, n_valid, n_thinned, x_comp, x_stft, "No valid events in win501 mask.");
        }

        let proj = StftProjectors::build(cfg.mask_radius);
        let tmpls = load_mouse_templates();
        let best_m = *tmpls
            .keys()
            .min_by_key(|&&k| (k - cfg.mask_radius).abs())
            .expect("templates loaded");
        let tmpl = &tmpls[&best_m];
        let mut w12_lr = [0.0_f64; 17];
        let mut w12_li = [0.0_f64; 17];
        for d in 0..16 {
            w12_lr[d] = tmpl.w12_conj[d].re;
            w12_li[d] = tmpl.w12_conj[d].im;
        }

        let mut by_c: Vec<Vec<(i64, i8)>> = vec![Vec::new(); self.chroms.len()];
        for (ci, p, s) in thinned_ev {
            by_c[ci].push((p, s));
        }

        let mut mb_map: BTreeMap<i64, MacroBlockAcc> = BTreeMap::new();
        let mut n_matched_pairs = 0usize;
        let mut ke_sum = 0usize;

        for (ci, evs) in by_c.iter().enumerate() {
            if evs.is_empty() {
                continue;
            }
            let seq_b = &self.seqb_by_c[ci];
            let k_idx = &self.kmer_idx_by_c[ci];
            let pos_vec: Vec<i64> = evs.iter().map(|&(p, _)| p).collect();
            let mt = k_idx.sample_k_twins(
                &pos_vec,
                cfg.k_twins,
                cfg.d_min,
                cfg.d_max,
                cfg.seed ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)),
            );
        if mt.kept_pos.is_empty() {
            continue;
        }
        let strands_kept: Vec<i8> = mt.kept_indices.iter().map(|&ix| evs[ix].1).collect();

        // Process in chunks of 8,000 events
        let mut tw_starts = Vec::with_capacity(mt.kept_pos.len());
        let mut tw_ends = Vec::with_capacity(mt.kept_pos.len());
        let mut cur = 0usize;
        for &ln in &mt.lens {
            tw_starts.push(cur);
            cur += ln as usize;
            tw_ends.push(cur);
        }

        for st in (0..mt.kept_pos.len()).step_by(8000) {
            let en = (st + 8000).min(mt.kept_pos.len());
            let mut u_tw_keys: Vec<(i64, i8)> = Vec::with_capacity((en - st) * cfg.k_twins);
            for ei in st..en {
                let s_ev = strands_kept[ei];
                for &tw in &mt.flat_twins[tw_starts[ei]..tw_ends[ei]] {
                    u_tw_keys.push((tw, s_ev));
                }
            }
            u_tw_keys.sort_unstable();
            u_tw_keys.dedup();

            let ev_feats: Vec<WindowFeatures> = (st..en)
                .into_par_iter()
                .map(|ei| {
                    compute_window_features(seq_b, mt.kept_pos[ei], strands_kept[ei], &proj, &w12_lr, &w12_li)
                })
                .collect();

            let tw_feats: Vec<WindowFeatures> = if cfg.use_twins {
                u_tw_keys
                    .par_iter()
                    .map(|&(tw, s_ev)| {
                        compute_window_features(seq_b, tw, s_ev, &proj, &w12_lr, &w12_li)
                    })
                    .collect()
            } else {
                Vec::new()
            };

            for (local_i, ei) in (st..en).enumerate() {
                let p = mt.kept_pos[ei];
                let s_ev = strands_kept[ei];
                let mb_id = (ci as i64) * 1_000_000 + (p / 10_000);
                let tws = &mt.flat_twins[tw_starts[ei]..tw_ends[ei]];
                let inv_k = 1.0 / (tws.len() as f64);
                n_matched_pairs += 1;
                ke_sum += tws.len();

                let ef = &ev_feats[local_i];
                let mb = mb_map.entry(mb_id).or_insert_with(MacroBlockAcc::new);
                mb.n += 1.0;

                if cfg.use_twins {
                    for &tw in tws {
                        let ti = u_tw_keys.binary_search(&(tw, s_ev)).unwrap();
                        let tf = &tw_feats[ti];
                        for g in 0..STFT_LEN {
                            mb.z_coh[g] -= tf.z_coh[g] * inv_k;
                            mb.incoh[g] -= tf.p_incoh[g] * inv_k;
                        }
                        for x in 0..COMP_LEN {
                            mb.gc[x] -= tf.gc[x] * inv_k;
                            mb.poly_at[x] -= tf.poly_at[x] * inv_k;
                            mb.aa_tt[x] -= tf.aa_tt[x] * inv_k;
                        }
                        for ai in 0..7 {
                            for fi in 0..N_ON {
                                mb.z_twist[ai * N_ON + fi] -= tf.z_twist[ai][fi] * inv_k;
                            }
                        }
                    }
                }
                for g in 0..STFT_LEN {
                    mb.z_coh[g] += ef.z_coh[g];
                    mb.incoh[g] += ef.p_incoh[g];
                }
                for x in 0..COMP_LEN {
                    mb.gc[x] += ef.gc[x];
                    mb.poly_at[x] += ef.poly_at[x];
                    mb.aa_tt[x] += ef.aa_tt[x];
                }
                for ai in 0..7 {
                    for fi in 0..N_ON {
                        mb.z_twist[ai * N_ON + fi] += ef.z_twist[ai][fi];
                    }
                }
            }
        }
    }

    let b = mb_map.len();
    if b < 10 || n_matched_pairs < 50 {
        return empty_result(n_in, n_valid, n_thinned, x_comp, x_stft, &format!("Too few matched pairs/clusters (n={n_matched_pairs}, B={b})."));
    }

    let mbs: Vec<MacroBlockAcc> = mb_map.into_values().collect();
    let n_col: Vec<f64> = mbs.iter().map(|m| m.n).collect();
    let n_tot = n_matched_pairs as f64;
    let k_eff_mean = (ke_sum as f64) / n_tot;

    // Mean profiles
    let mut delta_gc = vec![0.0_f64; COMP_LEN];
    let mut delta_poly_at = vec![0.0_f64; COMP_LEN];
    let mut delta_aa_minus_tt = vec![0.0_f64; COMP_LEN];
    let mut delta_p_incoh = vec![0.0_f64; STFT_LEN];
    for mb in &mbs {
        for x in 0..COMP_LEN {
            delta_gc[x] += mb.gc[x] / n_tot;
            delta_poly_at[x] += mb.poly_at[x] / n_tot;
            delta_aa_minus_tt[x] += mb.aa_tt[x] / n_tot;
        }
        for g in 0..STFT_LEN {
            delta_p_incoh[g] += mb.incoh[g] / n_tot;
        }
    }
    let delta_gc_smooth15 = boxcar_smooth(&delta_gc, 7);
    let delta_poly_at_smooth15 = boxcar_smooth(&delta_poly_at, 7);
    let delta_aa_minus_tt_smooth15 = boxcar_smooth(&delta_aa_minus_tt, 7);

    let mut p_coh = vec![0.0_f64; STFT_LEN];
    let mut coh_amp = vec![0.0_f64; STFT_LEN];
    let mut coh_phi_deg = vec![0.0_f64; STFT_LEN];
    for g in 0..STFT_LEN {
        let zc: Vec<Complex64> = mbs.iter().map(|m| m.z_coh[g]).collect();
        p_coh[g] = leave_one_out_pcoh(&zc, &n_col);
        let z_sum: Complex64 = zc.iter().sum();
        let z_bar = z_sum / n_tot;
        coh_amp[g] = z_bar.norm();
        coh_phi_deg[g] = crate::dsp::wrap_deg(z_bar.arg().to_degrees());
    }

    // --- Q1: Core [M+1, 65] vs Flank [95, 195] ---
    let mr = cfg.mask_radius;
    let mut w_comp_cmf = vec![0.0_f64; COMP_LEN];
    let mut w_comp_core = vec![0.0_f64; COMP_LEN];
    let n_cc_comp = x_comp.iter().filter(|&&x| x.abs() > mr && x.abs() <= 65).count().max(1) as f64;
    let n_cf_comp = x_comp.iter().filter(|&&x| x.abs() >= 95 && x.abs() <= 195).count().max(1) as f64;
    for (i, &x) in x_comp.iter().enumerate() {
        if x.abs() > mr && x.abs() <= 65 {
            w_comp_cmf[i] += 1.0 / n_cc_comp;
            w_comp_core[i] += 1.0 / n_cc_comp;
        } else if x.abs() >= 95 && x.abs() <= 195 {
            w_comp_cmf[i] -= 1.0 / n_cf_comp;
        }
    }

    let mut w_stft_cmf = vec![0.0_f64; STFT_LEN];
    let mut w_stft_core = vec![0.0_f64; STFT_LEN];
    let mut core_mask_stft = vec![false; STFT_LEN];
    let mut flank_mask_stft = vec![false; STFT_LEN];
    let stft_core_lo = mr.max(10);
    for (i, &x) in x_stft.iter().enumerate() {
        if x.abs() > stft_core_lo && x.abs() <= 65 {
            core_mask_stft[i] = true;
        } else if x.abs() >= 105 && x.abs() <= 195 {
            flank_mask_stft[i] = true;
        }
    }
    let n_cc_stft = core_mask_stft.iter().filter(|&&m| m).count().max(1) as f64;
    let n_cf_stft = flank_mask_stft.iter().filter(|&&m| m).count().max(1) as f64;
    for i in 0..STFT_LEN {
        if core_mask_stft[i] {
            w_stft_cmf[i] += 1.0 / n_cc_stft;
            w_stft_core[i] += 1.0 / n_cc_stft;
        } else if flank_mask_stft[i] {
            w_stft_cmf[i] -= 1.0 / n_cf_stft;
        }
    }

    let q1_gc_cmf = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_cmf), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 11);
    let q1_pat_cmf = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_cmf), 1, cfg.n_perm, cfg.n_boot, cfg.seed + 12);
    let q1_inc_cmf = eval_linear_contrasts(&mbs, n_tot, Some(&w_stft_cmf), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 13);
    let (p_coh_core, p_coh_flank, q1_coh_cmf) = eval_pcoh_contrast(&mbs, &n_col, &core_mask_stft, &flank_mask_stft, cfg.n_perm, cfg.n_boot, cfg.seed + 14);
    let q1_gc_core = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_core), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 15);
    let q1_inc_core = eval_linear_contrasts(&mbs, n_tot, Some(&w_stft_core), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 16);

    let q1_call = {
        let is_rot_core = (q1_coh_cmf.p_two_sided <= 0.05 && q1_coh_cmf.estimate > 0.02)
            || (q1_inc_cmf.p_two_sided <= 0.05 && q1_inc_cmf.estimate > 0.0 && q1_coh_cmf.estimate >= 0.0);
        let is_comp_core = q1_gc_cmf.p_two_sided <= 0.05
            && q1_gc_cmf.estimate > 0.0
            && q1_pat_cmf.p_two_sided <= 0.05
            && q1_pat_cmf.estimate < 0.0;
        let is_linker_nfr = (q1_inc_cmf.p_two_sided <= 0.05
            && q1_inc_cmf.estimate < 0.0
            && q1_coh_cmf.estimate <= 0.02)
            || (q1_coh_cmf.p_two_sided <= 0.05 && q1_coh_cmf.estimate < -0.02)
            || (q1_gc_cmf.p_two_sided <= 0.05
                && q1_gc_cmf.estimate < 0.0
                && q1_pat_cmf.p_two_sided <= 0.05
                && q1_pat_cmf.estimate > 0.0
                && q1_coh_cmf.estimate <= 0.02);
        let is_all_null = q1_coh_cmf.p_two_sided > 0.05
            && q1_inc_cmf.p_two_sided > 0.05
            && q1_gc_cmf.p_two_sided > 0.05
            && q1_pat_cmf.p_two_sided > 0.05;
        if is_rot_core {
            "CORE_ENRICHED_ROTATIONAL"
        } else if is_comp_core {
            "CORE_ENRICHED_COMPOSITIONAL_ONLY"
        } else if is_linker_nfr {
            "LINKER_NFR_ENRICHED"
        } else if is_all_null {
            "OCCUPANCY_AGNOSTIC_NULL"
        } else {
            "MIXED_OR_MODERATE"
        }
    }.to_string();

    // --- Q2: Downstream [20, 180] vs Upstream [-180, -20] & Template Cross-Correlation ---
    let mut w_comp_asym = vec![0.0_f64; COMP_LEN];
    let n_dn_comp = x_comp.iter().filter(|&&x| (20..=180).contains(&x)).count() as f64;
    for (i, &x) in x_comp.iter().enumerate() {
        if (20..=180).contains(&x) {
            w_comp_asym[i] = 1.0 / n_dn_comp;
        } else if (-180..=-20).contains(&x) {
            w_comp_asym[i] = -1.0 / n_dn_comp;
        }
    }
    let mut w_stft_asym = vec![0.0_f64; STFT_LEN];
    let n_dn_stft = x_stft.iter().filter(|&&x| (20..=180).contains(&x)).count() as f64;
    for (i, &x) in x_stft.iter().enumerate() {
        if (20..=180).contains(&x) {
            w_stft_asym[i] = 1.0 / n_dn_stft;
        } else if (-180..=-20).contains(&x) {
            w_stft_asym[i] = -1.0 / n_dn_stft;
        }
    }
    let q2_gc = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_asym), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 21);
    let q2_pat = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_asym), 1, cfg.n_perm, cfg.n_boot, cfg.seed + 22);
    let q2_inc = eval_linear_contrasts(&mbs, n_tot, Some(&w_stft_asym), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 23);
    let q2_aatt = eval_linear_contrasts(&mbs, n_tot, None, Some(&w_comp_asym), 3, cfg.n_perm, cfg.n_boot, cfg.seed + 24);
    let pos_side: Vec<f64> = (1..=180).map(|d| delta_aa_minus_tt_smooth15[200 + d]).collect();
    let neg_side_neg: Vec<f64> = (1..=180).map(|d| -delta_aa_minus_tt_smooth15[200 - d]).collect();
    let aa_minus_tt_anti_sym_corr = pearson_corr(&pos_side, &neg_side_neg);

    let (
        d_hat_gc,
        d_hat_gc_r,
        d_hat_gc_ci,
        d_hat_inc,
        d_hat_inc_r,
        d_hat_inc_ci,
        d_hat_coh,
        d_hat_coh_r,
        d_hat_coh_ci,
        d_hat_comp,
        d_hat_comp_ci,
    ) = if let Some(t) = template {
        let (dg, rg) = best_shift_comp(&delta_gc, &t.gc_401, mr);
        let (di, ri) = best_shift_stft(&delta_p_incoh, &t.incoh_81, mr);
        let (d_c, rc) = best_shift_stft(&p_coh, &t.coh_81, mr);
        let n_b_shift = cfg.n_boot.min(200);
        let mut bs_g = Vec::with_capacity(n_b_shift);
        let mut bs_i = Vec::with_capacity(n_b_shift);
        let mut bs_h = Vec::with_capacity(n_b_shift);
        let mut bs_c = Vec::with_capacity(n_b_shift);
        let pairs_b: Vec<(f64, f64, f64, f64)> = (0..n_b_shift)
            .into_par_iter()
            .map(|bi| {
                let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(3_000_003) ^ ((bi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let mut bgc = vec![0.0_f64; COMP_LEN];
                let mut binc = vec![0.0_f64; STFT_LEN];
                let mut bzc_sum = vec![Complex64::new(0.0, 0.0); STFT_LEN];
                let mut bzc_sn = vec![0.0_f64; STFT_LEN];
                let mut bn = 0.0_f64;
                let mut bn_sq = 0.0_f64;
                for _ in 0..b {
                    let ix = rng.gen_range(0..b);
                    let w_n = n_col[ix];
                    bn += w_n;
                    bn_sq += w_n * w_n;
                    for x in 0..COMP_LEN {
                        bgc[x] += mbs[ix].gc[x];
                    }
                    for g in 0..STFT_LEN {
                        binc[g] += mbs[ix].incoh[g];
                        let z = mbs[ix].z_coh[g];
                        bzc_sum[g] += z;
                        bzc_sn[g] += z.norm_sqr();
                    }
                }
                for v in &mut bgc { *v /= bn.max(1.0); }
                for v in &mut binc { *v /= bn.max(1.0); }
                let bdenom = (bn * bn - bn_sq).max(1.0);
                let mut bpcoh = vec![0.0_f64; STFT_LEN];
                for g in 0..STFT_LEN {
                    bpcoh[g] = (bzc_sum[g].norm_sqr() - bzc_sn[g]) / bdenom;
                }
                let (bg_d, _) = best_shift_comp(&bgc, &t.gc_401, mr);
                let (bi_d, _) = best_shift_stft(&binc, &t.incoh_81, mr);
                let (bh_d, _) = best_shift_stft(&bpcoh, &t.coh_81, mr);
                (bg_d, bi_d, bh_d, 0.5 * (bh_d + bi_d))
            })
            .collect();
        for (a, bi_d, bh_d, c_d) in pairs_b {
            bs_g.push(a);
            bs_i.push(bi_d);
            bs_h.push(bh_d);
            bs_c.push(c_d);
        }
        bs_g.sort_by(|a, b| a.total_cmp(b));
        bs_i.sort_by(|a, b| a.total_cmp(b));
        bs_h.sort_by(|a, b| a.total_cmp(b));
        bs_c.sort_by(|a, b| a.total_cmp(b));
        let dc = 0.5 * (d_c + di);
        (
            Some(dg),
            Some(rg),
            Some([percentile_linear(&bs_g, 2.5), percentile_linear(&bs_g, 97.5)]),
            Some(di),
            Some(ri),
            Some([percentile_linear(&bs_i, 2.5), percentile_linear(&bs_i, 97.5)]),
            Some(d_c),
            Some(rc),
            Some([percentile_linear(&bs_h, 2.5), percentile_linear(&bs_h, 97.5)]),
            Some(dc),
            Some([percentile_linear(&bs_c, 2.5), percentile_linear(&bs_c, 97.5)]),
        )
    } else {
        (None, None, None, None, None, None, None, None, None, None, None)
    };

    // --- Q3: Footprint Shape Morphology ---
    let mean_comp_band = |arr: &[f64], lo: i32, hi: i32| -> f64 {
        let mut s = 0.0;
        let mut c = 0usize;
        for (&v, &x) in arr.iter().zip(x_comp.iter()) {
            let ax = x.abs();
            if ax > mr && ax >= lo && ax <= hi {
                s += v;
                c += 1;
            }
        }
        if c > 0 { s / (c as f64) } else { 0.0 }
    };
    let mean_stft_band = |arr: &[f64], lo: i32, hi: i32| -> f64 {
        let mut s = 0.0;
        let mut c = 0usize;
        for (&v, &x) in arr.iter().zip(x_stft.iter()) {
            let ax = x.abs();
            if ax > mr && ax >= lo && ax <= hi {
                s += v;
                c += 1;
            }
        }
        if c > 0 { s / (c as f64) } else { 0.0 }
    };
    let dome_gc = mean_comp_band(&delta_gc, 0, 40);
    let outer_gc = mean_comp_band(&delta_gc, 45, 75);
    let trough_gc = mean_comp_band(&delta_gc, 85, 115);
    let neighbor_gc = mean_comp_band(&delta_gc, 160, 200);
    let dome_inc = mean_stft_band(&delta_p_incoh, 0, 40);
    let outer_inc = mean_stft_band(&delta_p_incoh, 45, 75);
    let trough_inc = mean_stft_band(&delta_p_incoh, 85, 115);
    let neighbor_inc = mean_stft_band(&delta_p_incoh, 160, 200);
    let gc_fwhm = fwhm_center(&delta_gc_smooth15, &x_comp, mr);
    let inc_fwhm = fwhm_center(&delta_p_incoh, &x_stft, mr);

    let dome_coh = mean_stft_band(&p_coh, 0, 40);
    let trough_coh = mean_stft_band(&p_coh, 85, 115);

    let is_rot_morph = (q1_coh_cmf.p_two_sided <= 0.05 && q1_coh_cmf.estimate > 0.02)
        || (q1_inc_cmf.p_two_sided <= 0.05 && q1_inc_cmf.estimate > 0.0 && q1_coh_cmf.estimate >= 0.0);
    let morphology_call = if is_rot_morph {
        if dome_inc > outer_inc * 1.15 && dome_coh > trough_coh {
            "DYAD_LOCKED_CORE"
        } else {
            "CORE_WIDE_OR_SHL_SHOULDER"
        }
    } else if trough_gc > dome_gc || q1_gc_cmf.estimate < -0.002 {
        "LINKER_DIP_INVERTED"
    } else if q1_gc_cmf.p_two_sided <= 0.05 && q1_gc_cmf.estimate > 0.005 {
        "CORE_WIDE_GC_DOME"
    } else {
        "FLAT_OR_WEAK"
    }.to_string();

    // --- Q4: Symmetric SHL ±s Mixture & Twist Gradient ---
    let (
        s_hat_gc,
        s_hat_gc_ci,
        r2_gc_best,
        r2_gc_s0,
        s_hat_inc,
        s_hat_inc_ci,
        r2_inc_best,
        r2_inc_s0,
        s_hat_coh,
        s_hat_coh_ci,
        r2_coh_best,
        r2_coh_s0,
    ) = if let Some(t) = template {
        let (sg, r2g, r2g0) = fit_symmetric_shl_comp(&delta_gc, &t.gc_401, mr);
        let (si, r2i, r2i0) = fit_symmetric_shl_stft(&delta_p_incoh, &t.incoh_81, mr);
        let (sc, r2c, r2c0) = fit_symmetric_shl_stft(&p_coh, &t.coh_81, mr);
        let n_b_s = cfg.n_boot.min(200);
        let shl_b: Vec<(f64, f64, f64)> = (0..n_b_s)
            .into_par_iter()
            .map(|bi| {
                let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(4_000_003) ^ ((bi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let mut bgc = vec![0.0_f64; COMP_LEN];
                let mut binc = vec![0.0_f64; STFT_LEN];
                let mut bzc_sum = vec![Complex64::new(0.0, 0.0); STFT_LEN];
                let mut bzc_sn = vec![0.0_f64; STFT_LEN];
                let mut bn = 0.0_f64;
                let mut bn_sq = 0.0_f64;
                for _ in 0..b {
                    let ix = rng.gen_range(0..b);
                    let w_n = n_col[ix];
                    bn += w_n;
                    bn_sq += w_n * w_n;
                    for x in 0..COMP_LEN { bgc[x] += mbs[ix].gc[x]; }
                    for g in 0..STFT_LEN {
                        binc[g] += mbs[ix].incoh[g];
                        let z = mbs[ix].z_coh[g];
                        bzc_sum[g] += z;
                        bzc_sn[g] += z.norm_sqr();
                    }
                }
                for v in &mut bgc { *v /= bn.max(1.0); }
                for v in &mut binc { *v /= bn.max(1.0); }
                let bdenom = (bn * bn - bn_sq).max(1.0);
                let mut bpcoh = vec![0.0_f64; STFT_LEN];
                for g in 0..STFT_LEN {
                    bpcoh[g] = (bzc_sum[g].norm_sqr() - bzc_sn[g]) / bdenom;
                }
                let (bsg, _, _) = fit_symmetric_shl_comp(&bgc, &t.gc_401, mr);
                let (bsi, _, _) = fit_symmetric_shl_stft(&binc, &t.incoh_81, mr);
                let (bsc, _, _) = fit_symmetric_shl_stft(&bpcoh, &t.coh_81, mr);
                (bsg, bsi, bsc)
            })
            .collect();
        let mut vg: Vec<f64> = shl_b.iter().map(|x| x.0).collect();
        let mut vi: Vec<f64> = shl_b.iter().map(|x| x.1).collect();
        let mut vc: Vec<f64> = shl_b.iter().map(|x| x.2).collect();
        vg.sort_by(|a, b| a.total_cmp(b));
        vi.sort_by(|a, b| a.total_cmp(b));
        vc.sort_by(|a, b| a.total_cmp(b));
        (
            Some(sg),
            Some([percentile_linear(&vg, 2.5), percentile_linear(&vg, 97.5)]),
            Some(r2g),
            Some(r2g0),
            Some(si),
            Some([percentile_linear(&vi, 2.5), percentile_linear(&vi, 97.5)]),
            Some(r2i),
            Some(r2i0),
            Some(sc),
            Some([percentile_linear(&vc, 2.5), percentile_linear(&vc, 97.5)]),
            Some(r2c),
            Some(r2c0),
        )
    } else {
        (None, None, None, None, None, None, None, None, None, None, None, None)
    };

    let ons = on_freqs();
    let mut twist_p_star_bp = Vec::with_capacity(7);
    for ai in 0..7 {
        let mut best_fi = 0;
        let mut best_p = f64::NEG_INFINITY;
        for fi in 0..N_ON {
            let mut sz = Complex64::new(0.0, 0.0);
            let mut sn = 0.0_f64;
            for mb in &mbs {
                let z = mb.z_twist[ai * N_ON + fi];
                sz += z;
                sn += z.norm_sqr();
            }
            let p_val = sz.norm_sqr() - sn;
            if p_val > best_p {
                best_p = p_val;
                best_fi = fi;
            }
        }
        twist_p_star_bp.push(1.0 / ons[best_fi]);
    }
    // [-50, -35, -20, 0, +20, +35, +50] -> center (idx 3) minus outer mean (idx 0,1,5,6)
    let outer_twist = 0.25 * (twist_p_star_bp[0] + twist_p_star_bp[1] + twist_p_star_bp[5] + twist_p_star_bp[6]);
    let twist_center_vs_outer_bp = twist_p_star_bp[3] - outer_twist;

    TranslationalScanResult {
        n_input: n_in,
        n_valid_whole501bp: n_valid,
        n_thinned,
        n_matched_pairs,
        n_clusters: b,
        k_eff_mean,
        x_comp,
        x_stft,
        delta_gc,
        delta_gc_smooth15,
        delta_poly_at,
        delta_poly_at_smooth15,
        delta_aa_minus_tt,
        delta_aa_minus_tt_smooth15,
        delta_p_incoh,
        p_coh,
        coh_amp,
        coh_phi_deg,
        q1: Q1Readout {
            delta_gc_core_minus_flank: q1_gc_cmf,
            delta_poly_at_core_minus_flank: q1_pat_cmf,
            delta_incoh_core_minus_flank: q1_inc_cmf,
            p_coh_core_mean: p_coh_core,
            p_coh_flank_mean: p_coh_flank,
            p_coh_core_minus_flank: q1_coh_cmf,
            delta_gc_core_mean: q1_gc_core,
            delta_incoh_core_mean: q1_inc_core,
            call: q1_call,
        },
        q2: Q2Readout {
            asym_gc_down_minus_up: q2_gc,
            asym_poly_at_down_minus_up: q2_pat,
            asym_incoh_down_minus_up: q2_inc,
            asym_aa_minus_tt_down_minus_up: q2_aatt,
            aa_minus_tt_anti_sym_corr,
            d_hat_gc_bp: d_hat_gc,
            d_hat_gc_r: d_hat_gc_r,
            d_hat_gc_ci95_bp: d_hat_gc_ci,
            d_hat_incoh_bp: d_hat_inc,
            d_hat_incoh_r: d_hat_inc_r,
            d_hat_incoh_ci95_bp: d_hat_inc_ci,
            d_hat_coh_bp: d_hat_coh,
            d_hat_coh_r: d_hat_coh_r,
            d_hat_coh_ci95_bp: d_hat_coh_ci,
            d_hat_composite_bp: d_hat_comp,
            d_hat_composite_ci95_bp: d_hat_comp_ci,
        },
        q3: Q3Readout {
            dome_gc_inner: dome_gc,
            outer_gc_core: outer_gc,
            trough_gc_linker: trough_gc,
            neighbor_gc_core: neighbor_gc,
            dome_incoh_inner: dome_inc,
            outer_incoh_core: outer_inc,
            trough_incoh_linker: trough_inc,
            neighbor_incoh_core: neighbor_inc,
            incoh_fwhm_bp: inc_fwhm,
            gc_fwhm_bp: gc_fwhm,
            morphology_call,
        },
        q4: Q4Readout {
            s_hat_gc_bp: s_hat_gc,
            s_hat_gc_ci95_bp: s_hat_gc_ci,
            r2_gc_best,
            r2_gc_s0,
            s_hat_incoh_bp: s_hat_inc,
            s_hat_incoh_ci95_bp: s_hat_inc_ci,
            r2_incoh_best: r2_inc_best,
            r2_incoh_s0: r2_inc_s0,
            s_hat_coh_bp: s_hat_coh,
            s_hat_coh_ci95_bp: s_hat_coh_ci,
            r2_coh_best,
            r2_coh_s0,
            twist_p_star_bp,
            twist_center_vs_outer_bp,
        },
        warning: None,
    }
    }
}

pub fn run_translational_scan_core(
    seqs: &BTreeMap<String, Vec<u8>>,
    seqs_are_encoded: bool,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
    win501_ok: &BTreeMap<String, Vec<u8>>,
    template: Option<&TranslationalTemplate>,
    cfg: &TranslationalConfig,
) -> TranslationalScanResult {
    let corpus = TranslationalCorpus::new(seqs, seqs_are_encoded, win501_ok);
    corpus.scan(events_by_c, strands_by_c, template, cfg)
}

fn zero_scalar() -> ScalarReadout {
    ScalarReadout {
        estimate: 0.0,
        se: 0.0,
        z_score: 0.0,
        p_two_sided: 1.0,
        ci95: [0.0, 0.0],
    }
}

fn empty_result(n_in: usize, n_valid: usize, n_thinned: usize, x_comp: Vec<i32>, x_stft: Vec<i32>, msg: &str) -> TranslationalScanResult {
    TranslationalScanResult {
        n_input: n_in,
        n_valid_whole501bp: n_valid,
        n_thinned,
        n_matched_pairs: 0,
        n_clusters: 0,
        k_eff_mean: 0.0,
        x_comp,
        x_stft,
        delta_gc: vec![0.0; COMP_LEN],
        delta_gc_smooth15: vec![0.0; COMP_LEN],
        delta_poly_at: vec![0.0; COMP_LEN],
        delta_poly_at_smooth15: vec![0.0; COMP_LEN],
        delta_aa_minus_tt: vec![0.0; COMP_LEN],
        delta_aa_minus_tt_smooth15: vec![0.0; COMP_LEN],
        delta_p_incoh: vec![0.0; STFT_LEN],
        p_coh: vec![0.0; STFT_LEN],
        coh_amp: vec![0.0; STFT_LEN],
        coh_phi_deg: vec![0.0; STFT_LEN],
        q1: Q1Readout {
            delta_gc_core_minus_flank: zero_scalar(),
            delta_poly_at_core_minus_flank: zero_scalar(),
            delta_incoh_core_minus_flank: zero_scalar(),
            p_coh_core_mean: 0.0,
            p_coh_flank_mean: 0.0,
            p_coh_core_minus_flank: zero_scalar(),
            delta_gc_core_mean: zero_scalar(),
            delta_incoh_core_mean: zero_scalar(),
            call: "INSUFFICIENT_DATA".to_string(),
        },
        q2: Q2Readout {
            asym_gc_down_minus_up: zero_scalar(),
            asym_poly_at_down_minus_up: zero_scalar(),
            asym_incoh_down_minus_up: zero_scalar(),
            asym_aa_minus_tt_down_minus_up: zero_scalar(),
            aa_minus_tt_anti_sym_corr: 0.0,
            d_hat_gc_bp: None,
            d_hat_gc_r: None,
            d_hat_gc_ci95_bp: None,
            d_hat_incoh_bp: None,
            d_hat_incoh_r: None,
            d_hat_incoh_ci95_bp: None,
            d_hat_coh_bp: None,
            d_hat_coh_r: None,
            d_hat_coh_ci95_bp: None,
            d_hat_composite_bp: None,
            d_hat_composite_ci95_bp: None,
        },
        q3: Q3Readout {
            dome_gc_inner: 0.0,
            outer_gc_core: 0.0,
            trough_gc_linker: 0.0,
            neighbor_gc_core: 0.0,
            dome_incoh_inner: 0.0,
            outer_incoh_core: 0.0,
            trough_incoh_linker: 0.0,
            neighbor_incoh_core: 0.0,
            incoh_fwhm_bp: 0.0,
            gc_fwhm_bp: 0.0,
            morphology_call: "INSUFFICIENT_DATA".to_string(),
        },
        q4: Q4Readout {
            s_hat_gc_bp: None,
            s_hat_gc_ci95_bp: None,
            r2_gc_best: None,
            r2_gc_s0: None,
            s_hat_incoh_bp: None,
            s_hat_incoh_ci95_bp: None,
            r2_incoh_best: None,
            r2_incoh_s0: None,
            s_hat_coh_bp: None,
            s_hat_coh_ci95_bp: None,
            r2_coh_best: None,
            r2_coh_s0: None,
            twist_p_star_bp: vec![10.3; 7],
            twist_center_vs_outer_bp: 0.0,
        },
        warning: Some(msg.to_string()),
    }
}
