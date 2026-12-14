use std::collections::BTreeMap;

use num_complex::Complex64;
use rand::{Rng, RngCore, SeedableRng};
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
    pub q1_pcoh_floor: f64,
    pub q2_max_ci_width_bp: f64,
    pub q4_r2_min: f64,
    pub q4_max_ci_width_bp: f64,
    pub q4_max_s_upper_bp: f64,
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
            q1_pcoh_floor: 0.02,
            q2_max_ci_width_bp: 40.0,
            q4_r2_min: 0.60,
            q4_max_ci_width_bp: 25.0,
            q4_max_s_upper_bp: 79.0,
            n_perm: 999,
            n_boot: 200,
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
    pub coh_on_minus_sb_core: ScalarReadout,
    pub coh_vs_sb_ratio: f64,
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
    pub d_hat_gc_ci_width_bp: Option<f64>,
    pub d_hat_incoh_bp: Option<f64>,
    pub d_hat_incoh_r: Option<f64>,
    pub d_hat_incoh_ci95_bp: Option<[f64; 2]>,
    pub d_hat_incoh_ci_width_bp: Option<f64>,
    pub d_hat_coh_bp: Option<f64>,
    pub d_hat_coh_r: Option<f64>,
    pub d_hat_coh_ci95_bp: Option<[f64; 2]>,
    pub d_hat_coh_ci_width_bp: Option<f64>,
    pub d_hat_composite_bp: Option<f64>,
    pub d_hat_composite_ci95_bp: Option<[f64; 2]>,
    pub q2_identifiable_gc: bool,
    pub q2_identifiable_incoh: bool,
    pub q2_identifiable_coh: bool,
    pub q2_identifiable: bool,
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
    pub q4_raw_fit_pass: bool,
    pub q4_verdict: String,
    pub twist_p_star_bp: Vec<f64>,
    pub twist_center_vs_outer_bp: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct TranslationalPairComparison {
    pub n_matched_a: usize,
    pub n_matched_b: usize,
    pub n_blocks_a: usize,
    pub n_blocks_b: usize,
    pub p_coh_cmf_diff: ScalarReadout,
    pub delta_incoh_cmf_diff: ScalarReadout,
    pub delta_gc_cmf_diff: ScalarReadout,
    pub s_hat_gc_diff: Option<ScalarReadout>,
    pub s_hat_incoh_diff: Option<ScalarReadout>,
    pub warning: Option<String>,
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

#[inline]
fn split_contiguous_ranges(keep: &[usize]) -> (std::ops::Range<usize>, std::ops::Range<usize>, usize) {
    if keep.is_empty() {
        return (0..0, 0..0, 0);
    }
    if let Some(idx) = keep.windows(2).position(|w| w[1] != w[0] + 1) {
        let split = idx + 1;
        let r1 = keep[0]..(keep[idx] + 1);
        let r2 = keep[split]..(keep[keep.len() - 1] + 1);
        debug_assert_eq!((r1.end - r1.start) + (r2.end - r2.start), keep.len());
        (r1, r2, split)
    } else {
        (keep[0]..(keep[keep.len() - 1] + 1), 0..0, keep.len())
    }
}

/// Precomputed masked weighted-GLS Hann weights for all 81 STFT positions & 7 twist anchors.
pub(crate) struct StftProjectors {
    pub(crate) ranges: Vec<(std::ops::Range<usize>, std::ops::Range<usize>)>,
    pub(crate) split_idx: Vec<usize>,
    pub(crate) coh_inv_l2: Vec<f64>,
    pub(crate) coh_re: Vec<Vec<f64>>,
    pub(crate) coh_im: Vec<Vec<f64>>,
    pub(crate) sb_re: Vec<[Vec<f64>; 2]>, // [SB_hi(1/7.5), SB_lo(1/15.0)]
    pub(crate) sb_im: Vec<[Vec<f64>; 2]>,
    pub(crate) twist_ranges: Vec<(std::ops::Range<usize>, std::ops::Range<usize>)>,
    pub(crate) twist_split: Vec<usize>,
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
    fn l2_inv(pr: &[f64], pi: &[f64]) -> f64 {
        let l2 = pr
            .iter()
            .zip(pi.iter())
            .map(|(&r, &i)| r * r + i * i)
            .sum::<f64>()
            .sqrt()
            .max(1e-18);
        1.0 / l2
    }

    fn normalize_proj(pr: &[f64], pi: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let inv = Self::l2_inv(pr, pi);
        (
            pr.iter().map(|&r| r * inv).collect(),
            pi.iter().map(|&i| i * inv).collect(),
        )
    }

    pub(crate) fn build(mask_radius: i32) -> Self {
        let t_steps: Vec<f64> = (0..(WIN_LEN - 1)).map(|s| -249.5 + (s as f64)).collect();
        let m_rad = mask_radius as f64;
        let incoh_freqs = [F0, 1.0 / 7.5, 1.0 / 15.0];

        let mut ranges = Vec::with_capacity(STFT_LEN);
        let mut split_idx = Vec::with_capacity(STFT_LEN);
        let mut coh_inv_l2 = Vec::with_capacity(STFT_LEN);
        let mut coh_re = Vec::with_capacity(STFT_LEN);
        let mut coh_im = Vec::with_capacity(STFT_LEN);
        let mut sb_re = Vec::with_capacity(STFT_LEN);
        let mut sb_im = Vec::with_capacity(STFT_LEN);

        for g in 0..STFT_LEN {
            let xg = (-200 + (g as i32) * (STFT_STEP as i32)) as f64;
            let keep: Vec<usize> = (0..(WIN_LEN - 1))
                .filter(|&s| {
                    let ts = t_steps[s];
                    (ts - xg).abs() < STFT_HALF_W && ts.abs() > m_rad
                })
                .collect();
            let (r1, r2, split) = split_contiguous_ranges(&keep);
            let (pr0, pi0) = solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, F0);
            let inv0 = Self::l2_inv(&pr0, &pi0);
            let (pr1, pi1) =
                solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, incoh_freqs[1]);
            let (pr2, pi2) =
                solve_gls_single_window(&t_steps, &keep, xg, STFT_HALF_W, incoh_freqs[2]);
            let (npr1, npi1) = Self::normalize_proj(&pr1, &pi1);
            let (npr2, npi2) = Self::normalize_proj(&pr2, &pi2);
            ranges.push((r1, r2));
            split_idx.push(split);
            coh_inv_l2.push(inv0);
            coh_re.push(pr0);
            coh_im.push(pi0);
            sb_re.push([npr1, npr2]);
            sb_im.push([npi1, npi2]);
        }

        let ons = on_freqs();
        let twist_half = 21.0;
        let mut twist_ranges = Vec::with_capacity(TWIST_ANCHORS.len());
        let mut twist_split = Vec::with_capacity(TWIST_ANCHORS.len());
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
            let (r1, r2, sp) = split_contiguous_ranges(&keep);
            let mut tr_arr: [Vec<f64>; N_ON] = std::array::from_fn(|_| Vec::new());
            let mut ti_arr: [Vec<f64>; N_ON] = std::array::from_fn(|_| Vec::new());
            for fi in 0..N_ON {
                let (pr, pi) = solve_gls_single_window(&t_steps, &keep, xf, twist_half, ons[fi]);
                tr_arr[fi] = pr;
                ti_arr[fi] = pi;
            }
            twist_ranges.push((r1, r2));
            twist_split.push(sp);
            twist_re.push(tr_arr);
            twist_im.push(ti_arr);
        }

        Self {
            ranges,
            split_idx,
            coh_inv_l2,
            coh_re,
            coh_im,
            sb_re,
            sb_im,
            twist_ranges,
            twist_split,
            twist_re,
            twist_im,
        }
    }
}

#[inline(always)]
fn dot_coh_and_sb_slice(
    dr: &[f64],
    di: &[f64],
    cr: &[f64],
    ci: &[f64],
    r1: &[f64],
    i1: &[f64],
    r2: &[f64],
    i2: &[f64],
    z0: &mut Complex64,
    z1: &mut Complex64,
    z2: &mut Complex64,
) {
    let n = dr.len();
    let (mut z0r, mut z0i, mut z1r, mut z1i, mut z2r, mut z2i) =
        (z0.re, z0.im, z1.re, z1.im, z2.re, z2.im);
    for k in 0..n {
        let wr = dr[k];
        let wi = di[k];
        z0r += wr * cr[k] - wi * ci[k];
        z0i += wr * ci[k] + wi * cr[k];
        z1r += wr * r1[k] - wi * i1[k];
        z1i += wr * i1[k] + wi * r1[k];
        z2r += wr * r2[k] - wi * i2[k];
        z2i += wr * i2[k] + wi * r2[k];
    }
    z0.re = z0r;
    z0.im = z0i;
    z1.re = z1r;
    z1.im = z1i;
    z2.re = z2r;
    z2.im = z2i;
}

#[inline(always)]
fn dot_complex_slice(dr: &[f64], di: &[f64], pr: &[f64], pi: &[f64], z: &mut Complex64) {
    let n = dr.len();
    let (mut zr, mut zi) = (z.re, z.im);
    for k in 0..n {
        let wr = dr[k];
        let wi = di[k];
        zr += wr * pr[k] - wi * pi[k];
        zi += wr * pi[k] + wi * pr[k];
    }
    z.re = zr;
    z.im = zi;
}

#[inline]
pub(crate) fn extract_win_dinuc_and_poly(
    seq_b: &[u8],
    pos: i64,
    strand: i8,
    w12_lut_re: &[f64; 17],
    w12_lut_im: &[f64; 17],
    win: &mut [u8; WIN_LEN],
    d_re: &mut [f64; WIN_LEN - 1],
    d_im: &mut [f64; WIN_LEN - 1],
    aa_tt_step: &mut [f64; WIN_LEN - 1],
    poly_full: &mut [f64; WIN_LEN],
) {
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
    for s in 0..(WIN_LEN - 1) {
        let b0 = win[s];
        let b1 = win[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            d_re[s] = w12_lut_re[d];
            d_im[s] = w12_lut_im[d];
            aa_tt_step[s] = if b0 == 0 && b1 == 0 {
                1.0
            } else if b0 == 3 && b1 == 3 {
                -1.0
            } else {
                0.0
            };
        } else {
            d_re[s] = 0.0;
            d_im[s] = 0.0;
            aa_tt_step[s] = 0.0;
        }
    }
    poly_full.fill(0.0);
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
}

#[allow(clippy::too_many_arguments)]
fn accumulate_window_into_block(
    seq_b: &[u8],
    pos: i64,
    strand: i8,
    proj: &StftProjectors,
    w12_lut_re: &[f64; 17],
    w12_lut_im: &[f64; 17],
    signed_w: f64,
    full_scan: bool,
    acc_z_coh: &mut [Complex64; STFT_LEN],
    acc_z_coh_sb: &mut [[Complex64; STFT_LEN]; 2],
    acc_incoh: &mut [f64; STFT_LEN],
    acc_gc: &mut [f64; COMP_LEN],
    acc_poly_at: &mut [f64; COMP_LEN],
    acc_aa_tt: &mut [f64; COMP_LEN],
    acc_d_re: &mut [f64; WIN_LEN - 1],
    acc_d_im: &mut [f64; WIN_LEN - 1],
) {
    let mut win = [4u8; WIN_LEN];
    let mut d_re = [0.0_f64; WIN_LEN - 1];
    let mut d_im = [0.0_f64; WIN_LEN - 1];
    let mut aa_tt_step = [0.0_f64; WIN_LEN - 1];
    let mut poly_full = [0.0_f64; WIN_LEN];
    extract_win_dinuc_and_poly(
        seq_b,
        pos,
        strand,
        w12_lut_re,
        w12_lut_im,
        &mut win,
        &mut d_re,
        &mut d_im,
        &mut aa_tt_step,
        &mut poly_full,
    );

    if full_scan {
        for s in 0..(WIN_LEN - 1) {
            acc_d_re[s] += signed_w * d_re[s];
            acc_d_im[s] += signed_w * d_im[s];
        }
        for x_i in 0..COMP_LEN {
            let k = 50 + x_i;
            let b = win[k];
            if b == 1 || b == 2 {
                acc_gc[x_i] += signed_w;
            }
            acc_poly_at[x_i] += signed_w * poly_full[k];
            acc_aa_tt[x_i] += signed_w * 0.5 * (aa_tt_step[k - 1] + aa_tt_step[k]);
        }
    } else {
        for x_i in 0..COMP_LEN {
            let b = win[50 + x_i];
            if b == 1 || b == 2 {
                acc_gc[x_i] += signed_w;
            }
        }
    }

    for g in 0..STFT_LEN {
        let (ref r1, ref r2) = proj.ranges[g];
        let sp = proj.split_idx[g];
        let mut z0 = Complex64::new(0.0, 0.0);
        let mut z1 = Complex64::new(0.0, 0.0);
        let mut z2 = Complex64::new(0.0, 0.0);
        if !r1.is_empty() {
            dot_coh_and_sb_slice(
                &d_re[r1.clone()],
                &d_im[r1.clone()],
                &proj.coh_re[g][..sp],
                &proj.coh_im[g][..sp],
                &proj.sb_re[g][0][..sp],
                &proj.sb_im[g][0][..sp],
                &proj.sb_re[g][1][..sp],
                &proj.sb_im[g][1][..sp],
                &mut z0,
                &mut z1,
                &mut z2,
            );
        }
        if !r2.is_empty() {
            dot_coh_and_sb_slice(
                &d_re[r2.clone()],
                &d_im[r2.clone()],
                &proj.coh_re[g][sp..],
                &proj.coh_im[g][sp..],
                &proj.sb_re[g][0][sp..],
                &proj.sb_im[g][0][sp..],
                &proj.sb_re[g][1][sp..],
                &proj.sb_im[g][1][sp..],
                &mut z0,
                &mut z1,
                &mut z2,
            );
        }
        let inv0 = proj.coh_inv_l2[g];
        let z0_norm_sq = z0.norm_sqr() * (inv0 * inv0);
        let pin = z0_norm_sq - 0.5 * (z1.norm_sqr() + z2.norm_sqr());
        acc_z_coh[g] += z0 * signed_w;
        if full_scan {
            acc_z_coh_sb[0][g] += z1 * signed_w;
            acc_z_coh_sb[1][g] += z2 * signed_w;
        }
        acc_incoh[g] += pin * signed_w;
    }
}

#[inline(always)]
pub(crate) fn dot_stft_z0_sb_window(
    d_re: &[f64; WIN_LEN - 1],
    d_im: &[f64; WIN_LEN - 1],
    proj: &StftProjectors,
    g: usize,
) -> (Complex64, f64) {
    let (ref r1, ref r2) = proj.ranges[g];
    let sp = proj.split_idx[g];
    let mut z0 = Complex64::new(0.0, 0.0);
    let mut z1 = Complex64::new(0.0, 0.0);
    let mut z2 = Complex64::new(0.0, 0.0);
    if !r1.is_empty() {
        dot_coh_and_sb_slice(
            &d_re[r1.clone()],
            &d_im[r1.clone()],
            &proj.coh_re[g][..sp],
            &proj.coh_im[g][..sp],
            &proj.sb_re[g][0][..sp],
            &proj.sb_im[g][0][..sp],
            &proj.sb_re[g][1][..sp],
            &proj.sb_im[g][1][..sp],
            &mut z0,
            &mut z1,
            &mut z2,
        );
    }
    if !r2.is_empty() {
        dot_coh_and_sb_slice(
            &d_re[r2.clone()],
            &d_im[r2.clone()],
            &proj.coh_re[g][sp..],
            &proj.coh_im[g][sp..],
            &proj.sb_re[g][0][sp..],
            &proj.sb_im[g][0][sp..],
            &proj.sb_re[g][1][sp..],
            &proj.sb_im[g][1][sp..],
            &mut z0,
            &mut z1,
            &mut z2,
        );
    }
    let inv0 = proj.coh_inv_l2[g];
    let pin = z0.norm_sqr() * (inv0 * inv0) - 0.5 * (z1.norm_sqr() + z2.norm_sqr());
    (z0, pin)
}

#[inline(always)]
pub(crate) fn dot_stft_z0_only_window(
    d_re: &[f64; WIN_LEN - 1],
    d_im: &[f64; WIN_LEN - 1],
    proj: &StftProjectors,
    g: usize,
) -> Complex64 {
    let (ref r1, ref r2) = proj.ranges[g];
    let sp = proj.split_idx[g];
    let mut z0 = Complex64::new(0.0, 0.0);
    if !r1.is_empty() {
        dot_complex_slice(
            &d_re[r1.clone()],
            &d_im[r1.clone()],
            &proj.coh_re[g][..sp],
            &proj.coh_im[g][..sp],
            &mut z0,
        );
    }
    if !r2.is_empty() {
        dot_complex_slice(
            &d_re[r2.clone()],
            &d_im[r2.clone()],
            &proj.coh_re[g][sp..],
            &proj.coh_im[g][sp..],
            &mut z0,
        );
    }
    z0
}

struct FlatMacroBlocks {
    mb_ids: Vec<i64>,
    b: usize,
    n: Vec<f64>,
    z_coh: Vec<Complex64>,    // [b * STFT_LEN]
    z_coh_sb: Vec<Complex64>, // [b * 2 * STFT_LEN] when full_scan else empty
    incoh: Vec<f64>,          // [b * STFT_LEN]
    gc: Vec<f64>,             // [b * COMP_LEN]
    pat_cmf: Vec<f64>,
    pat_asym: Vec<f64>,
    aatt_asym: Vec<f64>,
}

impl FlatMacroBlocks {
    fn from_sorted_rows(rows: Vec<(i64, BlockTmp)>, full_scan: bool) -> Self {
        let b = rows.len();
        let mut mb_ids = Vec::with_capacity(b);
        let mut n = Vec::with_capacity(b);
        let mut z_coh = Vec::with_capacity(b * STFT_LEN);
        let mut z_coh_sb = Vec::with_capacity(if full_scan { b * 2 * STFT_LEN } else { 0 });
        let mut incoh = Vec::with_capacity(b * STFT_LEN);
        let mut gc = Vec::with_capacity(b * COMP_LEN);
        let mut pat_cmf = Vec::with_capacity(if full_scan { b } else { 0 });
        let mut pat_asym = Vec::with_capacity(if full_scan { b } else { 0 });
        let mut aatt_asym = Vec::with_capacity(if full_scan { b } else { 0 });
        for (id, row) in rows {
            mb_ids.push(id);
            n.push(row.n);
            z_coh.extend_from_slice(&row.z_coh);
            if full_scan {
                z_coh_sb.extend_from_slice(&row.z_coh_sb[0]);
                z_coh_sb.extend_from_slice(&row.z_coh_sb[1]);
                pat_cmf.push(row.pat_cmf);
                pat_asym.push(row.pat_asym);
                aatt_asym.push(row.aatt_asym);
            }
            incoh.extend_from_slice(&row.incoh);
            gc.extend_from_slice(&row.gc);
        }
        Self {
            mb_ids,
            b,
            n,
            z_coh,
            z_coh_sb,
            incoh,
            gc,
            pat_cmf,
            pat_asym,
            aatt_asym,
        }
    }
}

struct BlockTmp {
    n: f64,
    z_coh: [Complex64; STFT_LEN],
    z_coh_sb: [[Complex64; STFT_LEN]; 2],
    incoh: [f64; STFT_LEN],
    gc: [f64; COMP_LEN],
    pat_cmf: f64,
    pat_asym: f64,
    aatt_asym: f64,
}

fn scalar_rademacher_test(
    vals: &[f64],
    n_col: &[f64],
    n_tot: f64,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> ScalarReadout {
    let b = vals.len();
    let sum_obs: f64 = vals.iter().sum();
    let est = sum_obs / n_tot;
    // Centered residual variance per Stats Fix #5
    let var_mb: f64 = vals
        .iter()
        .zip(n_col.iter())
        .map(|(&v, &nb)| {
            let r = v - nb * est;
            r * r
        })
        .sum::<f64>()
        / (n_tot * n_tot);
    let se = var_mb.max(1e-24).sqrt();
    let z_score = est / se;

    let abs_obs = est.abs();
    let p_tiles: Vec<usize> = (0..n_perm).step_by(64).collect();
    let ge: usize = p_tiles
        .into_par_iter()
        .map(|p0| {
            let t_cnt = (n_perm - p0).min(64);
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            let mut sums = [0.0_f64; 64];
            for &v in vals {
                let mask = rng.next_u64();
                for ti in 0..t_cnt {
                    if ((mask >> ti) & 1) == 1 {
                        sums[ti] += v;
                    } else {
                        sums[ti] -= v;
                    }
                }
            }
            let mut cnt = 0usize;
            for ti in 0..t_cnt {
                if (sums[ti] / n_tot).abs() >= abs_obs - 1e-18 {
                    cnt += 1;
                }
            }
            cnt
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
            let mut n_sum = 0.0_f64;
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                s_sum += vals[ix];
                n_sum += n_col[ix];
            }
            s_sum / n_sum.max(1.0)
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

fn eval_linear_contrasts(
    flat: &FlatMacroBlocks,
    n_tot: f64,
    weights_stft: Option<&[f64]>,
    weights_comp: Option<&[f64]>,
    field: u8,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> ScalarReadout {
    let vals: Vec<f64> = (0..flat.b)
        .map(|bi| match field {
            0 => {
                let w = weights_comp.unwrap();
                let row = &flat.gc[bi * COMP_LEN..(bi + 1) * COMP_LEN];
                row.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            1 => flat.pat_cmf[bi],
            2 => {
                let w = weights_stft.unwrap();
                let row = &flat.incoh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                row.iter().zip(w.iter()).map(|(&a, &b)| a * b).sum()
            }
            3 => flat.aatt_asym[bi],
            4 => flat.pat_asym[bi],
            _ => 0.0,
        })
        .collect();
    scalar_rademacher_test(&vals, &flat.n, n_tot, n_perm, n_boot, seed)
}

fn leave_one_out_pcoh_from_flat(flat: &FlatMacroBlocks, g: usize, n_col: &[f64]) -> (f64, Complex64) {
    let n_sum: f64 = n_col.iter().sum();
    let n_sq: f64 = n_col.iter().map(|&n| n * n).sum();
    let denom = (n_sum * n_sum - n_sq).max(1.0);
    let mut sum_z = Complex64::new(0.0, 0.0);
    let mut sum_norm = 0.0_f64;
    for bi in 0..flat.b {
        let z = flat.z_coh[bi * STFT_LEN + g];
        sum_z += z;
        sum_norm += z.norm_sqr();
    }
    ((sum_z.norm_sqr() - sum_norm) / denom, sum_z)
}

fn eval_pcoh_contrast(
    flat: &FlatMacroBlocks,
    core_mask: &[bool],
    flank_mask: &[bool],
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> (f64, f64, ScalarReadout) {
    let b = flat.b;
    let n_col = &flat.n;
    let n_sum: f64 = n_col.iter().sum();
    let n_sq: f64 = n_col.iter().map(|&n| n * n).sum();
    let denom = (n_sum * n_sum - n_sq).max(1.0);

    let core_idx: Vec<usize> = core_mask.iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect();
    let flank_idx: Vec<usize> = flank_mask.iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect();
    let n_c = core_idx.len().max(1) as f64;
    let n_f = flank_idx.len().max(1) as f64;

    let mut gf_idx = Vec::with_capacity(core_idx.len() + flank_idx.len());
    let mut w_gf = Vec::with_capacity(core_idx.len() + flank_idx.len());
    for &g in &core_idx {
        gf_idx.push(g);
        w_gf.push(1.0 / n_c);
    }
    for &g in &flank_idx {
        gf_idx.push(g);
        w_gf.push(-1.0 / n_f);
    }
    let m = gf_idx.len();

    // Compact row-major [b * m] slice of only core + flank STFT positions (~81 MB at B=85k)
    let mut z_compact = Vec::with_capacity(b * m);
    let mut sn_gf = vec![0.0_f64; m];
    let mut sz_obs = vec![Complex64::new(0.0, 0.0); m];
    for bi in 0..b {
        let row = &flat.z_coh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
        for (k, &g) in gf_idx.iter().enumerate() {
            let z = row[g];
            z_compact.push(z);
            sz_obs[k] += z;
            sn_gf[k] += z.norm_sqr();
        }
    }
    let mut p_core_mean = 0.0_f64;
    let mut p_flank_mean = 0.0_f64;
    for k in 0..core_idx.len() {
        p_core_mean += ((sz_obs[k].norm_sqr() - sn_gf[k]) / denom) / n_c;
    }
    for k in core_idx.len()..m {
        p_flank_mean += ((sz_obs[k].norm_sqr() - sn_gf[k]) / denom) / n_f;
    }
    let obs_diff = p_core_mean - p_flank_mean;

    // L1-tiled 32-perm Rademacher sign flips (outer bi, inner tile of 32)
    let p_tiles: Vec<usize> = (0..n_perm).step_by(32).collect();
    let ge: usize = p_tiles
        .into_par_iter()
        .map(|p0| {
            let t_cnt = (n_perm - p0).min(32);
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            let mut sz = vec![Complex64::new(0.0, 0.0); t_cnt * m];
            for bi in 0..b {
                let mask = rng.next_u32();
                let row = &z_compact[bi * m..(bi + 1) * m];
                for ti in 0..t_cnt {
                    let s = if ((mask >> ti) & 1) == 1 { 1.0_f64 } else { -1.0_f64 };
                    let dst = &mut sz[ti * m..(ti + 1) * m];
                    for k in 0..m {
                        dst[k] += row[k] * s;
                    }
                }
            }
            let mut cnt = 0usize;
            for ti in 0..t_cnt {
                let src = &sz[ti * m..(ti + 1) * m];
                let mut d = 0.0_f64;
                for k in 0..m {
                    d += w_gf[k] * (src[k].norm_sqr() - sn_gf[k]) / denom;
                }
                if d.abs() >= obs_diff.abs() - 1e-18 {
                    cnt += 1;
                }
            }
            cnt
        })
        .sum();
    let p_two_sided = ((1 + ge) as f64) / ((n_perm + 1) as f64);

    // L1-tiled 16-boot sequential multinomial bootstrap (zero random pointer gathers)
    let w_gf_ref: &[f64] = &w_gf;
    let b_tiles: Vec<usize> = (0..n_boot).step_by(16).collect();
    let mut boots: Vec<f64> = b_tiles
        .into_par_iter()
        .flat_map_iter(|b0| {
            let t_cnt = (n_boot - b0).min(16);
            let mut counts = vec![[0u16; 16]; b];
            let mut bn_sum = [0.0_f64; 16];
            let mut bn_sq = [0.0_f64; 16];
            for ti in 0..t_cnt {
                let bi = b0 + ti;
                let mut rng = ChaCha8Rng::seed_from_u64(
                    seed.wrapping_add(2_000_003)
                        ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
                );
                for _ in 0..b {
                    let ix = rng.gen_range(0..b);
                    counts[ix][ti] += 1;
                    let w_n = n_col[ix];
                    bn_sum[ti] += w_n;
                    bn_sq[ti] += w_n * w_n;
                }
            }
            let mut sz = vec![Complex64::new(0.0, 0.0); t_cnt * m];
            let mut sn = vec![0.0_f64; t_cnt * m];
            for bi in 0..b {
                let c_row = &counts[bi];
                let row = &z_compact[bi * m..(bi + 1) * m];
                for ti in 0..t_cnt {
                    let c = c_row[ti];
                    if c == 0 {
                        continue;
                    }
                    let cf = c as f64;
                    let d_sz = &mut sz[ti * m..(ti + 1) * m];
                    let d_sn = &mut sn[ti * m..(ti + 1) * m];
                    for k in 0..m {
                        let z = row[k];
                        d_sz[k] += z * cf;
                        d_sn[k] += z.norm_sqr() * cf;
                    }
                }
            }
            (0..t_cnt)
                .map(move |ti| {
                    let bdenom = (bn_sum[ti] * bn_sum[ti] - bn_sq[ti]).max(1.0);
                    let r_sz = &sz[ti * m..(ti + 1) * m];
                    let r_sn = &sn[ti * m..(ti + 1) * m];
                    let mut d = 0.0_f64;
                    for k in 0..m {
                        d += w_gf_ref[k] * (r_sz[k].norm_sqr() - r_sn[k]) / bdenom;
                    }
                    d
                })
                .collect::<Vec<f64>>()
        })
        .collect();
    let mean_b = boots.iter().sum::<f64>() / (boots.len().max(1) as f64);
    let sd_b = (boots
        .iter()
        .map(|&v| (v - mean_b) * (v - mean_b))
        .sum::<f64>()
        / ((boots.len().saturating_sub(1)).max(1) as f64))
        .sqrt();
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

fn eval_coh_on_vs_sb(
    flat: &FlatMacroBlocks,
    proj: &StftProjectors,
    core_mask: &[bool],
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> (f64, ScalarReadout) {
    let b = flat.b;
    let n_col = &flat.n;
    let core_idx: Vec<usize> = core_mask.iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect();
    let nc = core_idx.len().max(1);
    let n_cf = nc as f64;
    let n_sum: f64 = n_col.iter().sum();
    let n_sq: f64 = n_col.iter().map(|&n| n * n).sum();
    let denom = (n_sum * n_sum - n_sq).max(1.0);

    // Compact row-major [b * 3 * nc]: channels [F0_norm, SB1, SB2] over core positions
    let m3 = 3 * nc;
    let mut z_compact = Vec::with_capacity(b * m3);
    let mut sn_obs = vec![0.0_f64; m3];
    let mut sz_obs = vec![Complex64::new(0.0, 0.0); m3];
    for bi in 0..b {
        let r0 = &flat.z_coh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
        let r1 = &flat.z_coh_sb[bi * 2 * STFT_LEN..bi * 2 * STFT_LEN + STFT_LEN];
        let r2 = &flat.z_coh_sb[bi * 2 * STFT_LEN + STFT_LEN..(bi + 1) * 2 * STFT_LEN];
        for (k, &g) in core_idx.iter().enumerate() {
            let z = r0[g] * proj.coh_inv_l2[g];
            z_compact.push(z);
            sz_obs[k] += z;
            sn_obs[k] += z.norm_sqr();
        }
        for (k, &g) in core_idx.iter().enumerate() {
            let z = r1[g];
            z_compact.push(z);
            sz_obs[nc + k] += z;
            sn_obs[nc + k] += z.norm_sqr();
        }
        for (k, &g) in core_idx.iter().enumerate() {
            let z = r2[g];
            z_compact.push(z);
            sz_obs[2 * nc + k] += z;
            sn_obs[2 * nc + k] += z.norm_sqr();
        }
    }

    let mut obs_f0 = 0.0_f64;
    let mut obs_sb1 = 0.0_f64;
    let mut obs_sb2 = 0.0_f64;
    for k in 0..nc {
        obs_f0 += (sz_obs[k].norm_sqr() - sn_obs[k]) / denom;
        obs_sb1 += (sz_obs[nc + k].norm_sqr() - sn_obs[nc + k]) / denom;
        obs_sb2 += (sz_obs[2 * nc + k].norm_sqr() - sn_obs[2 * nc + k]) / denom;
    }
    obs_f0 /= n_cf;
    let obs_sb = 0.5 * (obs_sb1 + obs_sb2) / n_cf;
    let obs_diff = obs_f0 - obs_sb;
    let ratio = if obs_sb.abs() > 1e-12 { obs_f0 / obs_sb.abs() } else { 0.0 };

    let p_tiles: Vec<usize> = (0..n_perm).step_by(32).collect();
    let ge: usize = p_tiles
        .into_par_iter()
        .map(|p0| {
            let t_cnt = (n_perm - p0).min(32);
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            let mut sz = vec![Complex64::new(0.0, 0.0); t_cnt * m3];
            for bi in 0..b {
                let mask = rng.next_u32();
                let row = &z_compact[bi * m3..(bi + 1) * m3];
                for ti in 0..t_cnt {
                    let s = if ((mask >> ti) & 1) == 1 { 1.0_f64 } else { -1.0_f64 };
                    let dst = &mut sz[ti * m3..(ti + 1) * m3];
                    for k in 0..m3 {
                        dst[k] += row[k] * s;
                    }
                }
            }
            let mut cnt = 0usize;
            for ti in 0..t_cnt {
                let src = &sz[ti * m3..(ti + 1) * m3];
                let (mut f0_s, mut s1_s, mut s2_s) = (0.0_f64, 0.0_f64, 0.0_f64);
                for k in 0..nc {
                    f0_s += (src[k].norm_sqr() - sn_obs[k]) / denom;
                    s1_s += (src[nc + k].norm_sqr() - sn_obs[nc + k]) / denom;
                    s2_s += (src[2 * nc + k].norm_sqr() - sn_obs[2 * nc + k]) / denom;
                }
                let d = (f0_s - 0.5 * (s1_s + s2_s)) / n_cf;
                if d.abs() >= obs_diff.abs() - 1e-18 {
                    cnt += 1;
                }
            }
            cnt
        })
        .sum();
    let p_two_sided = ((1 + ge) as f64) / ((n_perm + 1) as f64);

    let b_tiles: Vec<usize> = (0..n_boot).step_by(16).collect();
    let mut boots: Vec<f64> = b_tiles
        .into_par_iter()
        .flat_map_iter(|b0| {
            let t_cnt = (n_boot - b0).min(16);
            let mut counts = vec![[0u16; 16]; b];
            let mut bn_sum = [0.0_f64; 16];
            let mut bn_sq = [0.0_f64; 16];
            for ti in 0..t_cnt {
                let bi = b0 + ti;
                let mut rng = ChaCha8Rng::seed_from_u64(
                    seed.wrapping_add(2_500_003)
                        ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
                );
                for _ in 0..b {
                    let ix = rng.gen_range(0..b);
                    counts[ix][ti] += 1;
                    let w_n = n_col[ix];
                    bn_sum[ti] += w_n;
                    bn_sq[ti] += w_n * w_n;
                }
            }
            let mut sz = vec![Complex64::new(0.0, 0.0); t_cnt * m3];
            let mut sn = vec![0.0_f64; t_cnt * m3];
            for bi in 0..b {
                let c_row = &counts[bi];
                let row = &z_compact[bi * m3..(bi + 1) * m3];
                for ti in 0..t_cnt {
                    let c = c_row[ti];
                    if c == 0 {
                        continue;
                    }
                    let cf = c as f64;
                    let d_sz = &mut sz[ti * m3..(ti + 1) * m3];
                    let d_sn = &mut sn[ti * m3..(ti + 1) * m3];
                    for k in 0..m3 {
                        let z = row[k];
                        d_sz[k] += z * cf;
                        d_sn[k] += z.norm_sqr() * cf;
                    }
                }
            }
            (0..t_cnt)
                .map(move |ti| {
                    let bdenom = (bn_sum[ti] * bn_sum[ti] - bn_sq[ti]).max(1.0);
                    let r_sz = &sz[ti * m3..(ti + 1) * m3];
                    let r_sn = &sn[ti * m3..(ti + 1) * m3];
                    let (mut f0_s, mut s1_s, mut s2_s) = (0.0_f64, 0.0_f64, 0.0_f64);
                    for k in 0..nc {
                        f0_s += (r_sz[k].norm_sqr() - r_sn[k]) / bdenom;
                        s1_s += (r_sz[nc + k].norm_sqr() - r_sn[nc + k]) / bdenom;
                        s2_s += (r_sz[2 * nc + k].norm_sqr() - r_sn[2 * nc + k]) / bdenom;
                    }
                    (f0_s - 0.5 * (s1_s + s2_s)) / n_cf
                })
                .collect::<Vec<f64>>()
        })
        .collect();
    let mb = boots.iter().sum::<f64>() / (boots.len().max(1) as f64);
    let sd_b = (boots
        .iter()
        .map(|&v| (v - mb) * (v - mb))
        .sum::<f64>()
        / ((boots.len().saturating_sub(1)).max(1) as f64))
        .sqrt();
    boots.sort_by(|a, c| a.total_cmp(c));
    let ci95 = [percentile_linear(&boots, 2.5), percentile_linear(&boots, 97.5)];
    let ro = ScalarReadout {
        estimate: obs_diff,
        se: sd_b,
        z_score: obs_diff / sd_b.max(1e-24),
        p_two_sided,
        ci95,
    };
    (ratio, ro)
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

#[inline(always)]
fn finalize_streaming_pearson(cnt: f64, sx: f64, sy: f64, sxx: f64, syy: f64, sxy: f64) -> f64 {
    if cnt < 3.0 {
        return 0.0;
    }
    let num = cnt * sxy - sx * sy;
    let da = cnt * sxx - sx * sx;
    let db = cnt * syy - sy * sy;
    if da <= 1e-24 || db <= 1e-24 {
        0.0
    } else {
        num / (da * db).sqrt()
    }
}

fn best_shift_comp(obs: &[f64], tmpl: &[f64], mask_r: i32) -> (f64, f64) {
    let mut best_d = 0.0_f64;
    let mut best_r = f64::NEG_INFINITY;
    for d in -175i32..=175i32 {
        let (mut cnt, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for x in -180i32..=180i32 {
            if x.abs() <= mask_r {
                continue;
            }
            let tx = x - d;
            if (-200..=200).contains(&tx) {
                let u = obs[(x + 200) as usize];
                let v = tmpl[(tx + 200) as usize];
                cnt += 1.0;
                sx += u;
                sy += v;
                sxx += u * u;
                syy += v * v;
                sxy += u * v;
            }
        }
        let r = finalize_streaming_pearson(cnt, sx, sy, sxx, syy, sxy);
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
        let (mut cnt, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for x in (-180i32..=180i32).step_by(STFT_STEP) {
            if x.abs() <= mask_r {
                continue;
            }
            let tx = x - d;
            if (-200..=200).contains(&tx) {
                let u = obs[((x + 200) / 5) as usize];
                let v = tmpl[((tx + 200) / 5) as usize];
                cnt += 1.0;
                sx += u;
                sy += v;
                sxx += u * u;
                syy += v * v;
                sxy += u * v;
            }
        }
        let r = finalize_streaming_pearson(cnt, sx, sy, sxx, syy, sxy);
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
        let (mut cnt, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for x in -170i32..=170i32 {
            if x.abs() <= mask_r {
                continue;
            }
            let x_l = x + s;
            let x_r = x - s;
            if (-200..=200).contains(&x_l) && (-200..=200).contains(&x_r) {
                let u = obs[(x + 200) as usize];
                let v = 0.5 * (tmpl[(x_l + 200) as usize] + tmpl[(x_r + 200) as usize]);
                cnt += 1.0;
                sx += u;
                sy += v;
                sxx += u * u;
                syy += v * v;
                sxy += u * v;
            }
        }
        let r = finalize_streaming_pearson(cnt, sx, sy, sxx, syy, sxy);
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
        let (mut cnt, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for x in (-170i32..=170i32).step_by(STFT_STEP) {
            if x.abs() <= mask_r {
                continue;
            }
            let x_l = x + s;
            let x_r = x - s;
            if (-200..=200).contains(&x_l) && (-200..=200).contains(&x_r) {
                let u = obs[((x + 200) / 5) as usize];
                let v = 0.5 * (tmpl[((x_l + 200) / 5) as usize] + tmpl[((x_r + 200) / 5) as usize]);
                cnt += 1.0;
                sx += u;
                sy += v;
                sxx += u * u;
                syy += v * v;
                sxy += u * v;
            }
        }
        let r = finalize_streaming_pearson(cnt, sx, sy, sxx, syy, sxy);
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

    fn scan_to_macroblocks(
        &self,
        events_by_c: &BTreeMap<String, Vec<i64>>,
        strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
        cfg: &TranslationalConfig,
        full_scan: bool,
    ) -> (
        usize,
        usize,
        usize,
        usize,
        usize,
        f64,
        FlatMacroBlocks,
        [f64; COMP_LEN],
        [f64; COMP_LEN],
        [Complex64; 7 * N_ON],
        [f64; 7 * N_ON],
        StftProjectors,
    ) {
        assert!(cfg.k_twins >= 1, "k_twins must be >= 1");
        assert!(cfg.d_min >= 1 && cfg.d_max >= cfg.d_min, "invalid band");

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

        let proj = StftProjectors::build(cfg.mask_radius);
        if thinned_ev.is_empty() {
            return (
                n_in,
                n_valid,
                n_thinned,
                0,
                0,
                0.0,
                FlatMacroBlocks::from_sorted_rows(Vec::new(), full_scan),
                [0.0_f64; COMP_LEN],
                [0.0_f64; COMP_LEN],
                [Complex64::new(0.0, 0.0); 7 * N_ON],
                [0.0_f64; 7 * N_ON],
                proj,
            );
        }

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

        struct ChromMatched {
            mt: crate::matching::MatchedTwinsWeighted,
            strands: Vec<i8>,
            tw_starts: Vec<usize>,
            tw_ends: Vec<usize>,
        }

        let mut chrom_data: Vec<Option<ChromMatched>> = (0..self.chroms.len()).map(|_| None).collect();
        let mut mb_groups: BTreeMap<i64, Vec<(usize, usize)>> = BTreeMap::new();
        let mut n_matched_pairs = 0usize;
        let mut ke_sum = 0usize;
        let mut n_tot_eff = 0.0_f64;

        for (ci, evs) in by_c.iter().enumerate() {
            if evs.is_empty() {
                continue;
            }
            let k_idx = &self.kmer_idx_by_c[ci];
            let pos_vec: Vec<i64> = evs.iter().map(|&(p, _)| p).collect();
            let mt = k_idx.sample_k_twins_mh(
                &pos_vec,
                cfg.k_twins,
                cfg.d_min,
                cfg.d_max,
                cfg.seed ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)),
            );
            if mt.kept_pos.is_empty() {
                continue;
            }
            let strands: Vec<i8> = mt.kept_indices.iter().map(|&ix| evs[ix].1).collect();
            let mut tw_starts = Vec::with_capacity(mt.kept_pos.len());
            let mut tw_ends = Vec::with_capacity(mt.kept_pos.len());
            let mut cur = 0usize;
            for (ei, &ln) in mt.lens.iter().enumerate() {
                tw_starts.push(cur);
                cur += ln as usize;
                tw_ends.push(cur);
                let p = mt.kept_pos[ei];
                let mb_id = (ci as i64) * 1_000_000 + (p / 100_000);
                mb_groups.entry(mb_id).or_default().push((ci, ei));
                n_matched_pairs += 1;
                ke_sum += ln as usize;
                n_tot_eff += if cfg.use_twins { mt.ev_weight_sum[ei] } else { 1.0 };
            }
            chrom_data[ci] = Some(ChromMatched {
                mt,
                strands,
                tw_starts,
                tw_ends,
            });
        }

        struct ScanFoldAcc {
            rows: Vec<(i64, BlockTmp)>,
            global_poly_at: Box<[f64; COMP_LEN]>,
            global_aa_tt: Box<[f64; COMP_LEN]>,
            twist_z_sum: Box<[Complex64; 7 * N_ON]>,
            twist_norm_sum: Box<[f64; 7 * N_ON]>,
        }

        let mr = cfg.mask_radius;
        let x_comp_i: Vec<i32> = (-200..=200).collect();
        let n_cc_comp = x_comp_i.iter().filter(|&&x| x.abs() > mr && x.abs() <= 65).count().max(1) as f64;
        let n_cf_comp = x_comp_i.iter().filter(|&&x| x.abs() >= 95 && x.abs() <= 195).count().max(1) as f64;
        let n_dn_comp = x_comp_i.iter().filter(|&&x| (20..=180).contains(&x)).count().max(1) as f64;
        let mut w_cmf_lut = [0.0_f64; COMP_LEN];
        let mut w_asym_lut = [0.0_f64; COMP_LEN];
        for (i, &x) in x_comp_i.iter().enumerate() {
            if x.abs() > mr && x.abs() <= 65 {
                w_cmf_lut[i] = 1.0 / n_cc_comp;
            } else if x.abs() >= 95 && x.abs() <= 195 {
                w_cmf_lut[i] = -1.0 / n_cf_comp;
            }
            if (20..=180).contains(&x) {
                w_asym_lut[i] = 1.0 / n_dn_comp;
            } else if (-180..=-20).contains(&x) {
                w_asym_lut[i] = -1.0 / n_dn_comp;
            }
        }

        let mb_jobs: Vec<(i64, Vec<(usize, usize)>)> = mb_groups.into_iter().collect();
        let mut fold_res = mb_jobs
            .into_par_iter()
            .fold(
                || ScanFoldAcc {
                    rows: Vec::new(),
                    global_poly_at: Box::new([0.0_f64; COMP_LEN]),
                    global_aa_tt: Box::new([0.0_f64; COMP_LEN]),
                    twist_z_sum: Box::new([Complex64::new(0.0, 0.0); 7 * N_ON]),
                    twist_norm_sum: Box::new([0.0_f64; 7 * N_ON]),
                },
                |mut fold_acc, (mb_id, items)| {
                    let mut acc_n = 0.0_f64;
                    let mut acc_z_coh = [Complex64::new(0.0, 0.0); STFT_LEN];
                    let mut acc_z_coh_sb = [[Complex64::new(0.0, 0.0); STFT_LEN]; 2];
                    let mut acc_incoh = [0.0_f64; STFT_LEN];
                    let mut acc_gc = [0.0_f64; COMP_LEN];
                    let mut acc_poly_at = [0.0_f64; COMP_LEN];
                    let mut acc_aa_tt = [0.0_f64; COMP_LEN];
                    let mut acc_d_re = [0.0_f64; WIN_LEN - 1];
                    let mut acc_d_im = [0.0_f64; WIN_LEN - 1];

                    for &(ci, ei) in &items {
                        let seq_b = &self.seqb_by_c[ci];
                        let cd = chrom_data[ci].as_ref().unwrap();
                        let p = cd.mt.kept_pos[ei];
                        let s_ev = cd.strands[ei];
                        let ev_w = if cfg.use_twins { cd.mt.ev_weight_sum[ei] } else { 1.0 };
                        acc_n += ev_w;

                        accumulate_window_into_block(
                            seq_b,
                            p,
                            s_ev,
                            &proj,
                            &w12_lr,
                            &w12_li,
                            ev_w,
                            full_scan,
                            &mut acc_z_coh,
                            &mut acc_z_coh_sb,
                            &mut acc_incoh,
                            &mut acc_gc,
                            &mut acc_poly_at,
                            &mut acc_aa_tt,
                            &mut acc_d_re,
                            &mut acc_d_im,
                        );

                        if cfg.use_twins {
                            let st = cd.tw_starts[ei];
                            let en = cd.tw_ends[ei];
                            for (&tw, &w_ij) in cd.mt.flat_twins[st..en].iter().zip(&cd.mt.flat_weights[st..en]) {
                                accumulate_window_into_block(
                                    seq_b,
                                    tw,
                                    s_ev,
                                    &proj,
                                    &w12_lr,
                                    &w12_li,
                                    -w_ij,
                                    full_scan,
                                    &mut acc_z_coh,
                                    &mut acc_z_coh_sb,
                                    &mut acc_incoh,
                                    &mut acc_gc,
                                    &mut acc_poly_at,
                                    &mut acc_aa_tt,
                                    &mut acc_d_re,
                                    &mut acc_d_im,
                                );
                            }
                        }
                    }

                    let mut pat_cmf = 0.0_f64;
                    let mut pat_asym = 0.0_f64;
                    let mut aatt_asym = 0.0_f64;
                    if full_scan {
                        for x in 0..COMP_LEN {
                            let vp = acc_poly_at[x];
                            let va = acc_aa_tt[x];
                            fold_acc.global_poly_at[x] += vp;
                            fold_acc.global_aa_tt[x] += va;
                            pat_cmf += vp * w_cmf_lut[x];
                            pat_asym += vp * w_asym_lut[x];
                            aatt_asym += va * w_asym_lut[x];
                        }
                        // Project z_twist ONCE per macroblock by linearity & reduce directly
                        for ai in 0..7 {
                            let (ref r1, ref r2) = proj.twist_ranges[ai];
                            let sp = proj.twist_split[ai];
                            for fi in 0..N_ON {
                                let mut z = Complex64::new(0.0, 0.0);
                                if !r1.is_empty() {
                                    dot_complex_slice(
                                        &acc_d_re[r1.clone()],
                                        &acc_d_im[r1.clone()],
                                        &proj.twist_re[ai][fi][..sp],
                                        &proj.twist_im[ai][fi][..sp],
                                        &mut z,
                                    );
                                }
                                if !r2.is_empty() {
                                    dot_complex_slice(
                                        &acc_d_re[r2.clone()],
                                        &acc_d_im[r2.clone()],
                                        &proj.twist_re[ai][fi][sp..],
                                        &proj.twist_im[ai][fi][sp..],
                                        &mut z,
                                    );
                                }
                                let idx_t = ai * N_ON + fi;
                                fold_acc.twist_z_sum[idx_t] += z;
                                fold_acc.twist_norm_sum[idx_t] += z.norm_sqr();
                            }
                        }
                    }

                    fold_acc.rows.push((
                        mb_id,
                        BlockTmp {
                            n: acc_n,
                            z_coh: acc_z_coh,
                            z_coh_sb: acc_z_coh_sb,
                            incoh: acc_incoh,
                            gc: acc_gc,
                            pat_cmf,
                            pat_asym,
                            aatt_asym,
                        },
                    ));
                    fold_acc
                },
            )
            .reduce(
                || ScanFoldAcc {
                    rows: Vec::new(),
                    global_poly_at: Box::new([0.0_f64; COMP_LEN]),
                    global_aa_tt: Box::new([0.0_f64; COMP_LEN]),
                    twist_z_sum: Box::new([Complex64::new(0.0, 0.0); 7 * N_ON]),
                    twist_norm_sum: Box::new([0.0_f64; 7 * N_ON]),
                },
                |mut a, b| {
                    a.rows.extend(b.rows);
                    for x in 0..COMP_LEN {
                        a.global_poly_at[x] += b.global_poly_at[x];
                        a.global_aa_tt[x] += b.global_aa_tt[x];
                    }
                    for k in 0..(7 * N_ON) {
                        a.twist_z_sum[k] += b.twist_z_sum[k];
                        a.twist_norm_sum[k] += b.twist_norm_sum[k];
                    }
                    a
                },
            );

        fold_res.rows.sort_unstable_by_key(|row| row.0);

        (
            n_in,
            n_valid,
            n_thinned,
            n_matched_pairs,
            ke_sum,
            n_tot_eff,
            FlatMacroBlocks::from_sorted_rows(fold_res.rows, full_scan),
            *fold_res.global_poly_at,
            *fold_res.global_aa_tt,
            *fold_res.twist_z_sum,
            *fold_res.twist_norm_sum,
            proj,
        )
    }

    pub fn scan(
        &self,
        events_by_c: &BTreeMap<String, Vec<i64>>,
        strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
        template: Option<&TranslationalTemplate>,
        cfg: &TranslationalConfig,
    ) -> TranslationalScanResult {
        let x_comp: Vec<i32> = (-200..=200).collect();
        let x_stft: Vec<i32> = (-200..=200).step_by(STFT_STEP).collect();
        let (
            n_in,
            n_valid,
            n_thinned,
            n_matched_pairs,
            ke_sum,
            n_tot,
            flat,
            mut delta_poly_at_arr,
            mut delta_aa_minus_tt_arr,
            twist_z_sum,
            twist_norm_sum,
            proj,
        ) = self.scan_to_macroblocks(events_by_c, strands_by_c, cfg, true);
        let b = flat.b;
        if b < 10 || n_matched_pairs < 50 || n_tot <= 1.0 {
            return empty_result(n_in, n_valid, n_thinned, x_comp, x_stft, &format!("Too few matched pairs/clusters (n={n_matched_pairs}, B={b})."));
        }

        let n_col = &flat.n;
        let k_eff_mean = (ke_sum as f64) / (n_matched_pairs as f64);

        let mut delta_gc = vec![0.0_f64; COMP_LEN];
        let mut delta_p_incoh = vec![0.0_f64; STFT_LEN];
        for bi in 0..b {
            let rg = &flat.gc[bi * COMP_LEN..(bi + 1) * COMP_LEN];
            let ri = &flat.incoh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
            for x in 0..COMP_LEN {
                delta_gc[x] += rg[x];
            }
            for g in 0..STFT_LEN {
                delta_p_incoh[g] += ri[g];
            }
        }
        for v in &mut delta_gc { *v /= n_tot; }
        for v in &mut delta_poly_at_arr { *v /= n_tot; }
        for v in &mut delta_aa_minus_tt_arr { *v /= n_tot; }
        for v in &mut delta_p_incoh { *v /= n_tot; }
        let delta_poly_at = delta_poly_at_arr.to_vec();
        let delta_aa_minus_tt = delta_aa_minus_tt_arr.to_vec();

        let delta_gc_smooth15 = boxcar_smooth(&delta_gc, 7);
        let delta_poly_at_smooth15 = boxcar_smooth(&delta_poly_at, 7);
        let delta_aa_minus_tt_smooth15 = boxcar_smooth(&delta_aa_minus_tt, 7);

        let mut p_coh = vec![0.0_f64; STFT_LEN];
        let mut coh_amp = vec![0.0_f64; STFT_LEN];
        let mut coh_phi_deg = vec![0.0_f64; STFT_LEN];
        for g in 0..STFT_LEN {
            let (pc, z_sum) = leave_one_out_pcoh_from_flat(&flat, g, n_col);
            p_coh[g] = pc;
            let z_bar = z_sum / n_tot;
            coh_amp[g] = z_bar.norm();
            coh_phi_deg[g] = crate::dsp::wrap_deg(z_bar.arg().to_degrees());
        }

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

        let q1_gc_cmf = eval_linear_contrasts(&flat, n_tot, None, Some(&w_comp_cmf), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 11);
        let q1_pat_cmf = eval_linear_contrasts(&flat, n_tot, None, Some(&w_comp_cmf), 1, cfg.n_perm, cfg.n_boot, cfg.seed + 12);
        let q1_inc_cmf = eval_linear_contrasts(&flat, n_tot, Some(&w_stft_cmf), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 13);
        let (p_coh_core, p_coh_flank, q1_coh_cmf) = eval_pcoh_contrast(&flat, &core_mask_stft, &flank_mask_stft, cfg.n_perm, cfg.n_boot, cfg.seed + 14);
        let (coh_vs_sb_ratio, coh_on_minus_sb_core) = eval_coh_on_vs_sb(&flat, &proj, &core_mask_stft, cfg.n_perm, cfg.n_boot, cfg.seed + 17);
        let q1_gc_core = eval_linear_contrasts(&flat, n_tot, None, Some(&w_comp_core), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 15);
        let q1_inc_core = eval_linear_contrasts(&flat, n_tot, Some(&w_stft_core), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 16);

        let is_rot_core = q1_coh_cmf.p_two_sided <= 0.05
            && q1_coh_cmf.estimate > cfg.q1_pcoh_floor
            && coh_on_minus_sb_core.p_two_sided <= 0.05
            && coh_on_minus_sb_core.estimate > 0.0;
        let q1_call = {
            let is_comp_core = q1_gc_cmf.p_two_sided <= 0.05
                && q1_gc_cmf.estimate > 0.0
                && q1_pat_cmf.p_two_sided <= 0.05
                && q1_pat_cmf.estimate < 0.0;
            let is_linker_nfr = !is_rot_core
                && ((q1_inc_cmf.p_two_sided <= 0.05 && q1_inc_cmf.estimate < 0.0)
                    || (q1_coh_cmf.p_two_sided <= 0.05 && q1_coh_cmf.estimate < -cfg.q1_pcoh_floor)
                    || (q1_gc_cmf.p_two_sided <= 0.05
                        && q1_gc_cmf.estimate < 0.0
                        && q1_pat_cmf.p_two_sided <= 0.05
                        && q1_pat_cmf.estimate > 0.0));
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
        let q2_gc = eval_linear_contrasts(&flat, n_tot, None, Some(&w_comp_asym), 0, cfg.n_perm, cfg.n_boot, cfg.seed + 21);
        let q2_pat = eval_linear_contrasts(&flat, n_tot, None, None, 4, cfg.n_perm, cfg.n_boot, cfg.seed + 22);
        let q2_inc = eval_linear_contrasts(&flat, n_tot, Some(&w_stft_asym), None, 2, cfg.n_perm, cfg.n_boot, cfg.seed + 23);
        let q2_aatt = eval_linear_contrasts(&flat, n_tot, None, None, 3, cfg.n_perm, cfg.n_boot, cfg.seed + 24);
        let pos_side: Vec<f64> = (1..=180).map(|d| delta_aa_minus_tt_smooth15[200 + d]).collect();
        let neg_side_neg: Vec<f64> = (1..=180).map(|d| -delta_aa_minus_tt_smooth15[200 - d]).collect();
        let aa_minus_tt_anti_sym_corr = pearson_corr(&pos_side, &neg_side_neg);

        let (
            d_hat_gc, d_hat_gc_r, d_hat_gc_ci,
            d_hat_inc, d_hat_inc_r, d_hat_inc_ci,
            d_hat_coh, d_hat_coh_r, d_hat_coh_ci,
            d_hat_comp, d_hat_comp_ci,
            s_hat_gc, s_hat_gc_ci, r2_gc_best, r2_gc_s0,
            s_hat_inc, s_hat_inc_ci, r2_inc_best, r2_inc_s0,
        ) = if let Some(t) = template {
            let (dg, rg) = best_shift_comp(&delta_gc, &t.gc_401, mr);
            let (di, ri) = best_shift_stft(&delta_p_incoh, &t.incoh_81, mr);
            let (d_c, rc) = best_shift_stft(&p_coh, &t.coh_81, mr);
            let (sg, r2g, r2g0) = fit_symmetric_shl_comp(&delta_gc, &t.gc_401, mr);
            let (si, r2i, r2i0) = fit_symmetric_shl_stft(&delta_p_incoh, &t.incoh_81, mr);

            let n_b_tmpl = cfg.n_boot.min(200).max(2);
            let b_tiles: Vec<usize> = (0..n_b_tmpl).step_by(16).collect();
            let boot_res: Vec<(f64, f64, f64, f64, f64)> = b_tiles
                .into_par_iter()
                .flat_map_iter(|b0| {
                    let t_cnt = (n_b_tmpl - b0).min(16);
                    let mut counts = vec![[0u16; 16]; b];
                    let mut bn = [0.0_f64; 16];
                    let mut bn_sq = [0.0_f64; 16];
                    for ti in 0..t_cnt {
                        let bidx = b0 + ti;
                        let mut rng = ChaCha8Rng::seed_from_u64(
                            cfg.seed.wrapping_add(3_000_003)
                                ^ ((bidx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                        );
                        for _ in 0..b {
                            let ix = rng.gen_range(0..b);
                            counts[ix][ti] += 1;
                            let w_n = n_col[ix];
                            bn[ti] += w_n;
                            bn_sq[ti] += w_n * w_n;
                        }
                    }
                    let mut bgc = vec![[0.0_f64; COMP_LEN]; 16];
                    let mut binc = vec![[0.0_f64; STFT_LEN]; 16];
                    let mut bzc_sum = vec![[Complex64::new(0.0, 0.0); STFT_LEN]; 16];
                    let mut bzc_sn = vec![[0.0_f64; STFT_LEN]; 16];
                    for bi in 0..b {
                        let c_row = &counts[bi];
                        let row_gc = &flat.gc[bi * COMP_LEN..(bi + 1) * COMP_LEN];
                        let row_inc = &flat.incoh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                        let row_zc = &flat.z_coh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                        for ti in 0..t_cnt {
                            let c = c_row[ti];
                            if c == 0 { continue; }
                            let cf = c as f64;
                            let d_gc = &mut bgc[ti];
                            for x in 0..COMP_LEN { d_gc[x] += row_gc[x] * cf; }
                            let d_inc = &mut binc[ti];
                            let d_zs = &mut bzc_sum[ti];
                            let d_zn = &mut bzc_sn[ti];
                            for g in 0..STFT_LEN {
                                d_inc[g] += row_inc[g] * cf;
                                let z = row_zc[g];
                                d_zs[g] += z * cf;
                                d_zn[g] += z.norm_sqr() * cf;
                            }
                        }
                    }
                    (0..t_cnt)
                        .map(move |ti| {
                            let inv_n = 1.0 / bn[ti].max(1.0);
                            for x in 0..COMP_LEN { bgc[ti][x] *= inv_n; }
                            for g in 0..STFT_LEN { binc[ti][g] *= inv_n; }
                            let bdenom = (bn[ti] * bn[ti] - bn_sq[ti]).max(1.0);
                            let mut bpcoh = [0.0_f64; STFT_LEN];
                            for g in 0..STFT_LEN {
                                bpcoh[g] = (bzc_sum[ti][g].norm_sqr() - bzc_sn[ti][g]) / bdenom;
                            }
                            let (bg_d, _) = best_shift_comp(&bgc[ti], &t.gc_401, mr);
                            let (bi_d, _) = best_shift_stft(&binc[ti], &t.incoh_81, mr);
                            let (bh_d, _) = best_shift_stft(&bpcoh, &t.coh_81, mr);
                            let (bsg, _, _) = fit_symmetric_shl_comp(&bgc[ti], &t.gc_401, mr);
                            let (bsi, _, _) = fit_symmetric_shl_stft(&binc[ti], &t.incoh_81, mr);
                            (bg_d, bi_d, bh_d, bsg, bsi)
                        })
                        .collect::<Vec<(f64, f64, f64, f64, f64)>>()
                })
                .collect();

            let mut bs_g: Vec<f64> = boot_res.iter().map(|x| x.0).collect();
            let mut bs_i: Vec<f64> = boot_res.iter().map(|x| x.1).collect();
            let mut bs_h: Vec<f64> = boot_res.iter().map(|x| x.2).collect();
            let mut bs_c: Vec<f64> = boot_res.iter().map(|x| 0.5 * (x.1 + x.2)).collect();
            let mut vs_g: Vec<f64> = boot_res.iter().map(|x| x.3).collect();
            let mut vs_i: Vec<f64> = boot_res.iter().map(|x| x.4).collect();
            bs_g.sort_by(|a, b| a.total_cmp(b));
            bs_i.sort_by(|a, b| a.total_cmp(b));
            bs_h.sort_by(|a, b| a.total_cmp(b));
            bs_c.sort_by(|a, b| a.total_cmp(b));
            vs_g.sort_by(|a, b| a.total_cmp(b));
            vs_i.sort_by(|a, b| a.total_cmp(b));
            let dc = 0.5 * (d_c + di);
            (
                Some(dg), Some(rg), Some([percentile_linear(&bs_g, 2.5), percentile_linear(&bs_g, 97.5)]),
                Some(di), Some(ri), Some([percentile_linear(&bs_i, 2.5), percentile_linear(&bs_i, 97.5)]),
                Some(d_c), Some(rc), Some([percentile_linear(&bs_h, 2.5), percentile_linear(&bs_h, 97.5)]),
                Some(dc), Some([percentile_linear(&bs_c, 2.5), percentile_linear(&bs_c, 97.5)]),
                Some(sg), Some([percentile_linear(&vs_g, 2.5), percentile_linear(&vs_g, 97.5)]), Some(r2g), Some(r2g0),
                Some(si), Some([percentile_linear(&vs_i, 2.5), percentile_linear(&vs_i, 97.5)]), Some(r2i), Some(r2i0),
            )
        } else {
            (None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None)
        };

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

        let is_rot_morph = is_rot_core;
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

        let q4_raw_fit_pass = {
            let gc_ok = r2_gc_best.zip(s_hat_gc_ci).map(|(r2, ci)| {
                r2 >= cfg.q4_r2_min && ci[1] < cfg.q4_max_s_upper_bp && (ci[1] - ci[0]) <= cfg.q4_max_ci_width_bp
            }).unwrap_or(false);
            let inc_ok = r2_inc_best.zip(s_hat_inc_ci).map(|(r2, ci)| {
                r2 >= cfg.q4_r2_min && ci[1] < cfg.q4_max_s_upper_bp && (ci[1] - ci[0]) <= cfg.q4_max_ci_width_bp
            }).unwrap_or(false);
            gc_ok || inc_ok
        };
        let q4_verdict = if is_rot_core && q4_raw_fit_pass {
            "IDENTIFIABLE_SHL"
        } else {
            "NON_IDENTIFIABLE_JITTER_OR_FLAT"
        }.to_string();

    let ons = on_freqs();
    let mut twist_p_star_bp = Vec::with_capacity(7);
    for ai in 0..7 {
        let mut best_fi = 0;
        let mut best_p = f64::NEG_INFINITY;
        for fi in 0..N_ON {
            let idx_t = ai * N_ON + fi;
            let sz = twist_z_sum[idx_t];
            let sn = twist_norm_sum[idx_t];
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
            coh_on_minus_sb_core,
            coh_vs_sb_ratio,
            delta_gc_core_mean: q1_gc_core,
            delta_incoh_core_mean: q1_inc_core,
            call: q1_call,
        },
        q2: {
            let w_gc = d_hat_gc_ci.map(|c| c[1] - c[0]);
            let w_inc = d_hat_inc_ci.map(|c| c[1] - c[0]);
            let w_coh = d_hat_coh_ci.map(|c| c[1] - c[0]);
            let id_inc = w_inc.zip(d_hat_inc).map(|(w, d)| w <= cfg.q2_max_ci_width_bp && d.abs() < 170.0).unwrap_or(false);
            let id_coh = w_coh.zip(d_hat_coh).map(|(w, d)| w <= cfg.q2_max_ci_width_bp && d.abs() < 170.0).unwrap_or(false);
            let id_gc = w_gc.zip(d_hat_gc).map(|(w, d)| w <= cfg.q2_max_ci_width_bp && d.abs() < 170.0).unwrap_or(false);
            Q2Readout {
                asym_gc_down_minus_up: q2_gc,
                asym_poly_at_down_minus_up: q2_pat,
                asym_incoh_down_minus_up: q2_inc,
                asym_aa_minus_tt_down_minus_up: q2_aatt,
                aa_minus_tt_anti_sym_corr,
                d_hat_gc_bp: d_hat_gc,
                d_hat_gc_r: d_hat_gc_r,
                d_hat_gc_ci95_bp: d_hat_gc_ci,
                d_hat_gc_ci_width_bp: w_gc,
                d_hat_incoh_bp: d_hat_inc,
                d_hat_incoh_r: d_hat_inc_r,
                d_hat_incoh_ci95_bp: d_hat_inc_ci,
                d_hat_incoh_ci_width_bp: w_inc,
                d_hat_coh_bp: d_hat_coh,
                d_hat_coh_r: d_hat_coh_r,
                d_hat_coh_ci95_bp: d_hat_coh_ci,
                d_hat_coh_ci_width_bp: w_coh,
                d_hat_composite_bp: d_hat_comp,
                d_hat_composite_ci95_bp: d_hat_comp_ci,
                q2_identifiable_gc: id_gc,
                q2_identifiable_incoh: id_inc,
                q2_identifiable_coh: id_coh,
                q2_identifiable: id_inc || id_coh || id_gc,
            }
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
            q4_raw_fit_pass,
            q4_verdict,
            twist_p_star_bp,
            twist_center_vs_outer_bp,
        },
        warning: None,
    }
    }

    pub fn compare_pair(
        &self,
        events_a: &BTreeMap<String, Vec<i64>>,
        strands_a: Option<&BTreeMap<String, Vec<i8>>>,
        events_b: &BTreeMap<String, Vec<i64>>,
        strands_b: Option<&BTreeMap<String, Vec<i8>>>,
        template: Option<&TranslationalTemplate>,
        cfg: &TranslationalConfig,
    ) -> TranslationalPairComparison {
        let (_ina, _va, _ta, na, _kea, nt_a, flat_a, _, _, _, _, _pa) = self.scan_to_macroblocks(events_a, strands_a, cfg, false);
        let (_inb, _vb, _tb, nb, _keb, nt_b, flat_b, _, _, _, _, _pb) = self.scan_to_macroblocks(events_b, strands_b, cfg, false);
        let ba = flat_a.b;
        let bb = flat_b.b;
        if ba < 10 || bb < 10 || na < 50 || nb < 50 || nt_a <= 1.0 || nt_b <= 1.0 {
            return TranslationalPairComparison {
                n_matched_a: na,
                n_matched_b: nb,
                n_blocks_a: ba,
                n_blocks_b: bb,
                p_coh_cmf_diff: zero_scalar(),
                delta_incoh_cmf_diff: zero_scalar(),
                delta_gc_cmf_diff: zero_scalar(),
                s_hat_gc_diff: None,
                s_hat_incoh_diff: None,
                warning: Some(format!("Insufficient blocks/events for pair comparison (nA={na}, BA={ba}, nB={nb}, BB={bb}).")),
            };
        }

        let x_comp: Vec<i32> = (-200..=200).collect();
        let x_stft: Vec<i32> = (-200..=200).step_by(STFT_STEP).collect();
        let mr = cfg.mask_radius;
        let stft_core_lo = mr.max(10);
        let core_stft: Vec<usize> = x_stft.iter().enumerate().filter(|&(_, &x)| x.abs() > stft_core_lo && x.abs() <= 65).map(|(i, _)| i).collect();
        let flank_stft: Vec<usize> = x_stft.iter().enumerate().filter(|&(_, &x)| x.abs() >= 105 && x.abs() <= 195).map(|(i, _)| i).collect();
        let core_comp: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() > mr && x.abs() <= 65).map(|(i, _)| i).collect();
        let flank_comp: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() >= 95 && x.abs() <= 195).map(|(i, _)| i).collect();
        let inv_sc = 1.0 / (core_stft.len().max(1) as f64);
        let inv_sf = 1.0 / (flank_stft.len().max(1) as f64);
        let inv_cc = 1.0 / (core_comp.len().max(1) as f64);
        let inv_cf = 1.0 / (flank_comp.len().max(1) as f64);

        let mut aligned: Vec<(Option<usize>, Option<usize>)> = Vec::with_capacity(ba + bb);
        let (mut ia, mut ib) = (0usize, 0usize);
        while ia < ba && ib < bb {
            let ida = flat_a.mb_ids[ia];
            let idb = flat_b.mb_ids[ib];
            if ida == idb {
                aligned.push((Some(ia), Some(ib)));
                ia += 1;
                ib += 1;
            } else if ida < idb {
                aligned.push((Some(ia), None));
                ia += 1;
            } else {
                aligned.push((None, Some(ib)));
                ib += 1;
            }
        }
        while ia < ba { aligned.push((Some(ia), None)); ia += 1; }
        while ib < bb { aligned.push((None, Some(ib))); ib += 1; }
        let u_cnt = aligned.len();

        let extract_block_scalars = |flat: &FlatMacroBlocks| -> (Vec<f64>, Vec<f64>) {
            let mut inc_v = Vec::with_capacity(flat.b);
            let mut gc_v = Vec::with_capacity(flat.b);
            for bi in 0..flat.b {
                let r_inc = &flat.incoh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                let r_gc = &flat.gc[bi * COMP_LEN..(bi + 1) * COMP_LEN];
                let ic = core_stft.iter().map(|&i| r_inc[i]).sum::<f64>() * inv_sc;
                let i_f = flank_stft.iter().map(|&i| r_inc[i]).sum::<f64>() * inv_sf;
                let gc_c = core_comp.iter().map(|&i| r_gc[i]).sum::<f64>() * inv_cc;
                let gc_f = flank_comp.iter().map(|&i| r_gc[i]).sum::<f64>() * inv_cf;
                inc_v.push(ic - i_f);
                gc_v.push(gc_c - gc_f);
            }
            (inc_v, gc_v)
        };
        let (inc_a, gc_a) = extract_block_scalars(&flat_a);
        let (inc_b, gc_b) = extract_block_scalars(&flat_b);

        let est_inc_a = inc_a.iter().sum::<f64>() / nt_a;
        let est_inc_b = inc_b.iter().sum::<f64>() / nt_b;
        let obs_inc_diff = est_inc_a - est_inc_b;

        let est_gc_a = gc_a.iter().sum::<f64>() / nt_a;
        let est_gc_b = gc_b.iter().sum::<f64>() / nt_b;
        let obs_gc_diff = est_gc_a - est_gc_b;

        let mut gf_idx = Vec::with_capacity(core_stft.len() + flank_stft.len());
        let mut w_gf = Vec::with_capacity(core_stft.len() + flank_stft.len());
        for &g in &core_stft { gf_idx.push(g); w_gf.push(inv_sc); }
        for &g in &flank_stft { gf_idx.push(g); w_gf.push(-inv_sf); }
        let m_gf = gf_idx.len();

        let pcoh_theta_and_psi = |flat: &FlatMacroBlocks, nt: f64| -> (f64, Vec<f64>, Vec<Complex64>) {
            let b_loc = flat.b;
            let nsq: f64 = flat.n.iter().map(|&n| n * n).sum();
            let den = (nt * nt - nsq).max(1.0);
            let mut z_compact = Vec::with_capacity(b_loc * m_gf);
            let mut z_tot = vec![Complex64::new(0.0, 0.0); m_gf];
            let mut sn_tot = vec![0.0_f64; m_gf];
            for bi in 0..b_loc {
                let row = &flat.z_coh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                for (k, &g) in gf_idx.iter().enumerate() {
                    let z = row[g];
                    z_compact.push(z);
                    z_tot[k] += z;
                    sn_tot[k] += z.norm_sqr();
                }
            }
            let mut theta = 0.0_f64;
            for k in 0..m_gf {
                theta += w_gf[k] * (z_tot[k].norm_sqr() - sn_tot[k]) / den;
            }
            let mut psi = vec![0.0_f64; b_loc];
            for bi in 0..b_loc {
                let ni = flat.n[bi];
                let row = &z_compact[bi * m_gf..(bi + 1) * m_gf];
                let mut lin = 0.0_f64;
                for k in 0..m_gf {
                    let zo = z_tot[k] - row[k];
                    lin += w_gf[k] * 2.0 * (row[k] * zo.conj()).re;
                }
                psi[bi] = (lin - 2.0 * ni * (nt - ni) * theta) / den;
            }
            (theta, psi, z_compact)
        };

        let (theta_pcoh_a, psi_a, zc_a) = pcoh_theta_and_psi(&flat_a, nt_a);
        let (theta_pcoh_b, psi_b, zc_b) = pcoh_theta_and_psi(&flat_b, nt_b);
        let obs_pcoh_diff = theta_pcoh_a - theta_pcoh_b;

        let mut d_pcoh_u = vec![0.0_f64; u_cnt];
        let mut d_inc_u = vec![0.0_f64; u_cnt];
        let mut d_gc_u = vec![0.0_f64; u_cnt];
        for (u, &(ao, bo)) in aligned.iter().enumerate() {
            let (pa, ia_r, gca_r) = if let Some(ia) = ao {
                let na_i = flat_a.n[ia];
                (psi_a[ia], (inc_a[ia] - na_i * est_inc_a) / nt_a, (gc_a[ia] - na_i * est_gc_a) / nt_a)
            } else { (0.0, 0.0, 0.0) };
            let (pb, ib_r, gcb_r) = if let Some(ib) = bo {
                let nb_i = flat_b.n[ib];
                (psi_b[ib], (inc_b[ib] - nb_i * est_inc_b) / nt_b, (gc_b[ib] - nb_i * est_gc_b) / nt_b)
            } else { (0.0, 0.0, 0.0) };
            d_pcoh_u[u] = pa - pb;
            d_inc_u[u] = ia_r - ib_r;
            d_gc_u[u] = gca_r - gcb_r;
        }

        let se_pcoh = d_pcoh_u.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();
        let se_inc = d_inc_u.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();
        let se_gc = d_gc_u.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();

        let n_p = cfg.n_perm.max(1);
        let p_tiles: Vec<usize> = (0..n_p).step_by(64).collect();
        let (ge_pcoh, ge_inc, ge_gc) = p_tiles
            .into_par_iter()
            .map(|p0| {
                let t_cnt = (n_p - p0).min(64);
                let mut rng = ChaCha8Rng::seed_from_u64(
                    cfg.seed.wrapping_add(7_000_003)
                        ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                let mut s_p = [0.0_f64; 64];
                let mut s_i = [0.0_f64; 64];
                let mut s_g = [0.0_f64; 64];
                for u in 0..u_cnt {
                    let mask = rng.next_u64();
                    let vp = d_pcoh_u[u];
                    let vi = d_inc_u[u];
                    let vg = d_gc_u[u];
                    for ti in 0..t_cnt {
                        let s = if ((mask >> ti) & 1) == 1 { 1.0_f64 } else { -1.0_f64 };
                        s_p[ti] += vp * s;
                        s_i[ti] += vi * s;
                        s_g[ti] += vg * s;
                    }
                }
                let (mut cp, mut ci, mut cg) = (0usize, 0usize, 0usize);
                for ti in 0..t_cnt {
                    if s_p[ti].abs() >= obs_pcoh_diff.abs() - 1e-18 { cp += 1; }
                    if s_i[ti].abs() >= obs_inc_diff.abs() - 1e-18 { ci += 1; }
                    if s_g[ti].abs() >= obs_gc_diff.abs() - 1e-18 { cg += 1; }
                }
                (cp, ci, cg)
            })
            .reduce(|| (0, 0, 0), |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2));

        let n_b = cfg.n_boot.max(2);
        let w_gf_ref: &[f64] = &w_gf;
        let b_tiles: Vec<usize> = (0..n_b).step_by(16).collect();
        let boot_triples: Vec<(f64, f64, f64)> = b_tiles
            .par_iter()
            .copied()
            .flat_map_iter(|b0| {
                let t_cnt = (n_b - b0).min(16);
                let mut counts = vec![[0u16; 16]; u_cnt];
                for ti in 0..t_cnt {
                    let bi = b0 + ti;
                    let mut rng = ChaCha8Rng::seed_from_u64(
                        cfg.seed.wrapping_add(8_000_003)
                            ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
                    );
                    for _ in 0..u_cnt {
                        let ix = rng.gen_range(0..u_cnt);
                        counts[ix][ti] += 1;
                    }
                }
                let mut na_s = [0.0_f64; 16];
                let mut na_sq = [0.0_f64; 16];
                let mut nb_s = [0.0_f64; 16];
                let mut nb_sq = [0.0_f64; 16];
                let mut ia_s = [0.0_f64; 16];
                let mut ib_s = [0.0_f64; 16];
                let mut gca_s = [0.0_f64; 16];
                let mut gcb_s = [0.0_f64; 16];
                let mut sza = vec![Complex64::new(0.0, 0.0); t_cnt * m_gf];
                let mut sna = vec![0.0_f64; t_cnt * m_gf];
                let mut szb = vec![Complex64::new(0.0, 0.0); t_cnt * m_gf];
                let mut snb = vec![0.0_f64; t_cnt * m_gf];
                for u in 0..u_cnt {
                    let (ao, bo) = aligned[u];
                    let c_row = &counts[u];
                    for ti in 0..t_cnt {
                        let c = c_row[ti];
                        if c == 0 { continue; }
                        let cf = c as f64;
                        if let Some(ia) = ao {
                            let wa = flat_a.n[ia];
                            na_s[ti] += wa * cf;
                            na_sq[ti] += wa * wa * cf;
                            ia_s[ti] += inc_a[ia] * cf;
                            gca_s[ti] += gc_a[ia] * cf;
                            let r = &zc_a[ia * m_gf..(ia + 1) * m_gf];
                            let dsz = &mut sza[ti * m_gf..(ti + 1) * m_gf];
                            let dsn = &mut sna[ti * m_gf..(ti + 1) * m_gf];
                            for k in 0..m_gf { dsz[k] += r[k] * cf; dsn[k] += r[k].norm_sqr() * cf; }
                        }
                        if let Some(ib) = bo {
                            let wb = flat_b.n[ib];
                            nb_s[ti] += wb * cf;
                            nb_sq[ti] += wb * wb * cf;
                            ib_s[ti] += inc_b[ib] * cf;
                            gcb_s[ti] += gc_b[ib] * cf;
                            let r = &zc_b[ib * m_gf..(ib + 1) * m_gf];
                            let dsz = &mut szb[ti * m_gf..(ti + 1) * m_gf];
                            let dsn = &mut snb[ti * m_gf..(ti + 1) * m_gf];
                            for k in 0..m_gf { dsz[k] += r[k] * cf; dsn[k] += r[k].norm_sqr() * cf; }
                        }
                    }
                }
                (0..t_cnt)
                    .map(move |ti| {
                        let da = (na_s[ti] * na_s[ti] - na_sq[ti]).max(1.0);
                        let db = (nb_s[ti] * nb_s[ti] - nb_sq[ti]).max(1.0);
                        let mut ta = 0.0_f64;
                        let mut tb = 0.0_f64;
                        for k in 0..m_gf {
                            ta += w_gf_ref[k] * (sza[ti * m_gf + k].norm_sqr() - sna[ti * m_gf + k]) / da;
                            tb += w_gf_ref[k] * (szb[ti * m_gf + k].norm_sqr() - snb[ti * m_gf + k]) / db;
                        }
                        let di = ia_s[ti] / na_s[ti].max(1.0) - ib_s[ti] / nb_s[ti].max(1.0);
                        let dg = gca_s[ti] / na_s[ti].max(1.0) - gcb_s[ti] / nb_s[ti].max(1.0);
                        (ta - tb, di, dg)
                    })
                    .collect::<Vec<(f64, f64, f64)>>()
            })
            .collect();

        let make_ro = |obs: f64, se: f64, ge: usize, mut boots: Vec<f64>| -> ScalarReadout {
            let pv = ((1 + ge) as f64) / ((n_p + 1) as f64);
            boots.sort_by(|a, b| a.total_cmp(b));
            ScalarReadout {
                estimate: obs,
                se,
                z_score: obs / se,
                p_two_sided: pv,
                ci95: [percentile_linear(&boots, 2.5), percentile_linear(&boots, 97.5)],
            }
        };

        let p_coh_cmf_diff = make_ro(obs_pcoh_diff, se_pcoh, ge_pcoh, boot_triples.iter().map(|x| x.0).collect());
        let delta_incoh_cmf_diff = make_ro(obs_inc_diff, se_inc, ge_inc, boot_triples.iter().map(|x| x.1).collect());
        let delta_gc_cmf_diff = make_ro(obs_gc_diff, se_gc, ge_gc, boot_triples.iter().map(|x| x.2).collect());

        let (s_hat_gc_diff, s_hat_incoh_diff) = if let Some(t) = template {
            let eval_shl_full = |flat: &FlatMacroBlocks, nt: f64| -> (f64, f64) {
                let mut bgc = [0.0_f64; COMP_LEN];
                let mut binc = [0.0_f64; STFT_LEN];
                for bi in 0..flat.b {
                    let rg = &flat.gc[bi * COMP_LEN..(bi + 1) * COMP_LEN];
                    let ri = &flat.incoh[bi * STFT_LEN..(bi + 1) * STFT_LEN];
                    for x in 0..COMP_LEN { bgc[x] += rg[x]; }
                    for g in 0..STFT_LEN { binc[g] += ri[g]; }
                }
                for v in &mut bgc { *v /= nt; }
                for v in &mut binc { *v /= nt; }
                let (sg, _, _) = fit_symmetric_shl_comp(&bgc, &t.gc_401, mr);
                let (si, _, _) = fit_symmetric_shl_stft(&binc, &t.incoh_81, mr);
                (sg, si)
            };
            let (sga, sia) = eval_shl_full(&flat_a, nt_a);
            let (sgb, sib) = eval_shl_full(&flat_b, nt_b);
            let obs_sg = sga - sgb;
            let obs_si = sia - sib;

            let sb_pairs: Vec<(f64, f64)> = b_tiles
                .into_par_iter()
                .flat_map_iter(|b0| {
                    let t_cnt = (n_b - b0).min(16);
                    let mut counts = vec![[0u16; 16]; u_cnt];
                    for ti in 0..t_cnt {
                        let bi = b0 + ti;
                        let mut rng = ChaCha8Rng::seed_from_u64(
                            cfg.seed.wrapping_add(10_000_003)
                                ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
                        );
                        for _ in 0..u_cnt {
                            counts[rng.gen_range(0..u_cnt)][ti] += 1;
                        }
                    }
                    let mut bna = [0.0_f64; 16];
                    let mut bnb = [0.0_f64; 16];
                    let mut gc_a = vec![[0.0_f64; COMP_LEN]; 16];
                    let mut gc_b = vec![[0.0_f64; COMP_LEN]; 16];
                    let mut inc_a = vec![[0.0_f64; STFT_LEN]; 16];
                    let mut inc_b = vec![[0.0_f64; STFT_LEN]; 16];
                    for u in 0..u_cnt {
                        let (ao, bo) = aligned[u];
                        let c_row = &counts[u];
                        for ti in 0..t_cnt {
                            let c = c_row[ti];
                            if c == 0 { continue; }
                            let cf = c as f64;
                            if let Some(ia) = ao {
                                bna[ti] += flat_a.n[ia] * cf;
                                let rg = &flat_a.gc[ia * COMP_LEN..(ia + 1) * COMP_LEN];
                                let ri = &flat_a.incoh[ia * STFT_LEN..(ia + 1) * STFT_LEN];
                                for x in 0..COMP_LEN { gc_a[ti][x] += rg[x] * cf; }
                                for g in 0..STFT_LEN { inc_a[ti][g] += ri[g] * cf; }
                            }
                            if let Some(ib) = bo {
                                bnb[ti] += flat_b.n[ib] * cf;
                                let rg = &flat_b.gc[ib * COMP_LEN..(ib + 1) * COMP_LEN];
                                let ri = &flat_b.incoh[ib * STFT_LEN..(ib + 1) * STFT_LEN];
                                for x in 0..COMP_LEN { gc_b[ti][x] += rg[x] * cf; }
                                for g in 0..STFT_LEN { inc_b[ti][g] += ri[g] * cf; }
                            }
                        }
                    }
                    (0..t_cnt)
                        .map(move |ti| {
                            let inv_a = 1.0 / bna[ti].max(1.0);
                            let inv_b = 1.0 / bnb[ti].max(1.0);
                            for x in 0..COMP_LEN { gc_a[ti][x] *= inv_a; gc_b[ti][x] *= inv_b; }
                            for g in 0..STFT_LEN { inc_a[ti][g] *= inv_a; inc_b[ti][g] *= inv_b; }
                            let (a1, _, _) = fit_symmetric_shl_comp(&gc_a[ti], &t.gc_401, mr);
                            let (b1, _, _) = fit_symmetric_shl_comp(&gc_b[ti], &t.gc_401, mr);
                            let (a2, _, _) = fit_symmetric_shl_stft(&inc_a[ti], &t.incoh_81, mr);
                            let (b2, _, _) = fit_symmetric_shl_stft(&inc_b[ti], &t.incoh_81, mr);
                            (a1 - b1, a2 - b2)
                        })
                        .collect::<Vec<(f64, f64)>>()
                })
                .collect();

            let mk_s = |obs: f64, mut boots: Vec<f64>| -> ScalarReadout {
                let mb = boots.iter().sum::<f64>() / (boots.len().max(1) as f64);
                let sd = (boots.iter().map(|&v| (v - mb) * (v - mb)).sum::<f64>() / ((boots.len().saturating_sub(1)).max(1) as f64)).sqrt();
                let ge = boots.iter().filter(|&&v| (v - mb).abs() >= obs.abs() - 1e-18).count();
                let pv = ((1 + ge) as f64) / ((boots.len() + 1) as f64);
                boots.sort_by(|a, b| a.total_cmp(b));
                ScalarReadout {
                    estimate: obs,
                    se: sd,
                    z_score: obs / sd.max(1e-24),
                    p_two_sided: pv,
                    ci95: [percentile_linear(&boots, 2.5), percentile_linear(&boots, 97.5)],
                }
            };
            (
                Some(mk_s(obs_sg, sb_pairs.iter().map(|x| x.0).collect())),
                Some(mk_s(obs_si, sb_pairs.iter().map(|x| x.1).collect())),
            )
        } else {
            (None, None)
        };

        TranslationalPairComparison {
            n_matched_a: na,
            n_matched_b: nb,
            n_blocks_a: ba,
            n_blocks_b: bb,
            p_coh_cmf_diff,
            delta_incoh_cmf_diff,
            delta_gc_cmf_diff,
            s_hat_gc_diff,
            s_hat_incoh_diff,
            warning: None,
        }
    }
}

pub fn compare_translational_pair_core(
    seqs: &BTreeMap<String, Vec<u8>>,
    seqs_are_encoded: bool,
    events_a: &BTreeMap<String, Vec<i64>>,
    strands_a: Option<&BTreeMap<String, Vec<i8>>>,
    events_b: &BTreeMap<String, Vec<i64>>,
    strands_b: Option<&BTreeMap<String, Vec<i8>>>,
    win501_ok: &BTreeMap<String, Vec<u8>>,
    template: Option<&TranslationalTemplate>,
    cfg: &TranslationalConfig,
) -> TranslationalPairComparison {
    let corpus = TranslationalCorpus::new(seqs, seqs_are_encoded, win501_ok);
    corpus.compare_pair(events_a, strands_a, events_b, strands_b, template, cfg)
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
            coh_on_minus_sb_core: zero_scalar(),
            coh_vs_sb_ratio: 0.0,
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
            d_hat_gc_ci_width_bp: None,
            d_hat_incoh_bp: None,
            d_hat_incoh_r: None,
            d_hat_incoh_ci95_bp: None,
            d_hat_incoh_ci_width_bp: None,
            d_hat_coh_bp: None,
            d_hat_coh_r: None,
            d_hat_coh_ci95_bp: None,
            d_hat_coh_ci_width_bp: None,
            d_hat_composite_bp: None,
            d_hat_composite_ci95_bp: None,
            q2_identifiable_gc: false,
            q2_identifiable_incoh: false,
            q2_identifiable_coh: false,
            q2_identifiable: false,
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
            q4_raw_fit_pass: false,
            q4_verdict: "INSUFFICIENT_DATA".to_string(),
            twist_p_star_bp: vec![10.3; 7],
            twist_center_vs_outer_bp: 0.0,
        },
        warning: Some(msg.to_string()),
    }
}
