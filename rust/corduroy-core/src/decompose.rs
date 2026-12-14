use std::collections::BTreeMap;

use num_complex::Complex64;
use rand::{Rng, RngCore, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::constants::{t_step_146, F0};
use crate::dsp::{build_masked_gls_matrix, wrap_deg, Taper};
use crate::templates::load_mouse_templates;
use crate::translational::{
    boxcar_smooth, dot_stft_z0_only_window, dot_stft_z0_sb_window, percentile_linear,
    ScalarReadout, StftProjectors, TranslationalCorpus, COMP_LEN, STFT_LEN, STFT_STEP, WIN_LEN,
};

#[derive(Debug, Clone)]
pub struct DecompositionConfig {
    pub mask_radius: i32,
    pub thin_bp: i64,
    pub max_events: Option<usize>,
    pub k_twins: usize,
    pub d_min: i64,
    pub d_max: i64,
    pub n_perm: usize,
    pub n_perm_spatial: usize,
    pub donor_n_perm: usize,
    pub score_twins_as_events: bool,
    pub include_macro_blocks: bool,
    pub seed: u64,
}

impl Default for DecompositionConfig {
    fn default() -> Self {
        Self {
            mask_radius: 6,
            thin_bp: 200,
            max_events: None,
            k_twins: 8,
            d_min: 600,
            d_max: 2000,
            n_perm: 299,
            n_perm_spatial: 299,
            donor_n_perm: 999,
            score_twins_as_events: false,
            include_macro_blocks: true,
            seed: 42,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct LorenzPoint {
    pub block_frac: f64,
    pub obs_cum_share: f64,
    pub null_mean_share: f64,
    pub null_p95_share: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct SpatialBandAcf {
    pub band_label: String,
    pub d_lo_bp: i64,
    pub d_hi_bp: i64,
    pub n_pairs: usize,
    pub acf_obs: f64,
    pub acf_perm_mean: f64,
    pub p_two_sided: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct SpatialHotspotWindow {
    pub chrom: String,
    pub start_bp: i64,
    pub end_bp: i64,
    pub win_bp: i64,
    pub n_blocks: usize,
    pub n_events: usize,
    pub z_score: f64,
    pub mean_contrib: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct ChannelDecomposition {
    pub channel: String,
    pub n_events: usize,
    pub n_blocks: usize,
    pub pooled_mean: f64,
    pub pooled_se: f64,
    pub pooled_z: f64,
    // 1. Block & event heterogeneity
    pub cochran_q: f64,
    pub i2_pct: f64,
    pub tau2: f64,
    pub p_block_het: f64,
    pub event_var_obs: f64,
    pub event_var_twin: f64,
    pub event_disp_ratio: f64,
    pub p_event_disp: f64,
    // 2. Lorenz / Gini concentration & trim resilience
    pub top1_share: f64,
    pub top5_share: f64,
    pub top10_share: f64,
    pub n_eff_contrib: f64,
    pub trimmed_5pct_retained: f64,
    pub trimmed_10pct_retained: f64,
    pub lorenz_top10_obs_zsum: f64,
    pub lorenz_top10_null_mean: f64,
    pub lorenz_excess_top10_z: f64,
    pub p_lorenz_top10: f64,
    pub lorenz_curve: Vec<LorenzPoint>,
    // 3. Coordinate-conditioned spatial clustering
    pub spatial_acf: Vec<SpatialBandAcf>,
    pub max_spatial_win_z: f64,
    pub p_spatial_fwer: f64,
    pub top_hotspots: Vec<SpatialHotspotWindow>,
    // 4. Raw local density rank correlation
    pub spearman_density_1kb: f64,
    pub p_spearman_density_1kb: f64,
    // 5. Standardized block Z-score 41-bin histogram [-5.0, +5.0] for ridgeline plotting
    pub block_z_hist_centers: Vec<f64>,
    pub block_z_hist_density: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct DensityTierProfile {
    pub tier_name: String,
    pub min_raw_1kb: usize,
    pub max_raw_1kb: Option<usize>,
    pub n_events: usize,
    pub n_blocks: usize,
    pub rot_amp_f0: f64,
    pub rot_phi_deg: f64,
    pub rot_snr_z: f64,
    pub rot_incoh_q_mean: f64,
    pub q1_p_coh_cmf: f64,
    pub q1_incoh_cmf: f64,
    pub q1_gc_cmf: f64,
    pub x_stft: Vec<i32>,
    pub p_coh_81: Vec<f64>,
    pub delta_p_incoh_81: Vec<f64>,
    pub delta_gc_smooth15_81: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ScalarPooledSummary {
    pub channel: String,
    pub n_events: usize,
    pub n_blocks: usize,
    pub pooled_mean: f64,
    pub pooled_se: f64,
    pub pooled_z: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct RotationalCancellationSummary {
    pub coh_amp_f0: f64,
    pub coh_phi_deg: f64,
    pub coh_mag_se_ratio: f64,
    pub coh_p: f64,
    pub coh_power_f0: f64,
    pub incoh_q_mean: f64,
    pub incoh_q_se: f64,
    pub incoh_q_z: f64,
    pub incoh_q_p: f64,
    pub incoh_q_comp_adj_mean: f64,
    pub incoh_q_comp_adj_se: f64,
    pub incoh_q_comp_adj_z: f64,
    pub incoh_q_comp_adj_p: f64,
    pub coh_to_incoh_ratio: f64,
    pub coh_to_incoh_comp_adj_ratio: f64,
    pub axial_2phi_amp: f64,
    pub axial_2phi_deg: f64,
    pub axial_2phi_z: f64,
    pub axial_2phi_p: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct DonorDecompositionSummary {
    pub n_donors: usize,
    pub n_block_clusters: usize,
    pub n_perm_donor: usize,
    pub p_donor_perm_floor: f64,
    pub top10_share: f64,
    pub i2_pct: f64,
    pub p_donor_het: f64,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct MacroBlockSummary {
    pub chrom: String,
    pub block_start_bp: i64,
    pub n_events: usize,
    pub n_eff: f64,
    pub mean_raw_density_1kb: f64,
    pub c_rot: f64,
    pub c_rot_orth: f64,
    #[serde(default)]
    pub z_rot_re: f64,
    #[serde(default)]
    pub z_rot_im: f64,
    pub z_rot: f64,
    pub q_incoh: f64,
    pub q_incoh_comp_adj: f64,
    pub c_incoh: f64,
    pub c_gc: f64,
    pub z_gc: f64,
    pub c_pcoh_cmf: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct DecompositionPairComparison {
    pub n_blocks_a: usize,
    pub n_blocks_b: usize,
    pub incoh_q_diff: ScalarReadout,
    pub incoh_q_comp_adj_diff: ScalarReadout,
    pub rot_c_diff: ScalarReadout,
    pub rot_complex_diff_mag: ScalarReadout,
    pub rot_phase_diff_deg: f64,
    pub c_gc_diff: ScalarReadout,
}

#[derive(Debug, Clone, Serialize)]
pub struct DecompositionResult {
    pub n_input: usize,
    pub n_valid_whole501bp: usize,
    pub n_thinned: usize,
    pub n_matched_pairs: usize,
    pub n_blocks: usize,
    pub k_eff_mean: f64,
    pub rot_cancellation: RotationalCancellationSummary,
    pub rot_a1: ChannelDecomposition,
    pub q1_incoh_pooled: ScalarPooledSummary,
    pub q1_gc: ChannelDecomposition,
    pub q1_pcoh_cmf_mean: f64,
    pub q1_pcoh_cmf_block_sd: f64,
    pub density_tiers: Vec<DensityTierProfile>,
    pub donor_summary: Option<DonorDecompositionSummary>,
    pub macro_blocks: Vec<MacroBlockSummary>,
    pub warning: Option<String>,
}

/// Exact 7x7 OLS solver & inverse (X'X)^{-1} for M-estimator sandwich SE of incoh_q_comp_adj.
pub(crate) fn solve_7x7_ols_and_inv(xtx: &[[f64; 7]; 7], xty: &[f64; 7]) -> ([f64; 7], [[f64; 7]; 7]) {
    let mut a = [[0.0_f64; 15]; 7];
    for r in 0..7 {
        for c in 0..7 {
            a[r][c] = xtx[r][c] + if r == c { 1e-8 } else { 0.0 };
            a[r][7 + c] = if r == c { 1.0 } else { 0.0 };
        }
        a[r][14] = xty[r];
    }
    for col in 0..7 {
        let mut piv = col;
        for r in (col + 1)..7 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        let div = a[col][col];
        if div.abs() < 1e-18 {
            return ([0.0; 7], [[0.0; 7]; 7]);
        }
        for c in col..15 {
            a[col][c] /= div;
        }
        for r in 0..7 {
            if r != col {
                let fac = a[r][col];
                for c in col..15 {
                    a[r][c] -= fac * a[col][c];
                }
            }
        }
    }
    let mut beta = [0.0_f64; 7];
    let mut inv = [[0.0_f64; 7]; 7];
    for r in 0..7 {
        beta[r] = a[r][14];
        for c in 0..7 {
            inv[r][c] = a[r][7 + c];
        }
    }
    (beta, inv)
}

struct DecompWinOut {
    z147: Complex64,
    q147: f64,
    x147: [f64; 7],
    z_coh: [Complex64; STFT_LEN],
    p_incoh: [f64; STFT_LEN],
    gc_401: [f64; COMP_LEN],
    incoh_cmf: f64,
    gc_cmf: f64,
}

#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn extract_rot147_and_comp(
    seq_b: &[u8],
    pos: i64,
    strand: i8,
    keep_147: &[usize],
    pr0: &[f64],
    pi0: &[f64],
    pr1: &[f64],
    pi1: &[f64],
    pr2: &[f64],
    pi2: &[f64],
    inv_l2: [f64; 3],
    w12_re: &[f64; 17],
    w12_im: &[f64; 17],
    comp_core_idx: &[usize],
    comp_flank_idx: &[usize],
    inv_cc: f64,
    inv_cf: f64,
) -> (Complex64, f64, [f64; 7], f64) {
    let mut win = [4u8; WIN_LEN];
    if strand >= 0 {
        let st = (pos - 250) as usize;
        win.copy_from_slice(&seq_b[st..st + WIN_LEN]);
    } else {
        let en = (pos + 250) as usize;
        for k in 0..WIN_LEN {
            let b = seq_b[en - k];
            win[k] = if b < 4 { 3 - b } else { 4 };
        }
    }

    let win147 = &win[177..324];
    let mut gc147_cnt = 0.0_f64;
    let mut gc41_cnt = 0.0_f64;
    for (k, &b) in win147.iter().enumerate() {
        if b == 1 || b == 2 {
            gc147_cnt += 1.0;
            if (53..=93).contains(&k) {
                gc41_cnt += 1.0;
            }
        }
    }
    let mut pat_cnt = 0.0_f64;
    let mut wi = 0usize;
    while wi < 147 {
        let b = win147[wi];
        if b == 0 || b == 3 {
            let mut wj = wi + 1;
            while wj < 147 && win147[wj] == b {
                wj += 1;
            }
            if wj - wi >= 4 {
                pat_cnt += (wj - wi) as f64;
            }
            wi = wj;
        } else {
            wi += 1;
        }
    }
    let mut ww_cnt = 0.0_f64;
    for s in 0..146 {
        let b0 = win147[s];
        let b1 = win147[s + 1];
        if (b0 == 0 || b0 == 3) && (b1 == 0 || b1 == 3) {
            ww_cnt += 1.0;
        }
    }
    let gc147 = gc147_cnt / 147.0;
    let pat147 = pat_cnt / 147.0;
    let gc41 = gc41_cnt / 41.0;
    let ww147 = ww_cnt / 146.0;

    let (mut r0, mut i0) = (0.0_f64, 0.0_f64);
    let (mut r1, mut i1) = (0.0_f64, 0.0_f64);
    let (mut r2, mut i2) = (0.0_f64, 0.0_f64);
    for (idx, &s) in keep_147.iter().enumerate() {
        let b0 = win147[s];
        let b1 = win147[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            let wr = w12_re[d];
            let wi_v = w12_im[d];
            r0 += wr * pr0[idx] - wi_v * pi0[idx];
            i0 += wr * pi0[idx] + wi_v * pr0[idx];
            r1 += wr * pr1[idx] - wi_v * pi1[idx];
            i1 += wr * pi1[idx] + wi_v * pr1[idx];
            r2 += wr * pr2[idx] - wi_v * pi2[idx];
            i2 += wr * pi2[idx] + wi_v * pr2[idx];
        }
    }
    let z147 = Complex64::new(r0, i0);
    let p0 = (r0 * r0 + i0 * i0) * (inv_l2[0] * inv_l2[0]);
    let p1 = (r1 * r1 + i1 * i1) * (inv_l2[1] * inv_l2[1]);
    let p2 = (r2 * r2 + i2 * i2) * (inv_l2[2] * inv_l2[2]);
    let q147 = p0 - 0.5 * (p1 + p2);

    let mut gc_c = 0.0_f64;
    let mut gc_f = 0.0_f64;
    for &i in comp_core_idx {
        let b = win[50 + i];
        if b == 1 || b == 2 {
            gc_c += 1.0;
        }
    }
    for &i in comp_flank_idx {
        let b = win[50 + i];
        if b == 1 || b == 2 {
            gc_f += 1.0;
        }
    }
    let gc_cmf = gc_c * inv_cc - gc_f * inv_cf;
    (z147, q147, [1.0, gc147, gc147 * gc147, pat147, pat147 * pat147, gc41, ww147], gc_cmf)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn extract_decomp_window(
    seq_b: &[u8],
    pos: i64,
    strand: i8,
    keep_147: &[usize],
    pr0: &[f64],
    pi0: &[f64],
    pr1: &[f64],
    pi1: &[f64],
    pr2: &[f64],
    pi2: &[f64],
    inv_l2: [f64; 3],
    stft_proj: &StftProjectors,
    w12_re: &[f64; 17],
    w12_im: &[f64; 17],
    stft_core_idx: &[usize],
    stft_flank_idx: &[usize],
    comp_core_idx: &[usize],
    comp_flank_idx: &[usize],
    inv_sc: f64,
    inv_sf: f64,
    inv_cc: f64,
    inv_cf: f64,
    need_full_profiles: bool,
) -> DecompWinOut {
    let mut win = [4u8; WIN_LEN];
    if strand >= 0 {
        let st = (pos - 250) as usize;
        win.copy_from_slice(&seq_b[st..st + WIN_LEN]);
    } else {
        let en = (pos + 250) as usize;
        for k in 0..WIN_LEN {
            let b = seq_b[en - k];
            win[k] = if b < 4 { 3 - b } else { 4 };
        }
    }

    // 147-bp window is strictly win[177..324] (offsets -73..=+73)
    let win147 = &win[177..324];
    let mut gc147_cnt = 0.0_f64;
    let mut gc41_cnt = 0.0_f64;
    for (k, &b) in win147.iter().enumerate() {
        if b == 1 || b == 2 {
            gc147_cnt += 1.0;
            if (53..=93).contains(&k) {
                gc41_cnt += 1.0;
            }
        }
    }
    let mut pat_cnt = 0.0_f64;
    let mut wi = 0usize;
    while wi < 147 {
        let b = win147[wi];
        if b == 0 || b == 3 {
            let mut wj = wi + 1;
            while wj < 147 && win147[wj] == b {
                wj += 1;
            }
            if wj - wi >= 4 {
                pat_cnt += (wj - wi) as f64;
            }
            wi = wj;
        } else {
            wi += 1;
        }
    }
    let mut ww_cnt = 0.0_f64;
    for s in 0..146 {
        let b0 = win147[s];
        let b1 = win147[s + 1];
        if (b0 == 0 || b0 == 3) && (b1 == 0 || b1 == 3) {
            ww_cnt += 1.0;
        }
    }
    let gc147 = gc147_cnt / 147.0;
    let pat147 = pat_cnt / 147.0;
    let gc41 = gc41_cnt / 41.0;
    let ww147 = ww_cnt / 146.0;

    let (mut r0, mut i0) = (0.0_f64, 0.0_f64);
    let (mut r1, mut i1) = (0.0_f64, 0.0_f64);
    let (mut r2, mut i2) = (0.0_f64, 0.0_f64);
    for (idx, &s) in keep_147.iter().enumerate() {
        let b0 = win147[s];
        let b1 = win147[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            let wr = w12_re[d];
            let wi_v = w12_im[d];
            r0 += wr * pr0[idx] - wi_v * pi0[idx];
            i0 += wr * pi0[idx] + wi_v * pr0[idx];
            r1 += wr * pr1[idx] - wi_v * pi1[idx];
            i1 += wr * pi1[idx] + wi_v * pr1[idx];
            r2 += wr * pr2[idx] - wi_v * pi2[idx];
            i2 += wr * pi2[idx] + wi_v * pr2[idx];
        }
    }
    let z147 = Complex64::new(r0, i0);
    let p0 = (r0 * r0 + i0 * i0) * (inv_l2[0] * inv_l2[0]);
    let p1 = (r1 * r1 + i1 * i1) * (inv_l2[1] * inv_l2[1]);
    let p2 = (r2 * r2 + i2 * i2) * (inv_l2[2] * inv_l2[2]);
    let q147 = p0 - 0.5 * (p1 + p2);

    // 501-bp dinuc weights (no aa_tt / poly_at needed for decompose)
    let mut d_re = [0.0_f64; WIN_LEN - 1];
    let mut d_im = [0.0_f64; WIN_LEN - 1];
    for s in 0..(WIN_LEN - 1) {
        let b0 = win[s];
        let b1 = win[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            d_re[s] = w12_re[d];
            d_im[s] = w12_im[d];
        }
    }

    let mut gc_401 = [0.0_f64; COMP_LEN];
    for x_i in 0..COMP_LEN {
        let b = win[50 + x_i];
        if b == 1 || b == 2 {
            gc_401[x_i] = 1.0;
        }
    }
    let gc_c: f64 = comp_core_idx.iter().map(|&i| gc_401[i]).sum::<f64>() * inv_cc;
    let gc_f: f64 = comp_flank_idx.iter().map(|&i| gc_401[i]).sum::<f64>() * inv_cf;
    let gc_cmf = gc_c - gc_f;

    let mut z_coh = [Complex64::new(0.0, 0.0); STFT_LEN];
    let mut p_incoh = [0.0_f64; STFT_LEN];
    if need_full_profiles {
        for g in 0..STFT_LEN {
            let (z0, pin) = dot_stft_z0_sb_window(&d_re, &d_im, stft_proj, g);
            z_coh[g] = z0;
            p_incoh[g] = pin;
        }
    } else {
        for &g in stft_core_idx {
            let (z0, pin) = dot_stft_z0_sb_window(&d_re, &d_im, stft_proj, g);
            z_coh[g] = z0;
            p_incoh[g] = pin;
        }
        for &g in stft_flank_idx {
            let (z0, pin) = dot_stft_z0_sb_window(&d_re, &d_im, stft_proj, g);
            z_coh[g] = z0;
            p_incoh[g] = pin;
        }
        let _ = dot_stft_z0_only_window;
    }
    let sc: f64 = stft_core_idx.iter().map(|&i| p_incoh[i]).sum::<f64>() * inv_sc;
    let sf: f64 = stft_flank_idx.iter().map(|&i| p_incoh[i]).sum::<f64>() * inv_sf;

    DecompWinOut {
        z147,
        q147,
        x147: [1.0, gc147, gc147 * gc147, pat147, pat147 * pat147, gc41, ww147],
        z_coh,
        p_incoh,
        gc_401,
        incoh_cmf: sc - sf,
        gc_cmf,
    }
}

fn spearman_corr(a: &[f64], b: &[f64]) -> (f64, f64) {
    let n = a.len();
    if n < 10 {
        return (0.0, 1.0);
    }
    let rank_vec = |xs: &[f64]| -> Vec<f64> {
        let mut idx: Vec<usize> = (0..n).collect();
        idx.sort_by(|&i, &j| xs[i].total_cmp(&xs[j]));
        let mut r = vec![0.0_f64; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (xs[idx[j]] - xs[idx[i]]).abs() <= 1e-12 {
                j += 1;
            }
            let avg_r = 0.5 * ((i + j - 1) as f64) + 1.0;
            for k in i..j {
                r[idx[k]] = avg_r;
            }
            i = j;
        }
        r
    };
    let ra = rank_vec(a);
    let rb = rank_vec(b);
    let ma = ra.iter().sum::<f64>() / (n as f64);
    let mb = rb.iter().sum::<f64>() / (n as f64);
    let mut num = 0.0;
    let mut da = 0.0;
    let mut db = 0.0;
    for i in 0..n {
        let xa = ra[i] - ma;
        let xb = rb[i] - mb;
        num += xa * xb;
        da += xa * xa;
        db += xb * xb;
    }
    let rho = if da <= 1e-18 || db <= 1e-18 {
        0.0
    } else {
        (num / (da * db).sqrt()).clamp(-0.999999, 0.999999)
    };
    let t_stat = rho * (((n as f64) - 2.0) / (1.0 - rho * rho).max(1e-12)).sqrt();
    let p_approx = erfc_abs(t_stat.abs() / std::f64::consts::SQRT_2);
    (rho, p_approx)
}

#[inline]
fn erfc_abs(x: f64) -> f64 {
    // Abramowitz & Stegun 7.1.26 accurate erfc approximation (< 1.5e-7 error)
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    poly * (-x * x).exp()
}

fn lorenz_top10_stat(block_vals: &[f64], block_n: &[f64]) -> (f64, Vec<f64>) {
    let b = block_vals.len();
    let mut z_scores: Vec<f64> = (0..b)
        .map(|i| block_vals[i] / (block_n[i].max(1e-12)).sqrt())
        .collect();
    let k10 = ((b as f64) * 0.10).ceil() as usize;
    let k10 = k10.clamp(1, b);
    if k10 < b {
        z_scores.select_nth_unstable_by(k10 - 1, |a, c| c.total_cmp(a));
    }
    let top10_zsum: f64 = z_scores[..k10].iter().sum();

    let abs_tot: f64 = z_scores.iter().map(|&v| v.abs()).sum::<f64>().max(1e-18);
    let mut abs_sorted: Vec<f64> = z_scores.iter().map(|&v| v.abs()).collect();
    abs_sorted.sort_by(|a, c| c.total_cmp(a));
    let mut pref = Vec::with_capacity(b + 1);
    pref.push(0.0);
    for v in abs_sorted {
        pref.push(pref.last().unwrap() + v / abs_tot);
    }
    let mut curve = Vec::with_capacity(21);
    for gi in 0..=20 {
        let frac = (gi as f64) / 20.0;
        let idx = ((frac * (b as f64)).round() as usize).min(b);
        curve.push(pref[idx]);
    }
    (top10_zsum, curve)
}

fn analyze_scalar_channel(
    name: &str,
    c_ev: &[f64],
    ev_w: &[f64],
    v_ev: &[f64],
    block_of_ev: &[usize],
    n_b: &[f64],
    b_chrom: &[usize],
    b_start: &[i64],
    chroms: &[String],
    raw_d1k_f: &[f64],
    n_perm: usize,
    n_perm_spatial: usize,
    seed: u64,
) -> (ChannelDecomposition, Vec<f64>, Vec<f64>) {
    let n_ev = c_ev.len();
    let b = n_b.len();
    let n_tot_eff: f64 = n_b.iter().sum::<f64>().max(1.0);
    let mu_hat = c_ev.iter().sum::<f64>() / n_tot_eff;

    let mut b_sum = vec![0.0_f64; b];
    let mut ss_within = 0.0_f64;
    let mut v_twin_sum = 0.0_f64;
    for i in 0..n_ev {
        b_sum[block_of_ev[i]] += c_ev[i];
        let diff = c_ev[i] - ev_w[i] * mu_hat;
        ss_within += diff * diff;
        v_twin_sum += v_ev[i];
    }
    let var_ev_obs = ss_within / ((n_tot_eff - 1.0).max(1.0));
    let var_ev_twin = (v_twin_sum / n_tot_eff).max(1e-18);
    let event_disp_ratio = var_ev_obs / var_ev_twin;

    let pooled_se = {
        let b_ss: f64 = (0..b)
            .map(|bi| {
                let r = b_sum[bi] - n_b[bi] * mu_hat;
                r * r
            })
            .sum();
        (b_ss / (n_tot_eff * n_tot_eff)).sqrt().max(1e-18)
    };
    let pooled_z = mu_hat / pooled_se;

    // Aggregate 10-kb sub-blocks into 100-kb genomic domains for calibrated heterogeneity, Lorenz & spatial clustering
    let mut sb_centered_s = vec![0.0_f64; b];
    let mut sb_var_unit_sum = 0.0_f64;
    for bi in 0..b {
        let s = b_sum[bi] - n_b[bi] * mu_hat;
        sb_centered_s[bi] = s;
        sb_var_unit_sum += (s * s) / n_b[bi].max(1e-12);
    }
    let var_sb_unit = (sb_var_unit_sum / (b.max(1) as f64)).max(1e-18);
    let inv_s_within = 1.0 / var_ev_obs.max(1e-18).sqrt();

    let mut dom_key_to_idx: BTreeMap<(usize, i64), usize> = BTreeMap::new();
    let mut dom_chrom: Vec<usize> = Vec::new();
    let mut dom_start: Vec<i64> = Vec::new();
    let mut dom_n: Vec<f64> = Vec::new();
    let mut dom_sum: Vec<f64> = Vec::new();
    let mut dom_cent_sum: Vec<f64> = Vec::new();
    let mut dom_k_sb: Vec<usize> = Vec::new();

    for bi in 0..b {
        let dk = (b_chrom[bi], (b_start[bi] / 100_000) * 100_000);
        let di = *dom_key_to_idx.entry(dk).or_insert_with(|| {
            let idx = dom_n.len();
            dom_chrom.push(dk.0);
            dom_start.push(dk.1);
            dom_n.push(0.0);
            dom_sum.push(0.0);
            dom_cent_sum.push(0.0);
            dom_k_sb.push(0);
            idx
        });
        dom_n[di] += n_b[bi];
        dom_sum[di] += b_sum[bi];
        dom_cent_sum[di] += sb_centered_s[bi];
        dom_k_sb[di] += 1;
    }
    let d_cnt = dom_n.len();
    let mut q_obs = 0.0_f64;
    let mut w_sum = 0.0_f64;
    let mut w2_sum = 0.0_f64;
    let mut u_d = vec![0.0_f64; d_cnt];
    let inv_sd_dom = 1.0 / var_sb_unit.sqrt();
    for di in 0..d_cnt {
        let nd = dom_n[di].max(1e-12);
        let sd = dom_cent_sum[di];
        let w = nd / var_sb_unit;
        let d_mean = sd / nd;
        q_obs += w * d_mean * d_mean;
        w_sum += w;
        w2_sum += w * w;
        u_d[di] = (sd / nd.sqrt()) * inv_sd_dom;
    }
    let df_d = (d_cnt.saturating_sub(1)).max(1) as f64;
    let i2_pct = if q_obs > df_d {
        100.0 * (q_obs - df_d) / q_obs
    } else {
        0.0
    };
    let c_denom = (w_sum - (w2_sum / w_sum.max(1e-18))).max(1e-18);
    let tau2 = if q_obs > df_d {
        (q_obs - df_d) / c_denom
    } else {
        0.0
    };

    // Lorenz shares & trim resilience at 100-kb domain resolution
    let tot_sum: f64 = dom_sum.iter().sum();
    let sign_ref = if tot_sum >= 0.0 { 1.0 } else { -1.0 };
    let mut contrib_ordered: Vec<usize> = (0..d_cnt).collect();
    contrib_ordered.sort_by(|&i, &j| (dom_sum[j] * sign_ref).total_cmp(&(dom_sum[i] * sign_ref)));
    let abs_tot_sig = tot_sum.abs().max(1e-12);
    let k1 = ((d_cnt as f64) * 0.01).ceil().max(1.0) as usize;
    let k5 = ((d_cnt as f64) * 0.05).ceil().max(1.0) as usize;
    let k10 = ((d_cnt as f64) * 0.10).ceil().max(1.0) as usize;
    let share_k = |k: usize| -> f64 {
        let s: f64 = contrib_ordered[..k.min(d_cnt)].iter().map(|&di| dom_sum[di] * sign_ref).sum();
        s / abs_tot_sig
    };
    let top1_share = share_k(k1);
    let top5_share = share_k(k5);
    let top10_share = share_k(k10);
    let ret_k = |k: usize| -> f64 {
        if k >= d_cnt || abs_tot_sig <= 1e-12 {
            return 0.0;
        }
        let s_rem: f64 = contrib_ordered[k..].iter().map(|&di| dom_sum[di] * sign_ref).sum();
        let n_rem: f64 = contrib_ordered[k..].iter().map(|&di| dom_n[di]).sum();
        (s_rem / n_rem.max(1.0)) / (abs_tot_sig / (n_ev as f64))
    };
    let trimmed_5pct_retained = ret_k(k5);
    let trimmed_10pct_retained = ret_k(k10);

    let sum_sq_d: f64 = dom_sum.iter().map(|&v| v * v).sum::<f64>().max(1e-24);
    let sum_4_d: f64 = dom_sum.iter().map(|&v| v * v * v * v).sum::<f64>().max(1e-36);
    let n_eff_contrib = (sum_sq_d * sum_sq_d) / sum_4_d;

    let (obs_top10_zsum, obs_curve) = lorenz_top10_stat(&dom_cent_sum, &dom_n);

    // In-place 10-kb sub-block Rademacher sign-flips within each fixed 100-kb domain (Steer 62b)
    let mut dom_sb_indices: Vec<Vec<usize>> = vec![Vec::new(); d_cnt];
    for bi in 0..b {
        let dk = (b_chrom[bi], (b_start[bi] / 100_000) * 100_000);
        if let Some(&di) = dom_key_to_idx.get(&dk) {
            dom_sb_indices[di].push(bi);
        }
    }
    let np = n_perm.max(50);
    let perm_stats: Vec<(f64, f64, Vec<f64>)> = (0..np)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut flip_sb = vec![0.0_f64; b];
            let mut sum_flip = 0.0_f64;
            for bi in 0..b {
                let sgn = if (rng.next_u64() & 1) == 1 { 1.0_f64 } else { -1.0_f64 };
                let v = sgn * sb_centered_s[bi];
                flip_sb[bi] = v;
                sum_flip += v;
            }
            let mu_flip = sum_flip / n_tot_eff;
            let mut pd_sum = vec![0.0_f64; d_cnt];
            let mut pq = 0.0_f64;
            for di in 0..d_cnt {
                let mut s = 0.0_f64;
                for &bi in &dom_sb_indices[di] {
                    s += flip_sb[bi] - n_b[bi] * mu_flip;
                }
                pd_sum[di] = s;
                let nd_eff = dom_n[di].max(1e-12);
                let dm = s / nd_eff;
                pq += (nd_eff / var_sb_unit) * dm * dm;
            }
            let (pt10, pcurve) = lorenz_top10_stat(&pd_sum, &dom_n);
            (pq, pt10, pcurve)
        })
        .collect();

    let ge_q = perm_stats.iter().filter(|&&(pq, _, _)| pq >= q_obs - 1e-12).count();
    let p_block_het = ((1 + ge_q) as f64) / ((np + 1) as f64);

    let t10_null: Vec<f64> = perm_stats.iter().map(|&(_, pt10, _)| pt10).collect();
    let t10_mean = t10_null.iter().sum::<f64>() / (np as f64);
    let t10_sd = (t10_null.iter().map(|&v| (v - t10_mean) * (v - t10_mean)).sum::<f64>() / ((np - 1).max(1) as f64)).sqrt().max(1e-12);
    let lorenz_excess_top10_z = (obs_top10_zsum - t10_mean) / t10_sd;
    let ge_l = t10_null.iter().filter(|&&v| v >= obs_top10_zsum - 1e-12).count();
    let p_lorenz_top10 = ((1 + ge_l) as f64) / ((np + 1) as f64);

    let mut lorenz_curve = Vec::with_capacity(21);
    for gi in 0..=20 {
        let mut vals: Vec<f64> = perm_stats.iter().map(|(_, _, pc)| pc[gi]).collect();
        let n_m = vals.iter().sum::<f64>() / (np as f64);
        vals.sort_by(|a, c| a.total_cmp(c));
        let p95 = percentile_linear(&vals, 95.0);
        lorenz_curve.push(LorenzPoint {
            block_frac: (gi as f64) / 20.0,
            obs_cum_share: obs_curve[gi],
            null_mean_share: n_m,
            null_p95_share: p95,
        });
    }

    // Event-level variance excess z-test across macro-blocks comparing (c_i - w_i*mu)^2 vs v_ev[i]
    let mut diff_b = vec![0.0_f64; b];
    for i in 0..n_ev {
        let r = c_ev[i] - ev_w[i] * mu_hat;
        diff_b[block_of_ev[i]] += r * r - v_ev[i];
    }
    let dm = diff_b.iter().sum::<f64>() / n_tot_eff;
    let d_se = (diff_b.iter().map(|&v| v * v).sum::<f64>() / (n_tot_eff * n_tot_eff)).sqrt().max(1e-18);
    let p_event_disp = if dm > 0.0 {
        0.5 * erfc_abs((dm / d_se) / std::f64::consts::SQRT_2)
    } else {
        1.0
    };

    // 3. Coordinate-conditioned spatial clustering on 100-kb domains (holding dom_chrom, dom_start fixed)
    let mut by_c_doms: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for di in 0..d_cnt {
        by_c_doms.entry(dom_chrom[di]).or_default().push(di);
    }
    for lst in by_c_doms.values_mut() {
        lst.sort_by_key(|&di| dom_start[di]);
    }
    let bands = [
        ("100-300kb", 100_000i64, 300_000i64),
        ("300kb-1Mb", 300_000i64, 1_000_000i64),
        ("1-3Mb", 1_000_000i64, 3_000_000i64),
        ("3-10Mb", 3_000_000i64, 10_000_000i64),
    ];
    let mut pair_bins: [Vec<(u32, u32)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut pair_counts = [0usize; 4];
    for lst in by_c_doms.values() {
        let m = lst.len();
        for a in 0..m {
            let da = lst[a];
            let sa = dom_start[da];
            for k in (a + 1)..m {
                let dk = lst[k];
                let dist = dom_start[dk] - sa;
                if dist > 10_000_000 {
                    break;
                }
                for (bi_band, &(_, lo, hi)) in bands.iter().enumerate() {
                    if dist >= lo && dist <= hi {
                        pair_bins[bi_band].push((da as u32, dk as u32));
                        pair_counts[bi_band] += 1;
                        break;
                    }
                }
            }
        }
    }

    // Sliding window scan intervals for 300 kb and 1 Mb over 100-kb domains
    let c_lists: Vec<(usize, &Vec<usize>)> = by_c_doms.iter().map(|(&ci, lst)| (ci, lst)).collect();
    let mut c_to_pos: BTreeMap<usize, usize> = BTreeMap::new();
    for (idx, &(ci, _)) in c_lists.iter().enumerate() {
        c_to_pos.insert(ci, idx);
    }
    let mut win_defs: Vec<(usize, usize, i64, i64, i64, usize, usize, f64)> = Vec::new();
    for (c_local, &(ci, lst)) in c_lists.iter().enumerate() {
        let m = lst.len();
        for &win_bp in &[300_000i64, 1_000_000i64] {
            let mut j = 0usize;
            for i in 0..m {
                let s_pos = dom_start[lst[i]];
                while j < m && dom_start[lst[j]] - s_pos < win_bp {
                    j += 1;
                }
                if j - i >= 2 {
                    let inv_sqrt_k = 1.0 / ((j - i) as f64).sqrt();
                    win_defs.push((ci, c_local, s_pos, s_pos + win_bp, win_bp, i, j, inv_sqrt_k));
                }
            }
        }
    }

    let eval_spatial = |u_vec: &[f64], want_wzs: bool| -> ([f64; 4], f64, Vec<f64>) {
        let mut sums = [0.0_f64; 4];
        for band_i in 0..4 {
            let mut s = 0.0_f64;
            for &(da, dk) in &pair_bins[band_i] {
                s += u_vec[da as usize] * u_vec[dk as usize];
            }
            if pair_counts[band_i] > 0 {
                sums[band_i] = s / (pair_counts[band_i] as f64);
            }
        }
        // O(D) prefix sums per chromosome
        let mut prefs: Vec<Vec<f64>> = Vec::with_capacity(c_lists.len());
        for &(_, lst) in &c_lists {
            let mut pf = Vec::with_capacity(lst.len() + 1);
            pf.push(0.0);
            for &di in lst {
                pf.push(pf.last().unwrap() + u_vec[di]);
            }
            prefs.push(pf);
        }
        let mut wzs = if want_wzs { Vec::with_capacity(win_defs.len()) } else { Vec::new() };
        let mut max_z = 0.0_f64;
        for &(_, c_loc, _, _, _, ilo, ihi, inv_sk) in &win_defs {
            let pf = &prefs[c_loc];
            let z = (pf[ihi] - pf[ilo]) * inv_sk;
            if z.abs() > max_z {
                max_z = z.abs();
            }
            if want_wzs {
                wzs.push(z);
            }
        }
        (sums, max_z, wzs)
    };

    let (obs_acf, obs_max_win_z, obs_wzs) = eval_spatial(&u_d, true);

    let ns = n_perm_spatial.max(50);
    let sp_perms: Vec<([f64; 4], f64)> = (0..ns)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed.wrapping_add(500_001) ^ ((pi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)));
            let mut u_perm = u_d.clone();
            let mut vals: Vec<f64> = Vec::new();
            for lst in by_c_doms.values() {
                let m = lst.len();
                vals.clear();
                vals.extend(lst.iter().map(|&di| u_d[di]));
                for i in (1..m).rev() {
                    let j = rng.gen_range(0..=i);
                    vals.swap(i, j);
                }
                for (k, &di) in lst.iter().enumerate() {
                    u_perm[di] = vals[k];
                }
            }
            let (pacf, pmax, _) = eval_spatial(&u_perm, false);
            (pacf, pmax)
        })
        .collect();

    let mut spatial_acf = Vec::with_capacity(4);
    for (bi_band, &(lab, lo, hi)) in bands.iter().enumerate() {
        let pm: f64 = sp_perms.iter().map(|(a, _)| a[bi_band]).sum::<f64>() / (ns as f64);
        let ge = sp_perms.iter().filter(|(a, _)| a[bi_band].abs() >= obs_acf[bi_band].abs() - 1e-12).count();
        spatial_acf.push(SpatialBandAcf {
            band_label: lab.to_string(),
            d_lo_bp: lo,
            d_hi_bp: hi,
            n_pairs: pair_counts[bi_band],
            acf_obs: obs_acf[bi_band],
            acf_perm_mean: pm,
            p_two_sided: ((1 + ge) as f64) / ((ns + 1) as f64),
        });
    }
    let ge_max = sp_perms.iter().filter(|&(_, pm)| *pm >= obs_max_win_z - 1e-12).count();
    let p_spatial_fwer = ((1 + ge_max) as f64) / ((ns + 1) as f64);

    // Top 15 non-overlapping spatial hotspot windows (over 100-kb domains)
    let mut w_ord: Vec<usize> = (0..win_defs.len()).collect();
    w_ord.sort_by(|&i, &j| obs_wzs[j].abs().total_cmp(&obs_wzs[i].abs()));
    let mut top_hotspots: Vec<SpatialHotspotWindow> = Vec::new();
    for wi in w_ord {
        if top_hotspots.len() >= 15 {
            break;
        }
        let (ci, _c_loc, st, en, w_bp, ilo, ihi, _inv_sk) = win_defs[wi];
        let c_name = &chroms[ci];
        let overlap = top_hotspots
            .iter()
            .any(|h| &h.chrom == c_name && !(en <= h.start_bp || st >= h.end_bp));
        if overlap {
            continue;
        }
        let lst = &by_c_doms[&ci];
        let mut nev_w = 0usize;
        let mut csum_w = 0.0_f64;
        for &di in &lst[ilo..ihi] {
            nev_w += dom_n[di] as usize;
            csum_w += dom_sum[di];
        }
        top_hotspots.push(SpatialHotspotWindow {
            chrom: c_name.clone(),
            start_bp: st,
            end_bp: en,
            win_bp: w_bp,
            n_blocks: ihi - ilo,
            n_events: nev_w,
            z_score: obs_wzs[wi],
            mean_contrib: csum_w / (nev_w.max(1) as f64),
        });
    }

    // 4. Raw density rank correlation
    let (spearman_density_1kb, p_spearman_density_1kb) = spearman_corr(raw_d1k_f, c_ev);

    // 5. Domain standardized z_d 41-bin histogram across [-5.0, +5.0]
    let mut hist_cnt = vec![0.0_f64; 41];
    let step = 0.25_f64;
    for &v in &u_d {
        let bin = ((v + 5.125) / step).floor() as isize;
        let bi = bin.clamp(0, 40) as usize;
        hist_cnt[bi] += 1.0;
    }
    let d_f = (d_cnt.max(1) as f64) * step;
    let block_z_hist_centers: Vec<f64> = (0..41).map(|i| -5.0 + (i as f64) * step).collect();
    let block_z_hist_density: Vec<f64> = hist_cnt.into_iter().map(|c| c / d_f).collect();

    let decomp = ChannelDecomposition {
        channel: name.to_string(),
        n_events: n_ev,
        n_blocks: d_cnt,
        pooled_mean: mu_hat,
        pooled_se,
        pooled_z,
        cochran_q: q_obs,
        i2_pct,
        tau2,
        p_block_het,
        event_var_obs: var_ev_obs,
        event_var_twin: var_ev_twin,
        event_disp_ratio,
        p_event_disp,
        top1_share,
        top5_share,
        top10_share,
        n_eff_contrib,
        trimmed_5pct_retained,
        trimmed_10pct_retained,
        lorenz_top10_obs_zsum: obs_top10_zsum,
        lorenz_top10_null_mean: t10_mean,
        lorenz_excess_top10_z,
        p_lorenz_top10,
        lorenz_curve,
        spatial_acf,
        max_spatial_win_z: obs_max_win_z,
        p_spatial_fwer,
        top_hotspots,
        spearman_density_1kb,
        p_spearman_density_1kb,
        block_z_hist_centers,
        block_z_hist_density,
    };
    let z_block_vec: Vec<f64> = b_sum.iter().zip(n_b.iter()).map(|(&s, &nb)| (s / nb - mu_hat) * nb.sqrt() * inv_s_within).collect();
    let mean_block_vec: Vec<f64> = b_sum.iter().zip(n_b.iter()).map(|(&s, &nb)| s / nb).collect();
    (decomp, mean_block_vec, z_block_vec)
}

pub fn run_structural_decomposition_core(
    corpus: &TranslationalCorpus,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
    groups_by_c: Option<&BTreeMap<String, Vec<i32>>>,
    cfg: &DecompositionConfig,
) -> DecompositionResult {
    assert!(cfg.k_twins >= 1, "k_twins must be >= 1");
    let mut n_in = 0usize;
    let mut n_valid = 0usize;

    // (ci, pos, strand, group_id, raw_d1k)
    let mut thinned: Vec<(usize, i64, i8, i32, usize)> = Vec::new();
    for (ci, c) in corpus.chroms.iter().enumerate() {
        let raw = match events_by_c.get(c) {
            Some(v) if !v.is_empty() => v.as_slice(),
            _ => continue,
        };
        n_in += raw.len();
        let w = &corpus.win501_by_c[ci];
        let l = w.len() as i64;
        let str_arr = strands_by_c.and_then(|m| m.get(c)).map(|v| v.as_slice());
        let grp_arr = groups_by_c.and_then(|m| m.get(c)).map(|v| v.as_slice());

        let mut valid_raw: Vec<(i64, i8, i32)> = Vec::new();
        for (i, &p) in raw.iter().enumerate() {
            if p >= 252 && p + 252 < l && w[p as usize] != 0 {
                let s = str_arr.map(|sa| if sa[i] < 0 { -1 } else { 1 }).unwrap_or(1);
                let g = grp_arr.map(|ga| ga[i]).unwrap_or(-1);
                valid_raw.push((p, s, g));
            }
        }
        n_valid += valid_raw.len();
        if valid_raw.is_empty() {
            continue;
        }
        valid_raw.sort_by_key(|&(p, _, _)| p);

        // Exact O(N) two-pointer local raw density within ±500 bp BEFORE deduplication & thinning
        let nr = valid_raw.len();
        let mut raw_d1k = vec![1usize; nr];
        let mut lo = 0usize;
        let mut hi = 0usize;
        for i in 0..nr {
            let p = valid_raw[i].0;
            while lo < nr && valid_raw[lo].0 < p - 500 {
                lo += 1;
            }
            while hi < nr && valid_raw[hi].0 <= p + 500 {
                hi += 1;
            }
            raw_d1k[i] = hi - lo;
        }

        // Deduplicate exact coordinates preserving pre-thin raw density & first strand/group
        let mut uniq: Vec<(i64, i8, i32, usize)> = Vec::with_capacity(nr);
        for (i, &(p, s, g)) in valid_raw.iter().enumerate() {
            if uniq.last().map(|x| x.0 == p).unwrap_or(false) {
                continue;
            }
            uniq.push((p, s, g, raw_d1k[i]));
        }

        let n_u = uniq.len();
        if cfg.thin_bp <= 0 || n_u <= 1 {
            for (p, s, g, d1k) in uniq {
                thinned.push((ci, p, s, g, d1k));
            }
            continue;
        }

        let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add((ci as u64) * 131 + 17));
        let mut order: Vec<usize> = (0..n_u).collect();
        for i in (1..n_u).rev() {
            let j = rng.gen_range(0..=i);
            order.swap(i, j);
        }
        let pos_only: Vec<i64> = uniq.iter().map(|&(p, _, _, _)| p).collect();
        let mut used = vec![false; n_u];
        let mut kept_local = Vec::new();
        for idx in order {
            if used[idx] {
                continue;
            }
            let p = pos_only[idx];
            kept_local.push(uniq[idx]);
            let l_lo = pos_only.partition_point(|&v| v < p - cfg.thin_bp + 1);
            let l_hi = pos_only.partition_point(|&v| v < p + cfg.thin_bp);
            for u in &mut used[l_lo..l_hi] {
                *u = true;
            }
        }
        kept_local.sort_by_key(|&(p, _, _, _)| p);
        for (p, s, g, d1k) in kept_local {
            thinned.push((ci, p, s, g, d1k));
        }
    }

    let n_thinned = thinned.len();
    if let Some(cap) = cfg.max_events {
        if cap > 0 && thinned.len() > cap {
            let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(99991));
            let n = thinned.len();
            let mut pool: Vec<usize> = (0..n).collect();
            let mut ch = Vec::with_capacity(cap);
            for i in 0..cap {
                let j = rng.gen_range(i..n);
                pool.swap(i, j);
                ch.push(pool[i]);
            }
            ch.sort_unstable();
            thinned = ch.into_iter().map(|i| thinned[i]).collect();
        }
    }

    if thinned.is_empty() {
        return empty_decomp(n_in, n_valid, n_thinned, "No valid events in win501 mask.");
    }

    // Build 147-bp DPSS masked 3-frequency projector (F0, 1/7.5, 1/15.0) + L2 norms for sideband-subtracted q_rot
    let t_s = t_step_146();
    let mat_147 = build_masked_gls_matrix(&t_s, &[F0, 1.0 / 7.5, 1.0 / 15.0], cfg.mask_radius as f64, Taper::Dpss, 1.0);
    let keep_147 = &mat_147.keep_idx;
    let m147 = keep_147.len();
    let mut pr0 = Vec::with_capacity(m147);
    let mut pi0 = Vec::with_capacity(m147);
    let mut pr1 = Vec::with_capacity(m147);
    let mut pi1 = Vec::with_capacity(m147);
    let mut pr2 = Vec::with_capacity(m147);
    let mut pi2 = Vec::with_capacity(m147);
    for i in 0..m147 {
        pr0.push(mat_147.p_re[i * 3]);
        pi0.push(mat_147.p_im[i * 3]);
        pr1.push(mat_147.p_re[i * 3 + 1]);
        pi1.push(mat_147.p_im[i * 3 + 1]);
        pr2.push(mat_147.p_re[i * 3 + 2]);
        pi2.push(mat_147.p_im[i * 3 + 2]);
    }
    let l2_of = |pr: &[f64], pi: &[f64]| -> f64 {
        pr.iter().zip(pi.iter()).map(|(&r, &i)| r * r + i * i).sum::<f64>().sqrt().max(1e-18)
    };
    let inv_l2 = [1.0 / l2_of(&pr0, &pi0), 1.0 / l2_of(&pr1, &pi1), 1.0 / l2_of(&pr2, &pi2)];

    let stft_proj = StftProjectors::build(cfg.mask_radius);
    let tmpls = load_mouse_templates();
    let best_m = *tmpls.keys().min_by_key(|&&k| (k - cfg.mask_radius).abs()).expect("templates loaded");
    let tmpl = &tmpls[&best_m];
    let mut w12_lr = [0.0_f64; 17];
    let mut w12_li = [0.0_f64; 17];
    for d in 0..16 {
        w12_lr[d] = tmpl.w12_conj[d].re;
        w12_li[d] = tmpl.w12_conj[d].im;
    }

    let x_comp: Vec<i32> = (-200..=200).collect();
    let x_stft: Vec<i32> = (-200..=200).step_by(STFT_STEP).collect();
    let stft_core_lo = cfg.mask_radius.max(10);
    let stft_core_idx: Vec<usize> = x_stft.iter().enumerate().filter(|&(_, &x)| x.abs() > stft_core_lo && x.abs() <= 65).map(|(i, _)| i).collect();
    let stft_flank_idx: Vec<usize> = x_stft.iter().enumerate().filter(|&(_, &x)| x.abs() >= 105 && x.abs() <= 195).map(|(i, _)| i).collect();
    let comp_core_idx: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() > cfg.mask_radius && x.abs() <= 65).map(|(i, _)| i).collect();
    let comp_flank_idx: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() >= 95 && x.abs() <= 195).map(|(i, _)| i).collect();

    let mut by_c: Vec<Vec<(i64, i8, i32, usize)>> = vec![Vec::new(); corpus.chroms.len()];
    for (ci, p, s, g, d1k) in thinned {
        by_c[ci].push((p, s, g, d1k));
    }

    // Per-event & per-block storage
    struct BlockAcc {
        ci: usize,
        start_bp: i64,
        n_raw: usize,
        n_eff: f64,
        raw_d1k_sum: usize,
        z_rot_sum: Complex64,
        q_rot_sum: f64,
        s2_rot_sum: Complex64,
        dx_sum: [f64; 7],
        tw_xtx: [[f64; 7]; 7],
        tw_xty: [f64; 7],
        z_coh_stft: [Complex64; STFT_LEN],
    }

    struct LocalTierChunk {
        n_raw: usize,
        n_eff: f64,
        d_rot_sum: Complex64,
        q_rot_sum: f64,
        s_incoh_sum: f64,
        s_gc_sum: f64,
        mb_zcoh: Box<[Complex64; STFT_LEN]>,
    }

    impl LocalTierChunk {
        fn new_boxed() -> Self {
            Self {
                n_raw: 0,
                n_eff: 0.0,
                d_rot_sum: Complex64::new(0.0, 0.0),
                q_rot_sum: 0.0,
                s_incoh_sum: 0.0,
                s_gc_sum: 0.0,
                mb_zcoh: Box::new([Complex64::new(0.0, 0.0); STFT_LEN]),
            }
        }
    }

    struct TierAcc {
        name: String,
        min_d: usize,
        max_d: Option<usize>,
        n: usize,
        n_eff: f64,
        d_rot_sum: Complex64,
        q_rot_sum: f64,
        s_incoh_sum: f64,
        s_gc_sum: f64,
        incoh_81: [f64; STFT_LEN],
        gc_401: [f64; COMP_LEN],
        mb_neff: Vec<f64>,
        mb_rot_sums: Vec<Complex64>,
        mb_zcoh: Vec<Box<[Complex64; STFT_LEN]>>,
    }
    let mut tiers: Vec<TierAcc> = vec![
        ("singleton_d1", 1, Some(1)),
        ("low_d2_3", 2, Some(3)),
        ("medium_d4_10", 4, Some(10)),
        ("dense_d11plus", 11, None),
    ]
    .into_iter()
    .map(|(nm, mn, mx)| TierAcc {
        name: nm.to_string(),
        min_d: mn,
        max_d: mx,
        n: 0,
        n_eff: 0.0,
        d_rot_sum: Complex64::new(0.0, 0.0),
        q_rot_sum: 0.0,
        s_incoh_sum: 0.0,
        s_gc_sum: 0.0,
        incoh_81: [0.0; STFT_LEN],
        gc_401: [0.0; COMP_LEN],
        mb_neff: Vec::new(),
        mb_rot_sums: Vec::new(),
        mb_zcoh: Vec::new(),
    })
    .collect();

    let inv_sc = 1.0 / (stft_core_idx.len().max(1) as f64);
    let inv_sf = 1.0 / (stft_flank_idx.len().max(1) as f64);
    let inv_cc = 1.0 / (comp_core_idx.len().max(1) as f64);
    let inv_cf = 1.0 / (comp_flank_idx.len().max(1) as f64);

    struct ChromMatchedDecomp {
        evs: Vec<(i64, i8, i32, usize)>, // (p_orig, strand, group, raw_d1k)
        mt: crate::matching::MatchedTwinsWeighted,
        tw_starts: Vec<usize>,
        tw_ends: Vec<usize>,
    }

    let mut chrom_data: Vec<Option<ChromMatchedDecomp>> = (0..corpus.chroms.len()).map(|_| None).collect();
    let mut mb_groups: BTreeMap<i64, Vec<(usize, usize)>> = BTreeMap::new();
    let mut ke_sum = 0usize;

    for (ci, evs) in by_c.into_iter().enumerate() {
        if evs.is_empty() {
            continue;
        }
        let k_idx = &corpus.kmer_idx_by_c[ci];
        let pos_vec: Vec<i64> = evs.iter().map(|&(p, _, _, _)| p).collect();
        let match_seed = if cfg.score_twins_as_events {
            cfg.seed.wrapping_add(0xA5A5_5A5A) ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03))
        } else {
            cfg.seed ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03))
        };
        let mt = if cfg.score_twins_as_events {
            k_idx.sample_exchangeable_twin_null(&pos_vec, cfg.k_twins, cfg.d_min, cfg.d_max, match_seed)
        } else {
            k_idx.sample_k_twins_mh(&pos_vec, cfg.k_twins, cfg.d_min, cfg.d_max, match_seed)
        };
        if mt.kept_pos.is_empty() {
            continue;
        }
        let mut tw_starts = Vec::with_capacity(mt.kept_pos.len());
        let mut tw_ends = Vec::with_capacity(mt.kept_pos.len());
        let mut cur = 0usize;
        for (ei, &ln) in mt.lens.iter().enumerate() {
            tw_starts.push(cur);
            cur += ln as usize;
            tw_ends.push(cur);
            let ix = mt.kept_indices[ei];
            // Always bin into original genomic macroblock p_orig (preserves block/domain/donor structure in twin-as-event null)
            let p_orig = evs[ix].0;
            let mb_key = (ci as i64) * 1_000_000 + (p_orig / 10_000);
            mb_groups.entry(mb_key).or_default().push((ci, ei));
            ke_sum += ln as usize;
        }
        chrom_data[ci] = Some(ChromMatchedDecomp {
            evs,
            mt,
            tw_starts,
            tw_ends,
        });
    }

    struct EvItemOut {
        d_rot: Complex64,
        ev_w: f64,
        v_rot: f64,
        d_inc: f64,
        d_gc: f64,
        v_gc: f64,
        raw_d1k: f64,
        grp_id: i32,
    }

    struct DecompFoldAcc {
        rows: Vec<(i64, BlockAcc, Vec<EvItemOut>, [Option<LocalTierChunk>; 4])>,
        tier_incoh_81: Box<[[f64; STFT_LEN]; 4]>,
        tier_gc_401: Box<[[f64; COMP_LEN]; 4]>,
    }

    let mb_jobs: Vec<(i64, Vec<(usize, usize)>)> = mb_groups.into_iter().collect();
    let fold_res = mb_jobs
        .into_par_iter()
        .fold(
            || DecompFoldAcc {
                rows: Vec::new(),
                tier_incoh_81: Box::new([[0.0_f64; STFT_LEN]; 4]),
                tier_gc_401: Box::new([[0.0_f64; COMP_LEN]; 4]),
            },
            |mut acc, (mb_key, items)| {
                let ci_b = (mb_key / 1_000_000) as usize;
                let start_bp = (mb_key % 1_000_000) * 10_000;
                let mut blk = BlockAcc {
                    ci: ci_b,
                    start_bp,
                    n_raw: 0,
                    n_eff: 0.0,
                    raw_d1k_sum: 0,
                    z_rot_sum: Complex64::new(0.0, 0.0),
                    q_rot_sum: 0.0,
                    s2_rot_sum: Complex64::new(0.0, 0.0),
                    dx_sum: [0.0; 7],
                    tw_xtx: [[0.0; 7]; 7],
                    tw_xty: [0.0; 7],
                    z_coh_stft: [Complex64::new(0.0, 0.0); STFT_LEN],
                };
                let mut local_evs = Vec::with_capacity(items.len());
                let mut local_tiers: [Option<LocalTierChunk>; 4] = [None, None, None, None];

                for &(ci, ei) in &items {
                    let seq_b = &corpus.seqb_by_c[ci];
                    let cd = chrom_data[ci].as_ref().unwrap();
                    let ix = cd.mt.kept_indices[ei];
                    let p_eval = cd.mt.kept_pos[ei];
                    let ev_w = cd.mt.ev_weight_sum[ei];
                    let (_p_orig, s_ev, grp_id, d1k) = cd.evs[ix];
                    let st = cd.tw_starts[ei];
                    let en = cd.tw_ends[ei];
                    let tws = &cd.mt.flat_twins[st..en];
                    let tw_ws = &cd.mt.flat_weights[st..en];

                    let ev_out = extract_decomp_window(
                        seq_b, p_eval, s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2, inv_l2,
                        &stft_proj, &w12_lr, &w12_li, &stft_core_idx, &stft_flank_idx, &comp_core_idx,
                        &comp_flank_idx, inv_sc, inv_sf, inv_cc, inv_cf, true,
                    );

                    let tier_i = if d1k <= 1 { 0 } else if d1k <= 3 { 1 } else if d1k <= 10 { 2 } else { 3 };
                    let tr = local_tiers[tier_i].get_or_insert_with(LocalTierChunk::new_boxed);

                    let mut tw_z147_wsum = Complex64::new(0.0, 0.0);
                    let mut tw_q_wsum = 0.0_f64;
                    let mut tw_x_wsum = [0.0_f64; 7];
                    let mut tw_s2_wsum = Complex64::new(0.0, 0.0);
                    let mut tw_inc_wsum = 0.0_f64;
                    let mut tw_gc_wsum = 0.0_f64;
                    let mut tw_zcoh_wsum = [Complex64::new(0.0, 0.0); STFT_LEN];
                    let mut tw_pin_wsum = [0.0_f64; STFT_LEN];
                    let mut tw_gc401_wsum = [0.0_f64; COMP_LEN];

                    let mut w_sq_sum = 0.0_f64;
                    let mut tw_z_raw = Vec::with_capacity(tws.len());
                    let mut tw_gc_raw = Vec::with_capacity(tws.len());

                    for (&tw, &w_ij) in tws.iter().zip(tw_ws.iter()) {
                        let wt = extract_decomp_window(
                            seq_b, tw, s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2, inv_l2,
                            &stft_proj, &w12_lr, &w12_li, &stft_core_idx, &stft_flank_idx,
                            &comp_core_idx, &comp_flank_idx, inv_sc, inv_sf, inv_cc, inv_cf, true,
                        );
                        w_sq_sum += w_ij * w_ij;
                        tw_z147_wsum += wt.z147 * w_ij;
                        tw_q_wsum += wt.q147 * w_ij;
                        for r in 0..7 {
                            tw_x_wsum[r] += wt.x147[r] * w_ij;
                            blk.tw_xty[r] += w_ij * wt.x147[r] * wt.q147;
                            for c in 0..7 {
                                blk.tw_xtx[r][c] += w_ij * wt.x147[r] * wt.x147[c];
                            }
                        }
                        tw_s2_wsum += (wt.z147 * wt.z147) * w_ij;
                        tw_inc_wsum += wt.incoh_cmf * w_ij;
                        tw_gc_wsum += wt.gc_cmf * w_ij;
                        tw_z_raw.push(wt.z147);
                        tw_gc_raw.push(wt.gc_cmf);
                        for g in 0..STFT_LEN {
                            tw_zcoh_wsum[g] += wt.z_coh[g] * w_ij;
                            tw_pin_wsum[g] += wt.p_incoh[g] * w_ij;
                        }
                        for x in 0..COMP_LEN {
                            tw_gc401_wsum[x] += wt.gc_401[x] * w_ij;
                        }
                    }

                    let d_rot = ev_out.z147 * ev_w - tw_z147_wsum;
                    let q_rot = ev_out.q147 * ev_w - tw_q_wsum;
                    let s2_rot = (ev_out.z147 * ev_out.z147) * ev_w - tw_s2_wsum;
                    let d_inc = ev_out.incoh_cmf * ev_w - tw_inc_wsum;
                    let d_gc = ev_out.gc_cmf * ev_w - tw_gc_wsum;

                    let kf = tws.len() as f64;
                    let v_rot = if tws.len() >= 2 {
                        let mz = tw_z_raw.iter().copied().sum::<Complex64>() / kf;
                        let ss: f64 = tw_z_raw.iter().map(|&z| (z - mz).norm_sqr()).sum();
                        let s2 = ss / ((tws.len() - 1) as f64);
                        (ev_w * ev_w + w_sq_sum) * 0.5 * s2
                    } else {
                        ev_w * ev_w * ev_out.z147.norm_sqr().max(1e-6)
                    };
                    let v_gc = if tws.len() >= 2 {
                        let mg = tw_gc_raw.iter().sum::<f64>() / kf;
                        let ss: f64 = tw_gc_raw.iter().map(|&v| (v - mg) * (v - mg)).sum();
                        let s2 = ss / ((tws.len() - 1) as f64);
                        (ev_w * ev_w + w_sq_sum) * s2
                    } else {
                        ev_w * ev_w * 0.05
                    };

                    blk.n_raw += 1;
                    blk.n_eff += ev_w;
                    blk.raw_d1k_sum += d1k;
                    blk.z_rot_sum += d_rot;
                    blk.q_rot_sum += q_rot;
                    blk.s2_rot_sum += s2_rot;
                    for r in 0..7 {
                        blk.dx_sum[r] += ev_w * ev_out.x147[r] - tw_x_wsum[r];
                    }
                    let t_incoh = &mut acc.tier_incoh_81[tier_i];
                    let t_gc = &mut acc.tier_gc_401[tier_i];
                    for g in 0..STFT_LEN {
                        let dz = ev_out.z_coh[g] * ev_w - tw_zcoh_wsum[g];
                        blk.z_coh_stft[g] += dz;
                        tr.mb_zcoh[g] += dz;
                        t_incoh[g] += ev_out.p_incoh[g] * ev_w - tw_pin_wsum[g];
                    }
                    for x in 0..COMP_LEN {
                        t_gc[x] += ev_out.gc_401[x] * ev_w - tw_gc401_wsum[x];
                    }
                    tr.n_raw += 1;
                    tr.n_eff += ev_w;
                    tr.d_rot_sum += d_rot;
                    tr.q_rot_sum += q_rot;
                    tr.s_incoh_sum += d_inc;
                    tr.s_gc_sum += d_gc;

                    local_evs.push(EvItemOut {
                        d_rot,
                        ev_w,
                        v_rot,
                        d_inc,
                        d_gc,
                        v_gc,
                        raw_d1k: d1k as f64,
                        grp_id,
                    });
                }

                acc.rows.push((mb_key, blk, local_evs, local_tiers));
                acc
            },
        )
        .reduce(
            || DecompFoldAcc {
                rows: Vec::new(),
                tier_incoh_81: Box::new([[0.0_f64; STFT_LEN]; 4]),
                tier_gc_401: Box::new([[0.0_f64; COMP_LEN]; 4]),
            },
            |mut a, b| {
                a.rows.extend(b.rows);
                for ti in 0..4 {
                    for g in 0..STFT_LEN {
                        a.tier_incoh_81[ti][g] += b.tier_incoh_81[ti][g];
                    }
                    for x in 0..COMP_LEN {
                        a.tier_gc_401[ti][x] += b.tier_gc_401[ti][x];
                    }
                }
                a
            },
        );

    let mut block_outputs = fold_res.rows;
    block_outputs.sort_unstable_by_key(|row| row.0);
    for ti in 0..4 {
        tiers[ti].incoh_81 = fold_res.tier_incoh_81[ti];
        tiers[ti].gc_401 = fold_res.tier_gc_401[ti];
    }

    let mut blocks: Vec<BlockAcc> = Vec::with_capacity(block_outputs.len());
    let mut ev_d_rot: Vec<Complex64> = Vec::new();
    let mut ev_w: Vec<f64> = Vec::new();
    let mut ev_v_rot: Vec<f64> = Vec::new();
    let mut ev_incoh: Vec<f64> = Vec::new();
    let mut ev_gc: Vec<f64> = Vec::new();
    let mut ev_v_gc: Vec<f64> = Vec::new();
    let mut ev_block: Vec<usize> = Vec::new();
    let mut ev_raw_d1k: Vec<f64> = Vec::new();
    let mut ev_group: Vec<i32> = Vec::new();
    let mut xtx = [[0.0_f64; 7]; 7];
    let mut xty = [0.0_f64; 7];
    let mut dx_tot = [0.0_f64; 7];

    for (_mb_key, blk, levs, ltiers) in block_outputs {
        let bi = blocks.len();
        for r in 0..7 {
            xty[r] += blk.tw_xty[r];
            dx_tot[r] += blk.dx_sum[r];
            for c in 0..7 {
                xtx[r][c] += blk.tw_xtx[r][c];
            }
        }
        blocks.push(blk);
        for e in levs {
            ev_d_rot.push(e.d_rot);
            ev_w.push(e.ev_w);
            ev_v_rot.push(e.v_rot);
            ev_incoh.push(e.d_inc);
            ev_gc.push(e.d_gc);
            ev_v_gc.push(e.v_gc);
            ev_block.push(bi);
            ev_raw_d1k.push(e.raw_d1k);
            ev_group.push(e.grp_id);
        }
        for (ti, opt_lt) in ltiers.into_iter().enumerate() {
            if let Some(lt) = opt_lt {
                let tr = &mut tiers[ti];
                tr.n += lt.n_raw;
                tr.n_eff += lt.n_eff;
                tr.d_rot_sum += lt.d_rot_sum;
                tr.q_rot_sum += lt.q_rot_sum;
                tr.s_incoh_sum += lt.s_incoh_sum;
                tr.s_gc_sum += lt.s_gc_sum;
                tr.mb_neff.push(lt.n_eff);
                tr.mb_rot_sums.push(lt.d_rot_sum);
                tr.mb_zcoh.push(lt.mb_zcoh);
            }
        }
    }

    let n_ev = ev_d_rot.len();
    let b = blocks.len();
    let n_b_vec: Vec<f64> = blocks.iter().map(|blk| blk.n_eff).collect();
    let n_tot: f64 = n_b_vec.iter().sum();
    if b < 10 || n_ev < 50 || n_tot <= 1.0 {
        return empty_decomp(n_in, n_valid, n_thinned, &format!("Too few matched events/blocks (n={n_ev}, B={b})."));
    }
    let k_eff_mean = (ke_sum as f64) / (n_ev as f64);

    // 2-fold alternating 100-kb domain cross-fitted rotational projection c_rot_i & orthogonal c_rot_orth_i
    let z_tot: Complex64 = blocks.iter().map(|blk| blk.z_rot_sum).sum();
    let z_mean_tot = z_tot / n_tot;
    let mut folds: Vec<usize> = blocks
        .iter()
        .map(|blk| ((blk.start_bp / 100_000) & 1) as usize)
        .collect();
    let n_fold0 = folds.iter().filter(|&&f| f == 0).count();
    if n_fold0 == 0 || n_fold0 == b {
        for (bi, f) in folds.iter_mut().enumerate() {
            *f = bi & 1;
        }
    }
    let mut z_fold = [Complex64::new(0.0, 0.0); 2];
    for (bi, blk) in blocks.iter().enumerate() {
        z_fold[folds[bi]] += blk.z_rot_sum;
    }
    let unit_dir = |z: Complex64| -> Complex64 {
        let nm = z.norm();
        if nm > 1e-18 { z / nm } else { Complex64::new(1.0, 0.0) }
    };
    let u_fold = [unit_dir(z_fold[1]), unit_dir(z_fold[0])];
    let mut ev_c_rot = vec![0.0_f64; n_ev];
    let mut b_rot_orth_mean = vec![0.0_f64; b];
    for i in 0..n_ev {
        let bi = ev_block[i];
        let u_half = u_fold[folds[bi]];
        let prod = ev_d_rot[i] * u_half.conj();
        ev_c_rot[i] = prod.re;
        b_rot_orth_mean[bi] += prod.im;
    }
    for bi in 0..b {
        b_rot_orth_mean[bi] /= blocks[bi].n_eff.max(1e-12);
    }

    let b_chrom_vec: Vec<usize> = blocks.iter().map(|blk| blk.ci).collect();
    let b_start_vec: Vec<i64> = blocks.iter().map(|blk| blk.start_bp).collect();

    // Run unified null-calibrated decomposition across rot_a1 & q1_gc; q1_incoh reports pooled summary only (Steer 53c)
    let (mut rot_a1, b_c_rot_mean, b_z_rot) = analyze_scalar_channel(
        "rot_a1",
        &ev_c_rot,
        &ev_w,
        &ev_v_rot,
        &ev_block,
        &n_b_vec,
        &b_chrom_vec,
        &b_start_vec,
        &corpus.chroms,
        &ev_raw_d1k,
        cfg.n_perm,
        cfg.n_perm_spatial,
        cfg.seed + 101,
    );
    // Steer 62(e): account for cross-fit unit-direction estimation variance in rot_a1.pooled_se
    let n_cf_boot = 200usize;
    let cf_boots: Vec<f64> = (0..n_cf_boot)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(
                cfg.seed.wrapping_add(19_000_003) ^ ((bi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            let mut zf = [Complex64::new(0.0, 0.0); 2];
            let mut nf = [0.0_f64; 2];
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                let f = folds[ix];
                zf[f] += blocks[ix].z_rot_sum;
                nf[f] += blocks[ix].n_eff;
            }
            let ub0 = unit_dir(zf[1]);
            let ub1 = unit_dir(zf[0]);
            let num = (zf[0] * ub0.conj()).re + (zf[1] * ub1.conj()).re;
            num / (nf[0] + nf[1]).max(1.0)
        })
        .collect();
    let cf_mean = cf_boots.iter().sum::<f64>() / (n_cf_boot as f64);
    let cf_se = (cf_boots.iter().map(|&v| (v - cf_mean) * (v - cf_mean)).sum::<f64>()
        / ((n_cf_boot - 1).max(1) as f64))
        .sqrt()
        .max(1e-18);
    rot_a1.pooled_se = cf_se;
    rot_a1.pooled_z = rot_a1.pooled_mean / cf_se;
    let mut b_inc_sum = vec![0.0_f64; b];
    for i in 0..n_ev {
        b_inc_sum[ev_block[i]] += ev_incoh[i];
    }
    let inc_mu = ev_incoh.iter().sum::<f64>() / n_tot;
    let inc_se = {
        let ss: f64 = b_inc_sum.iter().zip(n_b_vec.iter()).map(|(&s, &nb)| { let r = s - nb * inc_mu; r * r }).sum();
        (ss / (n_tot * n_tot)).sqrt().max(1e-18)
    };
    let b_c_inc_mean: Vec<f64> = b_inc_sum.iter().zip(n_b_vec.iter()).map(|(&s, &nb)| s / nb.max(1e-12)).collect();
    let q1_incoh_pooled = ScalarPooledSummary {
        channel: "q1_incoh".to_string(),
        n_events: n_ev,
        n_blocks: b,
        pooled_mean: inc_mu,
        pooled_se: inc_se,
        pooled_z: inc_mu / inc_se,
    };
    let (q1_gc, b_c_gc_mean, b_z_gc) = analyze_scalar_channel(
        "q1_gc",
        &ev_gc,
        &ev_w,
        &ev_v_gc,
        &ev_block,
        &n_b_vec,
        &b_chrom_vec,
        &b_start_vec,
        &corpus.chroms,
        &ev_raw_d1k,
        cfg.n_perm,
        cfg.n_perm_spatial,
        cfg.seed + 303,
    );

    // Leave-one-block-out p_coh_cmf per block (measures exact contribution of block b to leave-one-out p_coh)
    let mut sum_zcoh = [Complex64::new(0.0, 0.0); STFT_LEN];
    let mut sum_zcoh_nsq = [0.0_f64; STFT_LEN];
    for blk in &blocks {
        for g in 0..STFT_LEN {
            sum_zcoh[g] += blk.z_coh_stft[g];
            sum_zcoh_nsq[g] += blk.z_coh_stft[g].norm_sqr();
        }
    }
    let n_sq_sum: f64 = n_b_vec.iter().map(|&v| v * v).sum();
    let denom_all = (n_tot * n_tot - n_sq_sum).max(1.0);
    let mut full_pcoh_cmf = 0.0_f64;
    for &g in &stft_core_idx {
        full_pcoh_cmf += ((sum_zcoh[g].norm_sqr() - sum_zcoh_nsq[g]) / denom_all) * inv_sc;
    }
    for &g in &stft_flank_idx {
        full_pcoh_cmf -= ((sum_zcoh[g].norm_sqr() - sum_zcoh_nsq[g]) / denom_all) * inv_sf;
    }
    let mut b_c_pcoh = vec![0.0_f64; b];
    for bi in 0..b {
        let nb = n_b_vec[bi];
        let no = n_tot - nb;
        let denom_o = (no * no - (n_sq_sum - nb * nb)).max(1.0);
        let mut loo_v = 0.0_f64;
        for &g in &stft_core_idx {
            let zo = sum_zcoh[g] - blocks[bi].z_coh_stft[g];
            let sn = sum_zcoh_nsq[g] - blocks[bi].z_coh_stft[g].norm_sqr();
            loo_v += ((zo.norm_sqr() - sn) / denom_o) * inv_sc;
        }
        for &g in &stft_flank_idx {
            let zo = sum_zcoh[g] - blocks[bi].z_coh_stft[g];
            let sn = sum_zcoh_nsq[g] - blocks[bi].z_coh_stft[g].norm_sqr();
            loo_v -= ((zo.norm_sqr() - sn) / denom_o) * inv_sf;
        }
        // Scaled block leave-one-out influence (positive => block increases p_coh_cmf)
        b_c_pcoh[bi] = (full_pcoh_cmf - loo_v) * (n_tot / nb.max(1.0));
    }
    let pcoh_sd = {
        let m = b_c_pcoh.iter().sum::<f64>() / (b as f64);
        (b_c_pcoh.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / ((b - 1).max(1) as f64)).sqrt()
    };

    // Rotational cancellation + axial 2phi test (bit-packed 64-bit Rademacher, centered SE & M-estimator Var(beta))
    let rademacher_c = |vals: &[Complex64], n_p: usize, sd_seed: u64| -> (f64, f64, f64, f64) {
        let s_obs: Complex64 = vals.iter().sum();
        let mean_c = s_obs / n_tot;
        let var_c: f64 = vals
            .iter()
            .zip(n_b_vec.iter())
            .map(|(z, &nb)| (*z - mean_c * nb).norm_sqr())
            .sum::<f64>()
            / (n_tot * n_tot);
        let z_stat = mean_c.norm() / var_c.max(1e-24).sqrt();
        let abs_o = mean_c.norm();
        let p_tiles: Vec<usize> = (0..n_p).step_by(64).collect();
        let ge: usize = p_tiles
            .into_par_iter()
            .map(|p0| {
                let t_cnt = (n_p - p0).min(64);
                let mut rng = ChaCha8Rng::seed_from_u64(
                    sd_seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                let mut sz = [Complex64::new(0.0, 0.0); 64];
                for &z in vals {
                    let mask = rng.next_u64();
                    for ti in 0..t_cnt {
                        if ((mask >> ti) & 1) == 1 { sz[ti] += z; } else { sz[ti] -= z; }
                    }
                }
                let mut cnt = 0usize;
                for ti in 0..t_cnt {
                    if (sz[ti] / n_tot).norm() >= abs_o - 1e-18 { cnt += 1; }
                }
                cnt
            })
            .sum();
        let p_v = ((1 + ge) as f64) / ((n_p + 1) as f64);
        (mean_c.norm(), wrap_deg(mean_c.arg().to_degrees()), z_stat, p_v)
    };
    let z_rot_blocks: Vec<Complex64> = blocks.iter().map(|blk| blk.z_rot_sum).collect();
    let (_coh_a_rad, _coh_deg_rad, _coh_z_rad, coh_p) = rademacher_c(&z_rot_blocks, cfg.n_perm.max(1), cfg.seed + 403);
    let s2_blocks: Vec<Complex64> = blocks.iter().map(|blk| blk.s2_rot_sum).collect();
    let (axial_2phi_amp, axial_2phi_deg, axial_2phi_z, axial_2phi_p) = rademacher_c(&s2_blocks, cfg.n_perm.max(1), cfg.seed + 404);

    let q_blocks: Vec<f64> = blocks.iter().map(|blk| blk.q_rot_sum).collect();
    let q_sum_obs: f64 = q_blocks.iter().sum();
    let incoh_q_mean = q_sum_obs / n_tot;
    let incoh_q_se = (q_blocks
        .iter()
        .zip(n_b_vec.iter())
        .map(|(&v, &nb)| { let r = v - nb * incoh_q_mean; r * r })
        .sum::<f64>()
        / (n_tot * n_tot))
        .sqrt()
        .max(1e-18);
    let incoh_q_z = incoh_q_mean / incoh_q_se;
    let n_pq = cfg.n_perm.max(1);
    let rademacher_scalar = |vals: &[f64], mean_obs: f64, sd_seed: u64| -> f64 {
        let p_tiles: Vec<usize> = (0..n_pq).step_by(64).collect();
        let ge: usize = p_tiles
            .into_par_iter()
            .map(|p0| {
                let t_cnt = (n_pq - p0).min(64);
                let mut rng = ChaCha8Rng::seed_from_u64(
                    sd_seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                let mut sums = [0.0_f64; 64];
                for &v in vals {
                    let mask = rng.next_u64();
                    for ti in 0..t_cnt {
                        if ((mask >> ti) & 1) == 1 { sums[ti] += v; } else { sums[ti] -= v; }
                    }
                }
                let mut cnt = 0usize;
                for ti in 0..t_cnt {
                    if (sums[ti] / n_tot).abs() >= mean_obs.abs() - 1e-18 { cnt += 1; }
                }
                cnt
            })
            .sum();
        ((1 + ge) as f64) / ((n_pq + 1) as f64)
    };
    let incoh_q_p = rademacher_scalar(&q_blocks, incoh_q_mean, cfg.seed.wrapping_add(505));

    // Composition-adjusted q_rot (Steer 54b + Stats Fix #5): 7-feature twin OLS + exact M-estimator Var(beta) sandwich SE
    let (beta_q, xtx_inv) = solve_7x7_ols_and_inv(&xtx, &xty);
    let mut c_vec = [0.0_f64; 7];
    for r in 0..7 {
        let mut s = 0.0_f64;
        for c in 0..7 {
            s += xtx_inv[r][c] * dx_tot[c]; // xtx_inv * (n_tot * delta_x_bar)
        }
        c_vec[r] = s;
    }
    let mut q_adj_blocks = vec![0.0_f64; b];
    for bi in 0..b {
        let blk = &blocks[bi];
        let mut b_dot_dx = 0.0_f64;
        for r in 0..7 {
            b_dot_dx += beta_q[r] * blk.dx_sum[r];
        }
        let mut c_dot_res = 0.0_f64;
        for r in 0..7 {
            let mut xb = 0.0_f64;
            for c in 0..7 {
                xb += blk.tw_xtx[r][c] * beta_q[c];
            }
            c_dot_res += c_vec[r] * (blk.tw_xty[r] - xb);
        }
        q_adj_blocks[bi] = blk.q_rot_sum - b_dot_dx - c_dot_res;
    }
    let incoh_q_comp_adj_mean = q_adj_blocks.iter().sum::<f64>() / n_tot;
    let incoh_q_comp_adj_se = (q_adj_blocks
        .iter()
        .zip(n_b_vec.iter())
        .map(|(&v, &nb)| { let r = v - nb * incoh_q_comp_adj_mean; r * r })
        .sum::<f64>()
        / (n_tot * n_tot))
        .sqrt()
        .max(1e-18);
    let incoh_q_comp_adj_z = incoh_q_comp_adj_mean / incoh_q_comp_adj_se;
    let incoh_q_comp_adj_p = rademacher_scalar(&q_adj_blocks, incoh_q_comp_adj_mean, cfg.seed.wrapping_add(606));

    let coh_amp_f0 = z_mean_tot.norm();
    let coh_phi_deg = wrap_deg(z_mean_tot.arg().to_degrees());
    let coh_power_f0 = z_mean_tot.norm_sqr();
    let coh_power_norm = (coh_amp_f0 * inv_l2[0]) * (coh_amp_f0 * inv_l2[0]);
    let coh_mag_se_ratio = coh_amp_f0
        / (blocks
            .iter()
            .zip(n_b_vec.iter())
            .map(|(blk, &nb)| (blk.z_rot_sum - z_mean_tot * nb).norm_sqr())
            .sum::<f64>()
            / (n_tot * n_tot))
            .sqrt()
            .max(1e-18);
    let coh_to_incoh_ratio = if incoh_q_mean > 1e-12 { coh_power_norm / incoh_q_mean } else { 0.0 };
    let coh_to_incoh_comp_adj_ratio = if incoh_q_comp_adj_mean > 1e-12 { coh_power_norm / incoh_q_comp_adj_mean } else { 0.0 };

    // Density tier profiles
    let mut density_tiers = Vec::with_capacity(4);
    for tr in tiers {
        let nt = tr.n_eff;
        if tr.n < 25 || tr.mb_rot_sums.len() < 5 || nt <= 1.0 {
            density_tiers.push(DensityTierProfile {
                tier_name: tr.name,
                min_raw_1kb: tr.min_d,
                max_raw_1kb: tr.max_d,
                n_events: tr.n,
                n_blocks: tr.mb_rot_sums.len(),
                rot_amp_f0: 0.0,
                rot_phi_deg: 0.0,
                rot_snr_z: 0.0,
                rot_incoh_q_mean: 0.0,
                q1_p_coh_cmf: 0.0,
                q1_incoh_cmf: 0.0,
                q1_gc_cmf: 0.0,
                x_stft: x_stft.clone(),
                p_coh_81: vec![0.0; STFT_LEN],
                delta_p_incoh_81: vec![0.0; STFT_LEN],
                delta_gc_smooth15_81: vec![0.0; STFT_LEN],
            });
            continue;
        }
        let d_bar = tr.d_rot_sum / nt;
        let rot_v: f64 = tr
            .mb_rot_sums
            .iter()
            .zip(tr.mb_neff.iter())
            .map(|(&zs, &nb)| (zs - d_bar * nb).norm_sqr())
            .sum::<f64>()
            / (nt * nt);
        let nsq_t: f64 = tr.mb_neff.iter().map(|&v| v * v).sum();
        let denom_t = (nt * nt - nsq_t).max(1.0);
        let mut pcoh_t = vec![0.0_f64; STFT_LEN];
        for g in 0..STFT_LEN {
            let mut sz = Complex64::new(0.0, 0.0);
            let mut sn = 0.0_f64;
            for zarr in &tr.mb_zcoh {
                sz += zarr[g];
                sn += zarr[g].norm_sqr();
            }
            pcoh_t[g] = (sz.norm_sqr() - sn) / denom_t;
        }
        let p_coh_cmf_t = stft_core_idx.iter().map(|&i| pcoh_t[i]).sum::<f64>() * inv_sc
            - stft_flank_idx.iter().map(|&i| pcoh_t[i]).sum::<f64>() * inv_sf;
        let incoh_81: Vec<f64> = tr.incoh_81.iter().map(|&v| v / nt).collect();
        let gc_401: Vec<f64> = tr.gc_401.iter().map(|&v| v / nt).collect();
        let gc_sm = boxcar_smooth(&gc_401, 7);
        let gc_81: Vec<f64> = (0..STFT_LEN).map(|g| gc_sm[g * STFT_STEP]).collect();
        let incoh_cmf_t = tr.s_incoh_sum / nt;
        let gc_cmf_t = tr.s_gc_sum / nt;
        density_tiers.push(DensityTierProfile {
            tier_name: tr.name,
            min_raw_1kb: tr.min_d,
            max_raw_1kb: tr.max_d,
            n_events: tr.n,
            n_blocks: tr.mb_rot_sums.len(),
            rot_amp_f0: d_bar.norm(),
            rot_phi_deg: wrap_deg(d_bar.arg().to_degrees()),
            rot_snr_z: d_bar.norm() / rot_v.max(1e-24).sqrt(),
            rot_incoh_q_mean: tr.q_rot_sum / nt,
            q1_p_coh_cmf: p_coh_cmf_t,
            q1_incoh_cmf: incoh_cmf_t,
            q1_gc_cmf: gc_cmf_t,
            x_stft: x_stft.clone(),
            p_coh_81: pcoh_t,
            delta_p_incoh_81: incoh_81,
            delta_gc_smooth15_81: gc_81,
        });
    }

    // Optional donor / group heterogeneity summary (Steer 69b: in-place 10-kb block-level Rademacher sign-flips)
    let donor_summary = if groups_by_c.is_some() {
        let mut by_g_clust: BTreeMap<i32, BTreeMap<usize, (f64, f64)>> = BTreeMap::new();
        let mut tot_g_sum = 0.0_f64;
        let mut tot_g_eff = 0.0_f64;
        let mut tot_g_ev = 0usize;
        for i in 0..n_ev {
            if ev_group[i] >= 0 {
                let e = by_g_clust.entry(ev_group[i]).or_default().entry(ev_block[i]).or_insert((0.0, 0.0));
                e.0 += ev_c_rot[i];
                e.1 += ev_w[i];
                tot_g_sum += ev_c_rot[i];
                tot_g_eff += ev_w[i];
                tot_g_ev += 1;
            }
        }
        if by_g_clust.len() >= 5 && tot_g_ev >= 20 && tot_g_eff > 1.0 {
            let gd = by_g_clust.len();
            let g_mu = tot_g_sum / tot_g_eff;
            let mut g_sums: Vec<(f64, f64)> = Vec::with_capacity(gd);
            let mut block_map: BTreeMap<usize, usize> = BTreeMap::new();
            let mut donor_cells: Vec<(f64, Vec<(usize, f64)>)> = Vec::with_capacity(gd);
            let mut c_cnt = 0usize;
            let mut tot_c_var_num = 0.0_f64;
            for bmap in by_g_clust.values() {
                let mut gs = 0.0_f64;
                let mut gn = 0.0_f64;
                let mut cells: Vec<(usize, f64)> = Vec::with_capacity(bmap.len());
                for (&blk_id, &(csum, cn)) in bmap {
                    gs += csum;
                    gn += cn;
                    let dc = csum - cn * g_mu;
                    let next_idx = block_map.len();
                    let b_idx = *block_map.entry(blk_id).or_insert(next_idx);
                    cells.push((b_idx, dc));
                    c_cnt += 1;
                    tot_c_var_num += (dc * dc) / cn.max(1e-6);
                }
                g_sums.push((gs, gn));
                donor_cells.push((gn, cells));
            }
            let n_uniq_blk = block_map.len().max(1);
            let c_var = (tot_c_var_num / (c_cnt.max(1) as f64)).max(1e-18);
            let mut q_g = 0.0_f64;
            for &(s, ng) in &g_sums {
                let d = s / ng.max(1e-6) - g_mu;
                q_g += (ng / c_var) * d * d;
            }
            let df_g = (gd - 1).max(1) as f64;
            let i2_g = if q_g > df_g { 100.0 * (q_g - df_g) / q_g } else { 0.0 };
            let gt_abs = tot_g_sum.abs().max(1e-12);
            let gsgn = if tot_g_sum >= 0.0 { 1.0 } else { -1.0 };
            g_sums.sort_by(|a, b| (b.0 * gsgn).total_cmp(&(a.0 * gsgn)));
            let k10_g = ((gd as f64) * 0.10).ceil().max(1.0) as usize;
            let t10_g = g_sums[..k10_g.min(gd)].iter().map(|&(s, _)| s * gsgn).sum::<f64>() / gt_abs;

            let n_pd = cfg.donor_n_perm.max(1);
            let ge_g: usize = (0..n_pd)
                .into_par_iter()
                .map(|pi| {
                    let mut rng = ChaCha8Rng::seed_from_u64(
                        cfg.seed.wrapping_add(777) ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                    );
                    let mut signs = Vec::with_capacity(n_uniq_blk);
                    for _ in 0..n_uniq_blk {
                        signs.push(if rng.gen::<bool>() { 1.0_f64 } else { -1.0_f64 });
                    }
                    let mut donor_ps = Vec::with_capacity(gd);
                    let mut tot_ps = 0.0_f64;
                    for (gn, cells) in &donor_cells {
                        let mut ps = 0.0_f64;
                        for &(b_idx, dc) in cells {
                            ps += signs[b_idx] * dc;
                        }
                        tot_ps += ps;
                        donor_ps.push((ps, *gn));
                    }
                    let g_mu_p = tot_ps / tot_g_eff.max(1e-12);
                    let mut pq = 0.0_f64;
                    for (ps, gn) in donor_ps {
                        let d = ps / gn.max(1e-6) - g_mu_p;
                        pq += (gn / c_var) * d * d;
                    }
                    usize::from(pq >= q_g - 1e-12)
                })
                .sum();
            let p_floor = 1.0 / ((n_pd + 1) as f64);
            Some(DonorDecompositionSummary {
                n_donors: gd,
                n_block_clusters: c_cnt,
                n_perm_donor: n_pd,
                p_donor_perm_floor: p_floor,
                top10_share: t10_g,
                i2_pct: i2_g,
                p_donor_het: ((1 + ge_g) as f64) * p_floor,
            })
        } else {
            None
        }
    } else {
        None
    };

    let macro_blocks: Vec<MacroBlockSummary> = if cfg.include_macro_blocks {
        (0..b)
            .map(|bi| MacroBlockSummary {
                chrom: corpus.chroms[blocks[bi].ci].clone(),
                block_start_bp: blocks[bi].start_bp,
                n_events: blocks[bi].n_raw,
                n_eff: blocks[bi].n_eff,
                mean_raw_density_1kb: (blocks[bi].raw_d1k_sum as f64) / (blocks[bi].n_raw.max(1) as f64),
                c_rot: b_c_rot_mean[bi],
                c_rot_orth: b_rot_orth_mean[bi],
                z_rot_re: blocks[bi].z_rot_sum.re / blocks[bi].n_eff.max(1e-12),
                z_rot_im: blocks[bi].z_rot_sum.im / blocks[bi].n_eff.max(1e-12),
                z_rot: b_z_rot[bi],
                q_incoh: blocks[bi].q_rot_sum / blocks[bi].n_eff.max(1e-12),
                q_incoh_comp_adj: q_adj_blocks[bi] / blocks[bi].n_eff.max(1e-12),
                c_incoh: b_c_inc_mean[bi],
                c_gc: b_c_gc_mean[bi],
                z_gc: b_z_gc[bi],
                c_pcoh_cmf: b_c_pcoh[bi],
            })
            .collect()
    } else {
        Vec::new()
    };

    DecompositionResult {
        n_input: n_in,
        n_valid_whole501bp: n_valid,
        n_thinned,
        n_matched_pairs: n_ev,
        n_blocks: b,
        k_eff_mean,
        rot_cancellation: RotationalCancellationSummary {
            coh_amp_f0,
            coh_phi_deg,
            coh_mag_se_ratio,
            coh_p,
            coh_power_f0,
            incoh_q_mean,
            incoh_q_se,
            incoh_q_z,
            incoh_q_p,
            incoh_q_comp_adj_mean,
            incoh_q_comp_adj_se,
            incoh_q_comp_adj_z,
            incoh_q_comp_adj_p,
            coh_to_incoh_ratio,
            coh_to_incoh_comp_adj_ratio,
            axial_2phi_amp,
            axial_2phi_deg,
            axial_2phi_z,
            axial_2phi_p,
        },
        rot_a1,
        q1_incoh_pooled,
        q1_gc,
        q1_pcoh_cmf_mean: full_pcoh_cmf,
        q1_pcoh_cmf_block_sd: pcoh_sd,
        density_tiers,
        donor_summary,
        macro_blocks,
        warning: None,
    }
}

/// Paired block-level comparison between two decomposition outputs on shared 10-kb macroblocks (Steer 54a).
pub fn compare_decomposition_macroblocks(
    blocks_a: &[MacroBlockSummary],
    blocks_b: &[MacroBlockSummary],
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> DecompositionPairComparison {
    let mut map: BTreeMap<(&str, i64), (Option<&MacroBlockSummary>, Option<&MacroBlockSummary>)> = BTreeMap::new();
    for m in blocks_a {
        map.entry((m.chrom.as_str(), m.block_start_bp)).or_insert((None, None)).0 = Some(m);
    }
    for m in blocks_b {
        map.entry((m.chrom.as_str(), m.block_start_bp)).or_insert((None, None)).1 = Some(m);
    }
    let aligned: Vec<(Option<&MacroBlockSummary>, Option<&MacroBlockSummary>)> = map.into_values().collect();
    let u_cnt = aligned.len();
    let zero = ScalarReadout { estimate: 0.0, se: 0.0, z_score: 0.0, p_two_sided: 1.0, ci95: [0.0, 0.0] };
    if blocks_a.is_empty() || blocks_b.is_empty() || u_cnt < 5 {
        return DecompositionPairComparison {
            n_blocks_a: blocks_a.len(),
            n_blocks_b: blocks_b.len(),
            incoh_q_diff: zero.clone(),
            incoh_q_comp_adj_diff: zero.clone(),
            rot_c_diff: zero.clone(),
            rot_complex_diff_mag: zero.clone(),
            rot_phase_diff_deg: 0.0,
            c_gc_diff: zero,
        };
    }

    let mut na_tot = 0.0_f64;
    let mut nb_tot = 0.0_f64;
    let (mut sqa, mut sqadja, mut srota, mut sgca) = (0.0, 0.0, 0.0, 0.0);
    let (mut sqb, mut sqadjb, mut srotb, mut sgcb) = (0.0, 0.0, 0.0, 0.0);
    let mut sza = Complex64::new(0.0, 0.0);
    let mut szb = Complex64::new(0.0, 0.0);
    for m in blocks_a {
        let w = m.n_eff;
        na_tot += w;
        sqa += w * m.q_incoh;
        sqadja += w * m.q_incoh_comp_adj;
        srota += w * m.c_rot;
        sgca += w * m.c_gc;
        sza += Complex64::new(m.z_rot_re, m.z_rot_im) * w;
    }
    for m in blocks_b {
        let w = m.n_eff;
        nb_tot += w;
        sqb += w * m.q_incoh;
        sqadjb += w * m.q_incoh_comp_adj;
        srotb += w * m.c_rot;
        sgcb += w * m.c_gc;
        szb += Complex64::new(m.z_rot_re, m.z_rot_im) * w;
    }
    na_tot = na_tot.max(1.0);
    nb_tot = nb_tot.max(1.0);
    let est_qa = sqa / na_tot; let est_qb = sqb / nb_tot; let obs_q = est_qa - est_qb;
    let est_qaa = sqadja / na_tot; let est_qab = sqadjb / nb_tot; let obs_qa = est_qaa - est_qab;
    let est_ra = srota / na_tot; let est_rb = srotb / nb_tot; let obs_r = est_ra - est_rb;
    let est_ga = sgca / na_tot; let est_gb = sgcb / nb_tot; let obs_g = est_ga - est_gb;
    let z_mean_a = sza / na_tot;
    let z_mean_b = szb / nb_tot;
    let obs_dz_mag = (z_mean_a - z_mean_b).norm();
    let rot_phase_diff_deg = if z_mean_a.norm() > 1e-18 && z_mean_b.norm() > 1e-18 {
        wrap_deg((z_mean_a * z_mean_b.conj()).arg().to_degrees())
    } else {
        0.0
    };

    let mut d_q = vec![0.0_f64; u_cnt];
    let mut d_qa = vec![0.0_f64; u_cnt];
    let mut d_r = vec![0.0_f64; u_cnt];
    let mut d_dz = vec![Complex64::new(0.0, 0.0); u_cnt];
    let mut d_g = vec![0.0_f64; u_cnt];
    for (u, &(ao, bo)) in aligned.iter().enumerate() {
        if let Some(ma) = ao {
            let wa = ma.n_eff;
            d_q[u] += wa * (ma.q_incoh - est_qa) / na_tot;
            d_qa[u] += wa * (ma.q_incoh_comp_adj - est_qaa) / na_tot;
            d_r[u] += wa * (ma.c_rot - est_ra) / na_tot;
            d_dz[u] += (Complex64::new(ma.z_rot_re, ma.z_rot_im) - z_mean_a) * (wa / na_tot);
            d_g[u] += wa * (ma.c_gc - est_ga) / na_tot;
        }
        if let Some(mb) = bo {
            let wb = mb.n_eff;
            d_q[u] -= wb * (mb.q_incoh - est_qb) / nb_tot;
            d_qa[u] -= wb * (mb.q_incoh_comp_adj - est_qab) / nb_tot;
            d_r[u] -= wb * (mb.c_rot - est_rb) / nb_tot;
            d_dz[u] -= (Complex64::new(mb.z_rot_re, mb.z_rot_im) - z_mean_b) * (wb / nb_tot);
            d_g[u] -= wb * (mb.c_gc - est_gb) / nb_tot;
        }
    }
    let se_q = d_q.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();
    let se_qa = d_qa.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();
    let se_r = d_r.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();
    let se_dz = d_dz.iter().map(|z| z.norm_sqr()).sum::<f64>().max(1e-24).sqrt();
    let se_g = d_g.iter().map(|&v| v * v).sum::<f64>().max(1e-24).sqrt();

    let n_p = n_perm.max(1);
    let p_tiles: Vec<usize> = (0..n_p).step_by(64).collect();
    let (ge_q, ge_qa, ge_r, ge_dz, ge_g) = p_tiles
        .into_par_iter()
        .map(|p0| {
            let t_cnt = (n_p - p0).min(64);
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ ((p0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let (mut sq, mut sqa, mut sr, mut sg) = ([0.0_f64; 64], [0.0_f64; 64], [0.0_f64; 64], [0.0_f64; 64]);
            let mut sdz = [Complex64::new(0.0, 0.0); 64];
            for u in 0..u_cnt {
                let mask = rng.next_u64();
                let (vq, vqa, vr, vdz, vg) = (d_q[u], d_qa[u], d_r[u], d_dz[u], d_g[u]);
                for ti in 0..t_cnt {
                    let s = if ((mask >> ti) & 1) == 1 { 1.0_f64 } else { -1.0_f64 };
                    sq[ti] += vq * s; sqa[ti] += vqa * s; sr[ti] += vr * s; sdz[ti] += vdz * s; sg[ti] += vg * s;
                }
            }
            let (mut cq, mut cqa, mut cr, mut cdz, mut cg) = (0usize, 0usize, 0usize, 0usize, 0usize);
            for ti in 0..t_cnt {
                if sq[ti].abs() >= obs_q.abs() - 1e-18 { cq += 1; }
                if sqa[ti].abs() >= obs_qa.abs() - 1e-18 { cqa += 1; }
                if sr[ti].abs() >= obs_r.abs() - 1e-18 { cr += 1; }
                if sdz[ti].norm() >= obs_dz_mag - 1e-18 { cdz += 1; }
                if sg[ti].abs() >= obs_g.abs() - 1e-18 { cg += 1; }
            }
            (cq, cqa, cr, cdz, cg)
        })
        .reduce(|| (0, 0, 0, 0, 0), |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2, a.3 + b.3, a.4 + b.4));

    let n_b = n_boot.max(2);
    let boots: Vec<(f64, f64, f64, f64, f64)> = (0..n_b)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed.wrapping_add(11_000_003) ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)));
            let (mut wa_s, mut wb_s) = (0.0, 0.0);
            let (mut qa_s, mut qaa_s, mut ra_s, mut ga_s) = (0.0, 0.0, 0.0, 0.0);
            let (mut qb_s, mut qab_s, mut rb_s, mut gb_s) = (0.0, 0.0, 0.0, 0.0);
            let mut sza_b = Complex64::new(0.0, 0.0);
            let mut szb_b = Complex64::new(0.0, 0.0);
            for _ in 0..u_cnt {
                let (ao, bo) = aligned[rng.gen_range(0..u_cnt)];
                if let Some(ma) = ao {
                    let w = ma.n_eff;
                    wa_s += w; qa_s += w * ma.q_incoh; qaa_s += w * ma.q_incoh_comp_adj;
                    ra_s += w * ma.c_rot; ga_s += w * ma.c_gc;
                    sza_b += Complex64::new(ma.z_rot_re, ma.z_rot_im) * w;
                }
                if let Some(mb) = bo {
                    let w = mb.n_eff;
                    wb_s += w; qb_s += w * mb.q_incoh; qab_s += w * mb.q_incoh_comp_adj;
                    rb_s += w * mb.c_rot; gb_s += w * mb.c_gc;
                    szb_b += Complex64::new(mb.z_rot_re, mb.z_rot_im) * w;
                }
            }
            let da = wa_s.max(1.0); let db = wb_s.max(1.0);
            (
                qa_s / da - qb_s / db,
                qaa_s / da - qab_s / db,
                ra_s / da - rb_s / db,
                (sza_b / da - szb_b / db).norm(),
                ga_s / da - gb_s / db,
            )
        })
        .collect();

    let mk = |obs: f64, se: f64, ge: usize, mut bs: Vec<f64>| -> ScalarReadout {
        bs.sort_by(|a, b| a.total_cmp(b));
        ScalarReadout {
            estimate: obs,
            se,
            z_score: obs / se,
            p_two_sided: ((1 + ge) as f64) / ((n_p + 1) as f64),
            ci95: [percentile_linear(&bs, 2.5), percentile_linear(&bs, 97.5)],
        }
    };
    DecompositionPairComparison {
        n_blocks_a: blocks_a.len(),
        n_blocks_b: blocks_b.len(),
        incoh_q_diff: mk(obs_q, se_q, ge_q, boots.iter().map(|x| x.0).collect()),
        incoh_q_comp_adj_diff: mk(obs_qa, se_qa, ge_qa, boots.iter().map(|x| x.1).collect()),
        rot_c_diff: mk(obs_r, se_r, ge_r, boots.iter().map(|x| x.2).collect()),
        rot_complex_diff_mag: mk(obs_dz_mag, se_dz, ge_dz, boots.iter().map(|x| x.3).collect()),
        rot_phase_diff_deg,
        c_gc_diff: mk(obs_g, se_g, ge_g, boots.iter().map(|x| x.4).collect()),
    }
}

fn empty_channel(name: &str) -> ChannelDecomposition {
    ChannelDecomposition {
        channel: name.to_string(),
        n_events: 0,
        n_blocks: 0,
        pooled_mean: 0.0,
        pooled_se: 0.0,
        pooled_z: 0.0,
        cochran_q: 0.0,
        i2_pct: 0.0,
        tau2: 0.0,
        p_block_het: 1.0,
        event_var_obs: 0.0,
        event_var_twin: 0.0,
        event_disp_ratio: 1.0,
        p_event_disp: 1.0,
        top1_share: 0.0,
        top5_share: 0.0,
        top10_share: 0.0,
        n_eff_contrib: 0.0,
        trimmed_5pct_retained: 0.0,
        trimmed_10pct_retained: 0.0,
        lorenz_top10_obs_zsum: 0.0,
        lorenz_top10_null_mean: 0.0,
        lorenz_excess_top10_z: 0.0,
        p_lorenz_top10: 1.0,
        lorenz_curve: Vec::new(),
        spatial_acf: Vec::new(),
        max_spatial_win_z: 0.0,
        p_spatial_fwer: 1.0,
        top_hotspots: Vec::new(),
        spearman_density_1kb: 0.0,
        p_spearman_density_1kb: 1.0,
        block_z_hist_centers: Vec::new(),
        block_z_hist_density: Vec::new(),
    }
}

fn empty_decomp(n_in: usize, n_valid: usize, n_thinned: usize, msg: &str) -> DecompositionResult {
    DecompositionResult {
        n_input: n_in,
        n_valid_whole501bp: n_valid,
        n_thinned,
        n_matched_pairs: 0,
        n_blocks: 0,
        k_eff_mean: 0.0,
        rot_cancellation: RotationalCancellationSummary {
            coh_amp_f0: 0.0,
            coh_phi_deg: 0.0,
            coh_mag_se_ratio: 0.0,
            coh_p: 1.0,
            coh_power_f0: 0.0,
            incoh_q_mean: 0.0,
            incoh_q_se: 0.0,
            incoh_q_z: 0.0,
            incoh_q_p: 1.0,
            incoh_q_comp_adj_mean: 0.0,
            incoh_q_comp_adj_se: 0.0,
            incoh_q_comp_adj_z: 0.0,
            incoh_q_comp_adj_p: 1.0,
            coh_to_incoh_ratio: 0.0,
            coh_to_incoh_comp_adj_ratio: 0.0,
            axial_2phi_amp: 0.0,
            axial_2phi_deg: 0.0,
            axial_2phi_z: 0.0,
            axial_2phi_p: 1.0,
        },
        rot_a1: empty_channel("rot_a1"),
        q1_incoh_pooled: ScalarPooledSummary {
            channel: "q1_incoh".to_string(),
            n_events: 0,
            n_blocks: 0,
            pooled_mean: 0.0,
            pooled_se: 0.0,
            pooled_z: 0.0,
        },
        q1_gc: empty_channel("q1_gc"),
        q1_pcoh_cmf_mean: 0.0,
        q1_pcoh_cmf_block_sd: 0.0,
        density_tiers: Vec::new(),
        donor_summary: None,
        macro_blocks: Vec::new(),
        warning: Some(msg.to_string()),
    }
}
