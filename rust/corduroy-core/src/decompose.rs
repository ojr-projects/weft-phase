use std::collections::BTreeMap;

use num_complex::Complex64;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::Serialize;

use crate::constants::{t_step_146, F0};
use crate::dsp::{build_masked_gls_matrix, wrap_deg, Taper};
use crate::templates::load_mouse_templates;
use crate::translational::{
    boxcar_smooth, compute_window_features, percentile_linear, StftProjectors,
    TranslationalCorpus, COMP_LEN, STFT_LEN, STFT_STEP,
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
            n_perm: 300,
            n_perm_spatial: 300,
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
pub struct RotationalCancellationSummary {
    pub coh_amp_f0: f64,
    pub coh_phi_deg: f64,
    pub coh_z: f64,
    pub coh_power_f0: f64,
    pub incoh_q_mean: f64,
    pub incoh_q_se: f64,
    pub incoh_q_z: f64,
    pub incoh_q_p: f64,
    pub coh_to_incoh_ratio: f64,
    pub axial_2phi_amp: f64,
    pub axial_2phi_deg: f64,
    pub axial_2phi_z: f64,
    pub axial_2phi_p: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct DonorDecompositionSummary {
    pub n_donors: usize,
    pub top10_share: f64,
    pub i2_pct: f64,
    pub p_donor_het: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct MacroBlockSummary {
    pub chrom: String,
    pub block_start_bp: i64,
    pub n_events: usize,
    pub mean_raw_density_1kb: f64,
    pub c_rot: f64,
    pub c_rot_orth: f64,
    pub z_rot: f64,
    pub q_incoh: f64,
    pub c_incoh: f64,
    pub z_incoh: f64,
    pub c_gc: f64,
    pub z_gc: f64,
    pub c_pcoh_cmf: f64,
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
    pub q1_incoh: ChannelDecomposition,
    pub q1_gc: ChannelDecomposition,
    pub q1_pcoh_cmf_mean: f64,
    pub q1_pcoh_cmf_block_sd: f64,
    pub density_tiers: Vec<DensityTierProfile>,
    pub donor_summary: Option<DonorDecompositionSummary>,
    pub macro_blocks: Vec<MacroBlockSummary>,
    pub warning: Option<String>,
}

#[inline]
fn z147_event_and_incoh(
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
) -> (Complex64, f64) {
    let mut win = [4u8; 147];
    if strand >= 0 {
        let st = (pos - 73) as usize;
        win.copy_from_slice(&seq_b[st..st + 147]);
    } else {
        let en = (pos + 73) as usize;
        for k in 0..147 {
            let b = seq_b[en - k];
            win[k] = if b < 4 { 3 - b } else { 4 };
        }
    }
    let (mut r0, mut i0) = (0.0_f64, 0.0_f64);
    let (mut r1, mut i1) = (0.0_f64, 0.0_f64);
    let (mut r2, mut i2) = (0.0_f64, 0.0_f64);
    for (idx, &s) in keep_147.iter().enumerate() {
        let b0 = win[s];
        let b1 = win[s + 1];
        if b0 < 4 && b1 < 4 {
            let d = (b0 as usize) * 4 + (b1 as usize);
            let wr = w12_re[d];
            let wi = w12_im[d];
            r0 += wr * pr0[idx] - wi * pi0[idx];
            i0 += wr * pi0[idx] + wi * pr0[idx];
            r1 += wr * pr1[idx] - wi * pi1[idx];
            i1 += wr * pi1[idx] + wi * pr1[idx];
            r2 += wr * pr2[idx] - wi * pi2[idx];
            i2 += wr * pi2[idx] + wi * pr2[idx];
        }
    }
    let z0 = Complex64::new(r0, i0);
    let p0 = (r0 * r0 + i0 * i0) * (inv_l2[0] * inv_l2[0]);
    let p1 = (r1 * r1 + i1 * i1) * (inv_l2[1] * inv_l2[1]);
    let p2 = (r2 * r2 + i2 * i2) * (inv_l2[2] * inv_l2[2]);
    (z0, p0 - 0.5 * (p1 + p2))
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
        .map(|i| block_vals[i] / (block_n[i].max(1.0)).sqrt())
        .collect();
    z_scores.sort_by(|a, c| c.total_cmp(a));
    let k10 = ((b as f64) * 0.10).ceil() as usize;
    let k10 = k10.clamp(1, b);
    let top10_zsum: f64 = z_scores[..k10].iter().sum();

    // Normalized cumulative Lorenz curve on standardized non-negative excess or raw sorted block sums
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
    let mu_hat = c_ev.iter().sum::<f64>() / (n_ev.max(1) as f64);

    let mut b_sum = vec![0.0_f64; b];
    let mut ss_within = 0.0_f64;
    let mut v_twin_sum = 0.0_f64;
    for i in 0..n_ev {
        b_sum[block_of_ev[i]] += c_ev[i];
        let diff = c_ev[i] - mu_hat;
        ss_within += diff * diff;
        v_twin_sum += v_ev[i];
    }
    let var_ev_obs = ss_within / ((n_ev.saturating_sub(1)).max(1) as f64);
    let var_ev_twin = (v_twin_sum / (n_ev.max(1) as f64)).max(1e-18);
    let event_disp_ratio = var_ev_obs / var_ev_twin;

    // Pooled SE from macro-block residuals
    let pooled_se = {
        let b_ss: f64 = (0..b)
            .map(|bi| {
                let r = b_sum[bi] - n_b[bi] * mu_hat;
                r * r
            })
            .sum();
        (b_ss / ((n_ev as f64) * (n_ev as f64))).sqrt().max(1e-18)
    };
    let pooled_z = mu_hat / pooled_se;

    // Aggregate 10-kb sub-blocks into 100-kb genomic domains for calibrated heterogeneity, Lorenz & spatial clustering
    let mut sb_centered_s = vec![0.0_f64; b];
    let mut sb_var_unit_sum = 0.0_f64;
    for bi in 0..b {
        let s = b_sum[bi] - n_b[bi] * mu_hat;
        sb_centered_s[bi] = s;
        sb_var_unit_sum += (s * s) / n_b[bi].max(1.0);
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
        let nd = dom_n[di].max(1.0);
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

    // Permute 10-kb sub-blocks across 100-kb domains holding sub-block counts k_d fixed (preserves <10-kb K-twin overlap!)
    let mut dom_cum = Vec::with_capacity(d_cnt + 1);
    dom_cum.push(0usize);
    for &kd in &dom_k_sb {
        dom_cum.push(dom_cum.last().unwrap() + kd);
    }
    let np = n_perm.max(50);
    let perm_stats: Vec<(f64, f64, Vec<f64>)> = (0..np)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut idx: Vec<usize> = (0..b).collect();
            for i in (1..b).rev() {
                let j = rng.gen_range(0..=i);
                idx.swap(i, j);
            }
            let mut pd_sum = vec![0.0_f64; d_cnt];
            let mut pd_n = vec![0.0_f64; d_cnt];
            let mut pq = 0.0_f64;
            for di in 0..d_cnt {
                let st = dom_cum[di];
                let en = dom_cum[di + 1];
                let mut s = 0.0_f64;
                let mut nd = 0.0_f64;
                for &sbi in &idx[st..en] {
                    s += sb_centered_s[sbi];
                    nd += n_b[sbi];
                }
                pd_sum[di] = s;
                pd_n[di] = nd;
                let dm = s / nd.max(1.0);
                pq += (nd / var_sb_unit) * dm * dm;
            }
            let (pt10, pcurve) = lorenz_top10_stat(&pd_sum, &pd_n);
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

    // Event-level variance excess z-test across macro-blocks comparing (c_i - mu)^2 vs v_ev[i]
    let mut diff_b = vec![0.0_f64; b];
    for i in 0..n_ev {
        let r = c_ev[i] - mu_hat;
        diff_b[block_of_ev[i]] += r * r - v_ev[i];
    }
    let dm = diff_b.iter().sum::<f64>() / (n_ev.max(1) as f64);
    let d_se = (diff_b.iter().map(|&v| v * v).sum::<f64>() / ((n_ev as f64) * (n_ev as f64))).sqrt().max(1e-18);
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
    let mut pair_list: Vec<(usize, usize, usize)> = Vec::new();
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
                        pair_list.push((bi_band, da, dk));
                        pair_counts[bi_band] += 1;
                        break;
                    }
                }
            }
        }
    }

    // Sliding window scan intervals for 300 kb and 1 Mb over 100-kb domains
    let mut win_defs: Vec<(usize, i64, i64, i64, usize, usize)> = Vec::new();
    let c_keys: Vec<usize> = by_c_doms.keys().copied().collect();
    for &ci in &c_keys {
        let lst = &by_c_doms[&ci];
        let m = lst.len();
        for &win_bp in &[300_000i64, 1_000_000i64] {
            let mut j = 0usize;
            for i in 0..m {
                let s_pos = dom_start[lst[i]];
                while j < m && dom_start[lst[j]] - s_pos < win_bp {
                    j += 1;
                }
                if j - i >= 2 {
                    win_defs.push((ci, s_pos, s_pos + win_bp, win_bp, i, j));
                }
            }
        }
    }

    let eval_spatial = |u_vec: &[f64]| -> ([f64; 4], f64, Vec<f64>) {
        let mut sums = [0.0_f64; 4];
        for &(band_i, da, dk) in &pair_list {
            sums[band_i] += u_vec[da] * u_vec[dk];
        }
        for band_i in 0..4 {
            if pair_counts[band_i] > 0 {
                sums[band_i] /= pair_counts[band_i] as f64;
            }
        }
        let mut wzs = Vec::with_capacity(win_defs.len());
        let mut max_z = 0.0_f64;
        for &(ci, _, _, _, ilo, ihi) in &win_defs {
            let lst = &by_c_doms[&ci];
            let k_w = (ihi - ilo) as f64;
            let s: f64 = lst[ilo..ihi].iter().map(|&di| u_vec[di]).sum();
            let z = s / k_w.sqrt();
            if z.abs() > max_z {
                max_z = z.abs();
            }
            wzs.push(z);
        }
        (sums, max_z, wzs)
    };

    let (obs_acf, obs_max_win_z, obs_wzs) = eval_spatial(&u_d);

    let ns = n_perm_spatial.max(50);
    let sp_perms: Vec<([f64; 4], f64)> = (0..ns)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed.wrapping_add(500_001) ^ ((pi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)));
            let mut u_perm = u_d.clone();
            for lst in by_c_doms.values() {
                let m = lst.len();
                let mut vals: Vec<f64> = lst.iter().map(|&di| u_d[di]).collect();
                for i in (1..m).rev() {
                    let j = rng.gen_range(0..=i);
                    vals.swap(i, j);
                }
                for (k, &di) in lst.iter().enumerate() {
                    u_perm[di] = vals[k];
                }
            }
            let (pacf, pmax, _) = eval_spatial(&u_perm);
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
        let (ci, st, en, w_bp, ilo, ihi) = win_defs[wi];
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
        n: usize,
        raw_d1k_sum: usize,
        z_rot_sum: Complex64,
        q_rot_sum: f64,
        s2_rot_sum: Complex64,
        z_coh_stft: [Complex64; STFT_LEN],
    }

    struct TierAcc {
        name: String,
        min_d: usize,
        max_d: Option<usize>,
        n: usize,
        d_rot_sum: Complex64,
        q_rot_sum: f64,
        incoh_81: [f64; STFT_LEN],
        gc_401: [f64; COMP_LEN],
        mb_rot: BTreeMap<i64, Vec<Complex64>>,
        mb_zcoh: BTreeMap<i64, [Complex64; STFT_LEN]>,
        d_rot_list: Vec<Complex64>,
        s_incoh_list: Vec<f64>,
        s_gc_list: Vec<f64>,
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
        d_rot_sum: Complex64::new(0.0, 0.0),
        q_rot_sum: 0.0,
        incoh_81: [0.0; STFT_LEN],
        gc_401: [0.0; COMP_LEN],
        mb_rot: BTreeMap::new(),
        mb_zcoh: BTreeMap::new(),
        d_rot_list: Vec::new(),
        s_incoh_list: Vec::new(),
        s_gc_list: Vec::new(),
    })
    .collect();

    let mut ev_d_rot: Vec<Complex64> = Vec::new();
    let mut ev_v_rot: Vec<f64> = Vec::new();
    let mut ev_incoh: Vec<f64> = Vec::new();
    let mut ev_v_incoh: Vec<f64> = Vec::new();
    let mut ev_gc: Vec<f64> = Vec::new();
    let mut ev_v_gc: Vec<f64> = Vec::new();
    let mut ev_block: Vec<usize> = Vec::new();
    let mut ev_raw_d1k: Vec<f64> = Vec::new();
    let mut ev_group: Vec<i32> = Vec::new();

    let mut mb_id_to_idx: BTreeMap<i64, usize> = BTreeMap::new();
    let mut blocks: Vec<BlockAcc> = Vec::new();
    let mut ke_sum = 0usize;

    let inv_sc = 1.0 / (stft_core_idx.len().max(1) as f64);
    let inv_sf = 1.0 / (stft_flank_idx.len().max(1) as f64);
    let inv_cc = 1.0 / (comp_core_idx.len().max(1) as f64);
    let inv_cf = 1.0 / (comp_flank_idx.len().max(1) as f64);

    let extract_cmf = |wf: &crate::translational::WindowFeatures| -> (f64, f64) {
        let sc: f64 = stft_core_idx.iter().map(|&i| wf.p_incoh[i]).sum::<f64>() * inv_sc;
        let sf: f64 = stft_flank_idx.iter().map(|&i| wf.p_incoh[i]).sum::<f64>() * inv_sf;
        let gc: f64 = comp_core_idx.iter().map(|&i| wf.gc[i]).sum::<f64>() * inv_cc;
        let gf: f64 = comp_flank_idx.iter().map(|&i| wf.gc[i]).sum::<f64>() * inv_cf;
        (sc - sf, gc - gf)
    };

    for (ci, evs) in by_c.iter().enumerate() {
        if evs.is_empty() {
            continue;
        }
        let seq_b = &corpus.seqb_by_c[ci];
        let k_idx = &corpus.kmer_idx_by_c[ci];
        let pos_vec: Vec<i64> = evs.iter().map(|&(p, _, _, _)| p).collect();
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
                let ix = mt.kept_indices[ei];
                let s_ev = evs[ix].1;
                for &tw in &mt.flat_twins[tw_starts[ei]..tw_ends[ei]] {
                    u_tw_keys.push((tw, s_ev));
                }
            }
            u_tw_keys.sort_unstable();
            u_tw_keys.dedup();

            let ev_feats: Vec<(Complex64, f64, crate::translational::WindowFeatures)> = (st..en)
                .into_par_iter()
                .map(|ei| {
                    let ix = mt.kept_indices[ei];
                    let p = mt.kept_pos[ei];
                    let s_ev = evs[ix].1;
                    let (z147, q147) = z147_event_and_incoh(seq_b, p, s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2, inv_l2, &w12_lr, &w12_li);
                    let wf = compute_window_features(seq_b, p, s_ev, &stft_proj, &w12_lr, &w12_li);
                    (z147, q147, wf)
                })
                .collect();

            let tw_feats: Vec<(Complex64, f64, crate::translational::WindowFeatures)> = u_tw_keys
                .par_iter()
                .map(|&(tw, s_ev)| {
                    let (z147, q147) = z147_event_and_incoh(seq_b, tw, s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2, inv_l2, &w12_lr, &w12_li);
                    let wf = compute_window_features(seq_b, tw, s_ev, &stft_proj, &w12_lr, &w12_li);
                    (z147, q147, wf)
                })
                .collect();

            for (local_i, ei) in (st..en).enumerate() {
                let ix = mt.kept_indices[ei];
                let p = mt.kept_pos[ei];
                let s_ev = evs[ix].1;
                let grp_id = evs[ix].2;
                let d1k = evs[ix].3;
                let tws = &mt.flat_twins[tw_starts[ei]..tw_ends[ei]];
                let kf = tws.len() as f64;
                let inv_k = 1.0 / kf;
                ke_sum += tws.len();

                let (z_ev147, q_ev147, ref wf_ev) = ev_feats[local_i];
                let (inc_ev, gc_ev) = extract_cmf(wf_ev);

                let mut tw_z147_sum = Complex64::new(0.0, 0.0);
                let mut tw_q_sum = 0.0_f64;
                let mut tw_s2_sum = Complex64::new(0.0, 0.0);
                let mut tw_inc_sum = 0.0_f64;
                let mut tw_gc_sum = 0.0_f64;
                let mut tw_zcoh_sum = [Complex64::new(0.0, 0.0); STFT_LEN];
                let mut tw_inc_vals = Vec::with_capacity(tws.len());
                let mut tw_gc_vals = Vec::with_capacity(tws.len());
                let mut tw_z_vals = Vec::with_capacity(tws.len());

                for &tw in tws {
                    let ti = u_tw_keys.binary_search(&(tw, s_ev)).unwrap();
                    let (zt, qt, ref wt) = tw_feats[ti];
                    let (inc_t, gc_t) = extract_cmf(wt);
                    tw_z147_sum += zt;
                    tw_q_sum += qt;
                    tw_s2_sum += zt * zt;
                    tw_inc_sum += inc_t;
                    tw_gc_sum += gc_t;
                    tw_z_vals.push(zt);
                    tw_inc_vals.push(inc_t);
                    tw_gc_vals.push(gc_t);
                    for g in 0..STFT_LEN {
                        tw_zcoh_sum[g] += wt.z_coh[g];
                    }
                }

                let tw_z_mean = tw_z147_sum * inv_k;
                let tw_inc_mean = tw_inc_sum * inv_k;
                let tw_gc_mean = tw_gc_sum * inv_k;

                let d_rot = z_ev147 - tw_z_mean;
                let q_rot = q_ev147 - tw_q_sum * inv_k;
                let s2_rot = (z_ev147 * z_ev147) - tw_s2_sum * inv_k;
                let d_inc = inc_ev - tw_inc_mean;
                let d_gc = gc_ev - tw_gc_mean;

                let v_rot = if tws.len() >= 2 {
                    let ss: f64 = tw_z_vals.iter().map(|&z| (z - tw_z_mean).norm_sqr()).sum();
                    (1.0 + inv_k) * 0.5 * ss / ((tws.len() - 1) as f64)
                } else {
                    z_ev147.norm_sqr().max(1e-6)
                };
                let v_inc = if tws.len() >= 2 {
                    let ss: f64 = tw_inc_vals.iter().map(|&v| (v - tw_inc_mean) * (v - tw_inc_mean)).sum();
                    (1.0 + inv_k) * ss / ((tws.len() - 1) as f64)
                } else {
                    1.0
                };
                let v_gc = if tws.len() >= 2 {
                    let ss: f64 = tw_gc_vals.iter().map(|&v| (v - tw_gc_mean) * (v - tw_gc_mean)).sum();
                    (1.0 + inv_k) * ss / ((tws.len() - 1) as f64)
                } else {
                    0.05
                };

                let blk_coord = p / 10_000;
                let mb_key = (ci as i64) * 1_000_000 + blk_coord;
                let bi = *mb_id_to_idx.entry(mb_key).or_insert_with(|| {
                    let new_i = blocks.len();
                    blocks.push(BlockAcc {
                        ci,
                        start_bp: blk_coord * 10_000,
                        n: 0,
                        raw_d1k_sum: 0,
                        z_rot_sum: Complex64::new(0.0, 0.0),
                        q_rot_sum: 0.0,
                        s2_rot_sum: Complex64::new(0.0, 0.0),
                        z_coh_stft: [Complex64::new(0.0, 0.0); STFT_LEN],
                    });
                    new_i
                });
                let blk = &mut blocks[bi];
                blk.n += 1;
                blk.raw_d1k_sum += d1k;
                blk.z_rot_sum += d_rot;
                blk.q_rot_sum += q_rot;
                blk.s2_rot_sum += s2_rot;
                for g in 0..STFT_LEN {
                    blk.z_coh_stft[g] += wf_ev.z_coh[g] - tw_zcoh_sum[g] * inv_k;
                }

                ev_d_rot.push(d_rot);
                ev_v_rot.push(v_rot);
                ev_incoh.push(d_inc);
                ev_v_incoh.push(v_inc);
                ev_gc.push(d_gc);
                ev_v_gc.push(v_gc);
                ev_block.push(bi);
                ev_raw_d1k.push(d1k as f64);
                ev_group.push(grp_id);

                // Accumulate density tier profiles
                let tier_i = if d1k <= 1 {
                    0
                } else if d1k <= 3 {
                    1
                } else if d1k <= 10 {
                    2
                } else {
                    3
                };
                let tr = &mut tiers[tier_i];
                tr.n += 1;
                tr.d_rot_sum += d_rot;
                tr.q_rot_sum += q_rot;
                tr.d_rot_list.push(d_rot);
                tr.s_incoh_list.push(d_inc);
                tr.s_gc_list.push(d_gc);
                tr.mb_rot.entry(mb_key).or_default().push(d_rot);
                let tz_ent = tr.mb_zcoh.entry(mb_key).or_insert([Complex64::new(0.0, 0.0); STFT_LEN]);
                for g in 0..STFT_LEN {
                    let dz = wf_ev.z_coh[g] - tw_zcoh_sum[g] * inv_k;
                    tz_ent[g] += dz;
                    tr.incoh_81[g] += wf_ev.p_incoh[g];
                }
                for x in 0..COMP_LEN {
                    tr.gc_401[x] += wf_ev.gc[x];
                }
                for &tw in tws {
                    let ti = u_tw_keys.binary_search(&(tw, s_ev)).unwrap();
                    let (_, _, ref wt) = tw_feats[ti];
                    for g in 0..STFT_LEN {
                        tr.incoh_81[g] -= wt.p_incoh[g] * inv_k;
                    }
                    for x in 0..COMP_LEN {
                        tr.gc_401[x] -= wt.gc[x] * inv_k;
                    }
                }
            }
        }
    }

    let n_ev = ev_d_rot.len();
    let b = blocks.len();
    if b < 10 || n_ev < 50 {
        return empty_decomp(n_in, n_valid, n_thinned, &format!("Too few matched events/blocks (n={n_ev}, B={b})."));
    }
    let n_tot = n_ev as f64;
    let k_eff_mean = (ke_sum as f64) / n_tot;

    // Cross-fitted (LOO block) rotational projection c_rot_i & orthogonal c_rot_orth_i
    let z_tot: Complex64 = blocks.iter().map(|blk| blk.z_rot_sum).sum();
    let z_mean_tot = z_tot / n_tot;
    let mut u_loo: Vec<Complex64> = Vec::with_capacity(b);
    for blk in &blocks {
        let z_other = z_tot - blk.z_rot_sum;
        let nm = z_other.norm();
        u_loo.push(if nm > 1e-18 { z_other / nm } else { Complex64::new(1.0, 0.0) });
    }
    let mut ev_c_rot = vec![0.0_f64; n_ev];
    let mut b_rot_orth_mean = vec![0.0_f64; b];
    for i in 0..n_ev {
        let bi = ev_block[i];
        let prod = ev_d_rot[i] * u_loo[bi].conj();
        ev_c_rot[i] = prod.re;
        b_rot_orth_mean[bi] += prod.im;
    }
    for bi in 0..b {
        b_rot_orth_mean[bi] /= blocks[bi].n as f64;
    }

    let n_b_vec: Vec<f64> = blocks.iter().map(|blk| blk.n as f64).collect();
    let b_chrom_vec: Vec<usize> = blocks.iter().map(|blk| blk.ci).collect();
    let b_start_vec: Vec<i64> = blocks.iter().map(|blk| blk.start_bp).collect();

    // Run unified null-calibrated decomposition across rot_a1, q1_incoh, and q1_gc
    let (rot_a1, b_c_rot_mean, b_z_rot) = analyze_scalar_channel(
        "rot_a1",
        &ev_c_rot,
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
    let (q1_incoh, b_c_inc_mean, b_z_inc) = analyze_scalar_channel(
        "q1_incoh",
        &ev_incoh,
        &ev_v_incoh,
        &ev_block,
        &n_b_vec,
        &b_chrom_vec,
        &b_start_vec,
        &corpus.chroms,
        &ev_raw_d1k,
        cfg.n_perm,
        cfg.n_perm_spatial,
        cfg.seed + 202,
    );
    let (q1_gc, b_c_gc_mean, b_z_gc) = analyze_scalar_channel(
        "q1_gc",
        &ev_gc,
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

    // Rotational cancellation + axial 2phi test (via exact linear paired twin subtraction s2_rot)
    let rademacher_c = |vals: &[Complex64], n_p: usize, sd_seed: u64| -> (f64, f64, f64, f64) {
        let s_obs: Complex64 = vals.iter().sum();
        let mean_c = s_obs / n_tot;
        let var_c: f64 = vals.iter().map(|z| z.norm_sqr()).sum::<f64>() / (n_tot * n_tot);
        let z_stat = mean_c.norm() / var_c.max(1e-24).sqrt();
        let abs_o = mean_c.norm();
        let ge: usize = (0..n_p)
            .into_par_iter()
            .map(|pi| {
                let mut rng = ChaCha8Rng::seed_from_u64(sd_seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let mut sz = Complex64::new(0.0, 0.0);
                for &z in vals {
                    if rng.gen::<bool>() { sz += z; } else { sz -= z; }
                }
                usize::from((sz / n_tot).norm() >= abs_o - 1e-18)
            })
            .sum();
        let p_v = ((1 + ge) as f64) / ((n_p + 1) as f64);
        (mean_c.norm(), wrap_deg(mean_c.arg().to_degrees()), z_stat, p_v)
    };
    let s2_blocks: Vec<Complex64> = blocks.iter().map(|blk| blk.s2_rot_sum).collect();
    let (axial_2phi_amp, axial_2phi_deg, axial_2phi_z, axial_2phi_p) = rademacher_c(&s2_blocks, cfg.n_perm.max(199), cfg.seed + 404);

    let q_blocks: Vec<f64> = blocks.iter().map(|blk| blk.q_rot_sum).collect();
    let q_sum_obs: f64 = q_blocks.iter().sum();
    let incoh_q_mean = q_sum_obs / n_tot;
    let incoh_q_se = (q_blocks.iter().map(|&v| v * v).sum::<f64>() / (n_tot * n_tot)).sqrt().max(1e-18);
    let incoh_q_z = incoh_q_mean / incoh_q_se;
    let n_pq = cfg.n_perm.max(199);
    let ge_qrot: usize = (0..n_pq)
        .into_par_iter()
        .map(|pi| {
            let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(505) ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut s = 0.0_f64;
            for &v in &q_blocks {
                if rng.gen::<bool>() { s += v; } else { s -= v; }
            }
            usize::from((s / n_tot).abs() >= incoh_q_mean.abs() - 1e-18)
        })
        .sum();
    let incoh_q_p = ((1 + ge_qrot) as f64) / ((n_pq + 1) as f64);
    let coh_amp_f0 = z_mean_tot.norm();
    let coh_phi_deg = wrap_deg(z_mean_tot.arg().to_degrees());
    let coh_power_f0 = z_mean_tot.norm_sqr();
    let coh_power_norm = (coh_amp_f0 * inv_l2[0]) * (coh_amp_f0 * inv_l2[0]);
    let coh_z = coh_amp_f0 / (blocks.iter().map(|blk| blk.z_rot_sum.norm_sqr()).sum::<f64>() / (n_tot * n_tot)).sqrt().max(1e-18);
    let coh_to_incoh_ratio = if incoh_q_mean > 1e-12 { coh_power_norm / incoh_q_mean } else { 0.0 };

    // Density tier profiles
    let mut density_tiers = Vec::with_capacity(4);
    for tr in tiers {
        let nt = tr.n as f64;
        if tr.n < 25 || tr.mb_rot.len() < 5 {
            density_tiers.push(DensityTierProfile {
                tier_name: tr.name,
                min_raw_1kb: tr.min_d,
                max_raw_1kb: tr.max_d,
                n_events: tr.n,
                n_blocks: tr.mb_rot.len(),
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
        let rot_v: f64 = tr.mb_rot.values().map(|zs| zs.iter().copied().sum::<Complex64>().norm_sqr()).sum::<f64>() / (nt * nt);
        let nb_t: Vec<f64> = tr.mb_rot.values().map(|v| v.len() as f64).collect();
        let nsq_t: f64 = nb_t.iter().map(|&v| v * v).sum();
        let denom_t = (nt * nt - nsq_t).max(1.0);
        let mut pcoh_t = vec![0.0_f64; STFT_LEN];
        for g in 0..STFT_LEN {
            let mut sz = Complex64::new(0.0, 0.0);
            let mut sn = 0.0_f64;
            for zarr in tr.mb_zcoh.values() {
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
        let incoh_cmf_t = tr.s_incoh_list.iter().sum::<f64>() / nt;
        let gc_cmf_t = tr.s_gc_list.iter().sum::<f64>() / nt;
        density_tiers.push(DensityTierProfile {
            tier_name: tr.name,
            min_raw_1kb: tr.min_d,
            max_raw_1kb: tr.max_d,
            n_events: tr.n,
            n_blocks: tr.mb_rot.len(),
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

    // Optional donor / group heterogeneity summary
    let donor_summary = if groups_by_c.is_some() {
        let mut by_g: BTreeMap<i32, Vec<f64>> = BTreeMap::new();
        for i in 0..n_ev {
            if ev_group[i] >= 0 {
                by_g.entry(ev_group[i]).or_default().push(ev_c_rot[i]);
            }
        }
        if by_g.len() >= 5 {
            let gd = by_g.len();
            let tot_g_ev: usize = by_g.values().map(|v| v.len()).sum();
            let g_mu: f64 = by_g.values().flatten().sum::<f64>() / (tot_g_ev as f64);
            let mut g_sums: Vec<(f64, f64)> = by_g
                .values()
                .map(|vs| (vs.iter().sum::<f64>(), vs.len() as f64))
                .collect();
            let g_var: f64 = by_g.values().flatten().map(|&v| (v - g_mu) * (v - g_mu)).sum::<f64>() / ((tot_g_ev.saturating_sub(1)).max(1) as f64);
            let mut q_g = 0.0_f64;
            for &(s, ng) in &g_sums {
                let d = s / ng - g_mu;
                q_g += (ng / g_var.max(1e-18)) * d * d;
            }
            let df_g = (gd - 1).max(1) as f64;
            let i2_g = if q_g > df_g { 100.0 * (q_g - df_g) / q_g } else { 0.0 };
            let gt_abs = g_sums.iter().map(|&(s, _)| s).sum::<f64>().abs().max(1e-12);
            let gsgn = if g_sums.iter().map(|&(s, _)| s).sum::<f64>() >= 0.0 { 1.0 } else { -1.0 };
            g_sums.sort_by(|a, b| (b.0 * gsgn).total_cmp(&(a.0 * gsgn)));
            let k10_g = ((gd as f64) * 0.10).ceil().max(1.0) as usize;
            let t10_g = g_sums[..k10_g.min(gd)].iter().map(|&(s, _)| s * gsgn).sum::<f64>() / gt_abs;
            // Fast 100-rep shuffle p-value across donors
            let all_e: Vec<f64> = by_g.values().flatten().map(|&v| v - g_mu).collect();
            let ns_g: Vec<usize> = by_g.values().map(|v| v.len()).collect();
            let mut rng = ChaCha8Rng::seed_from_u64(cfg.seed.wrapping_add(777));
            let mut ge_g = 0usize;
            for _ in 0..100 {
                let mut idx: Vec<usize> = (0..all_e.len()).collect();
                for i in (1..idx.len()).rev() {
                    let j = rng.gen_range(0..=i);
                    idx.swap(i, j);
                }
                let mut pq = 0.0_f64;
                let mut cur = 0usize;
                for &ng in &ns_g {
                    let s: f64 = idx[cur..cur + ng].iter().map(|&ii| all_e[ii]).sum();
                    cur += ng;
                    let d = s / (ng as f64);
                    pq += ((ng as f64) / g_var.max(1e-18)) * d * d;
                }
                if pq >= q_g - 1e-12 {
                    ge_g += 1;
                }
            }
            Some(DonorDecompositionSummary {
                n_donors: gd,
                top10_share: t10_g,
                i2_pct: i2_g,
                p_donor_het: ((1 + ge_g) as f64) / 101.0,
            })
        } else {
            None
        }
    } else {
        None
    };

    let macro_blocks: Vec<MacroBlockSummary> = (0..b)
        .map(|bi| MacroBlockSummary {
            chrom: corpus.chroms[blocks[bi].ci].clone(),
            block_start_bp: blocks[bi].start_bp,
            n_events: blocks[bi].n,
            mean_raw_density_1kb: (blocks[bi].raw_d1k_sum as f64) / (blocks[bi].n as f64),
            c_rot: b_c_rot_mean[bi],
            c_rot_orth: b_rot_orth_mean[bi],
            z_rot: b_z_rot[bi],
            q_incoh: blocks[bi].q_rot_sum / (blocks[bi].n as f64),
            c_incoh: b_c_inc_mean[bi],
            z_incoh: b_z_inc[bi],
            c_gc: b_c_gc_mean[bi],
            z_gc: b_z_gc[bi],
            c_pcoh_cmf: b_c_pcoh[bi],
        })
        .collect();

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
            coh_z,
            coh_power_f0,
            incoh_q_mean,
            incoh_q_se,
            incoh_q_z,
            incoh_q_p,
            coh_to_incoh_ratio,
            axial_2phi_amp,
            axial_2phi_deg,
            axial_2phi_z,
            axial_2phi_p,
        },
        rot_a1,
        q1_incoh,
        q1_gc,
        q1_pcoh_cmf_mean: full_pcoh_cmf,
        q1_pcoh_cmf_block_sd: pcoh_sd,
        density_tiers,
        donor_summary,
        macro_blocks,
        warning: None,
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
            coh_z: 0.0,
            coh_power_f0: 0.0,
            incoh_q_mean: 0.0,
            incoh_q_se: 0.0,
            incoh_q_z: 0.0,
            incoh_q_p: 1.0,
            coh_to_incoh_ratio: 0.0,
            axial_2phi_amp: 0.0,
            axial_2phi_deg: 0.0,
            axial_2phi_z: 0.0,
            axial_2phi_p: 1.0,
        },
        rot_a1: empty_channel("rot_a1"),
        q1_incoh: empty_channel("q1_incoh"),
        q1_gc: empty_channel("q1_gc"),
        q1_pcoh_cmf_mean: 0.0,
        q1_pcoh_cmf_block_sd: 0.0,
        density_tiers: Vec::new(),
        donor_summary: None,
        macro_blocks: Vec::new(),
        warning: Some(msg.to_string()),
    }
}
