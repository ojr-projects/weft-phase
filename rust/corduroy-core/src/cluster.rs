//! Stage 2C: Null-calibrated full-covariance heteroscedastic measurement-error GMM
//! (Extreme Deconvolution ECM, Bovy, Hogg & Roweis 2011) with Empirical-Bayes
//! shrunk d x d sub-block sampling covariances for unsupervised discovery of
//! donor subgroups (Level 1) and genomic chromatin-state domains (Level 2).

use std::collections::{BTreeMap, HashMap};

use num_complex::Complex64;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::constants::{t_step_146, F0};
use crate::decompose::{extract_rot147_and_comp, solve_7x7_ols_and_inv};
use crate::dsp::{build_masked_gls_matrix, Taper};
use crate::templates::load_mouse_templates;
use crate::translational::TranslationalCorpus;

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct HeteroscedasticGmmConfig {
    pub k_max: usize,
    pub n_init: usize,
    pub max_iter: usize,
    pub tol: f64,
    pub n_boot: usize,
    pub min_cluster_frac: f64,
    pub seed: u64,
}

impl Default for HeteroscedasticGmmConfig {
    fn default() -> Self {
        Self {
            k_max: 4,
            n_init: 12,
            max_iter: 400,
            tol: 1e-6,
            n_boot: 199,
            min_cluster_frac: 0.05,
            seed: 42,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct GmmComponentSummary {
    pub k_idx: usize,
    pub weight: f64,
    pub n_assigned: usize,
    pub mean: Vec<f64>,
    pub tau_sd: Vec<f64>,
    pub tau_cov: Vec<f64>,
    pub mean_se: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct GmmFitSummary {
    pub k: usize,
    pub log_likelihood: f64,
    pub bic: f64,
    pub converged: bool,
    pub valid_min_size: bool,
    pub components: Vec<GmmComponentSummary>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ClusteringResult {
    pub level: String,
    pub feature_names: Vec<String>,
    pub n_input_events: usize,
    pub n_thinned_events: usize,
    pub n_matched_events: usize,
    pub n_units_raw: usize,
    pub n_units_qualified: usize,
    pub selected_k: usize,
    pub k_bic_candidate: usize,
    pub bic_by_k: Vec<f64>,
    pub lrt_2_vs_1: f64,
    pub p_boot_2vs1: f64,
    pub lrt_best_vs_1: f64,
    pub p_homogeneity_k1: f64,
    pub ratio_tau_to_se_k1: f64,
    pub split_half_ari: Option<f64>,
    pub cross_half_delta_ll: Option<f64>,
    pub cluster_call: String,
    pub fits: Vec<GmmFitSummary>,
    pub best_fit: GmmFitSummary,
    pub unit_ids: Vec<String>,
    pub unit_assignments: Vec<usize>,
    pub unit_max_prob: Vec<f64>,
    pub unit_y: Vec<Vec<f64>>,
    pub unit_se: Vec<Vec<f64>>,
    pub warning: Option<String>,
}

#[derive(Debug, Clone)]
struct StandardizedParams {
    k: usize,
    d: usize,
    weights: Vec<f64>,
    means: Vec<Vec<f64>>,   // [k][d]
    tau_cov: Vec<Vec<f64>>, // [k][d*d]
    ll: f64,
    converged: bool,
    valid_min_size: bool,
    assignments: Vec<usize>,
    max_probs: Vec<f64>,
    n_assigned: Vec<usize>,
    mean_se: Vec<Vec<f64>>, // [k][d]
}

#[inline]
fn erfc_abs(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    poly * (-x * x).exp()
}

pub fn adjusted_rand_index(labels_a: &[usize], labels_b: &[usize]) -> f64 {
    let n = labels_a.len();
    if n < 2 || n != labels_b.len() {
        return 0.0;
    }
    let ka = labels_a.iter().copied().max().unwrap_or(0) + 1;
    let kb = labels_b.iter().copied().max().unwrap_or(0) + 1;
    let mut table = vec![0usize; ka * kb];
    let mut row_s = vec![0usize; ka];
    let mut col_s = vec![0usize; kb];
    for (&la, &lb) in labels_a.iter().zip(labels_b.iter()) {
        table[la * kb + lb] += 1;
        row_s[la] += 1;
        col_s[lb] += 1;
    }
    let c2 = |x: usize| -> f64 {
        if x < 2 {
            0.0
        } else {
            let xf = x as f64;
            0.5 * xf * (xf - 1.0)
        }
    };
    let sum_ij: f64 = table.iter().map(|&v| c2(v)).sum();
    let sum_a: f64 = row_s.iter().map(|&v| c2(v)).sum();
    let sum_b: f64 = col_s.iter().map(|&v| c2(v)).sum();
    let tot = c2(n).max(1.0);
    let exp_idx = (sum_a * sum_b) / tot;
    let max_idx = 0.5 * (sum_a + sum_b);
    let den = max_idx - exp_idx;
    if den.abs() < 1e-12 {
        0.0
    } else {
        (sum_ij - exp_idx) / den
    }
}

// ---------- Small-d SPD Cholesky Helpers (Zero Inner-Loop Allocation) ----------

fn chol_decomp_into(a: &[f64], d: usize, l_out: &mut [f64]) {
    const RIDGES: [f64; 6] = [0.0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4];
    for &ridge in &RIDGES {
        for v in l_out[..d * d].iter_mut() {
            *v = 0.0;
        }
        let mut ok = true;
        for i in 0..d {
            for j in 0..i {
                let mut s = 0.5 * (a[i * d + j] + a[j * d + i]);
                for k in 0..j {
                    s -= l_out[i * d + k] * l_out[j * d + k];
                }
                l_out[i * d + j] = s / l_out[j * d + j];
            }
            let mut diag = a[i * d + i] + ridge;
            for k in 0..i {
                let v = l_out[i * d + k];
                diag -= v * v;
            }
            let min_diag = if ridge == 0.0 { 1e-28 } else { 1e-18 };
            if !diag.is_finite() || diag <= min_diag {
                ok = false;
                break;
            }
            l_out[i * d + i] = diag.sqrt();
        }
        if ok {
            return;
        }
    }
    // Diagonal fallback if severely rank-deficient
    for v in l_out[..d * d].iter_mut() {
        *v = 0.0;
    }
    for i in 0..d {
        l_out[i * d + i] = a[i * d + i].abs().max(1e-18).sqrt();
    }
}

fn chol_decomp(a: &[f64], d: usize) -> Vec<f64> {
    let mut l = vec![0.0_f64; d * d];
    chol_decomp_into(a, d, &mut l);
    l
}

fn chol_solve_vec_buf(l: &[f64], d: usize, b: &[f64], z: &mut [f64], x: &mut [f64]) {
    for i in 0..d {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * d + k] * z[k];
        }
        z[i] = s / l[i * d + i];
    }
    for i in (0..d).rev() {
        let mut s = z[i];
        for k in (i + 1)..d {
            s -= l[k * d + i] * x[k];
        }
        x[i] = s / l[i * d + i];
    }
}

fn chol_solve_vec(l: &[f64], d: usize, b: &[f64]) -> Vec<f64> {
    let mut z = vec![0.0_f64; d];
    let mut x = vec![0.0_f64; d];
    chol_solve_vec_buf(l, d, b, &mut z, &mut x);
    x
}

fn chol_inv_into(l: &[f64], d: usize, rhs: &mut [f64], z: &mut [f64], x: &mut [f64], inv_out: &mut [f64]) {
    for col in 0..d {
        for r in 0..d {
            rhs[r] = if r == col { 1.0 } else { 0.0 };
        }
        chol_solve_vec_buf(l, d, &rhs[..d], &mut z[..d], &mut x[..d]);
        for r in 0..d {
            inv_out[r * d + col] = x[r];
        }
    }
    for r in 0..d {
        for c in (r + 1)..d {
            let s = 0.5 * (inv_out[r * d + c] + inv_out[c * d + r]);
            inv_out[r * d + c] = s;
            inv_out[c * d + r] = s;
        }
    }
}

fn chol_inv(l: &[f64], d: usize) -> Vec<f64> {
    let mut rhs = vec![0.0_f64; d];
    let mut z = vec![0.0_f64; d];
    let mut x = vec![0.0_f64; d];
    let mut inv = vec![0.0_f64; d * d];
    chol_inv_into(l, d, &mut rhs, &mut z, &mut x, &mut inv);
    inv
}

#[inline]
fn chol_logdet(l: &[f64], d: usize) -> f64 {
    let mut s = 0.0_f64;
    for i in 0..d {
        s += l[i * d + i].max(1e-30).ln();
    }
    2.0 * s
}

fn chol_quad_buf(l: &[f64], d: usize, diff: &[f64], z: &mut [f64]) -> f64 {
    let mut q = 0.0_f64;
    for i in 0..d {
        let mut s = diff[i];
        for k in 0..i {
            s -= l[i * d + k] * z[k];
        }
        let zi = s / l[i * d + i];
        z[i] = zi;
        q += zi * zi;
    }
    q
}

#[inline]
fn clamp_sym_psd(m: &mut [f64], d: usize) {
    for j in 0..d {
        m[j * d + j] = m[j * d + j].max(0.0);
    }
    for r in 0..d {
        for c in (r + 1)..d {
            let mut s = 0.5 * (m[r * d + c] + m[c * d + r]);
            let cap = (m[r * d + r] * m[c * d + c]).sqrt();
            if s.abs() > cap {
                s = s.clamp(-cap, cap);
            }
            m[r * d + c] = s;
            m[c * d + r] = s;
        }
    }
}

// ---------- Standardization & Exact Multivariate Log-Likelihood ----------

fn standardize_inputs(
    y: &[Vec<f64>],
    cov: &[Vec<f64>],
) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
    let m = y.len();
    let d = y[0].len();
    let mut shifts = vec![0.0_f64; d];
    let mut scales = vec![1.0_f64; d];
    for j in 0..d {
        let mut psum = 0.0_f64;
        let mut wsum = 0.0_f64;
        for i in 0..m {
            let iv = 1.0 / cov[i][j * d + j].max(1e-18);
            psum += iv * y[i][j];
            wsum += iv;
        }
        let mu = psum / wsum.max(1e-18);
        let var_y: f64 = y.iter().map(|r| (r[j] - mu) * (r[j] - mu)).sum::<f64>() / (m as f64);
        let mean_v: f64 = cov.iter().map(|c| c[j * d + j]).sum::<f64>() / (m as f64);
        shifts[j] = mu;
        scales[j] = var_y.max(mean_v).max(1e-16).sqrt();
    }
    let mut ys = Vec::with_capacity(m);
    let mut cs = Vec::with_capacity(m);
    for i in 0..m {
        let mut yr = Vec::with_capacity(d);
        let mut cr = vec![0.0_f64; d * d];
        for j in 0..d {
            yr.push((y[i][j] - shifts[j]) / scales[j]);
            for k in 0..d {
                cr[j * d + k] = cov[i][j * d + k] / (scales[j] * scales[k]);
            }
        }
        for j in 0..d {
            cr[j * d + j] = cr[j * d + j].max(1e-8);
        }
        clamp_sym_psd(&mut cr, d);
        ys.push(yr);
        cs.push(cr);
    }
    (ys, cs, shifts, scales)
}

fn is_psd_tol(a: &[f64], d: usize, l_tmp: &mut [f64]) -> bool {
    for v in l_tmp[..d * d].iter_mut() {
        *v = 0.0;
    }
    for i in 0..d {
        for j in 0..i {
            let mut s = 0.5 * (a[i * d + j] + a[j * d + i]);
            for k in 0..j {
                s -= l_tmp[i * d + k] * l_tmp[j * d + k];
            }
            l_tmp[i * d + j] = s / l_tmp[j * d + j];
        }
        let mut diag = a[i * d + i] + 1e-12;
        for k in 0..i {
            let v = l_tmp[i * d + k];
            diag -= v * v;
        }
        if !diag.is_finite() || diag <= 1e-18 {
            return false;
        }
        l_tmp[i * d + i] = diag.sqrt();
    }
    true
}

fn eval_ll_k1_std(
    ys: &[Vec<f64>],
    cs: &[Vec<f64>],
    mu: &[f64],
    t_mat: &[f64],
    v_ic: &mut [f64],
    l_ic: &mut [f64],
    diff: &mut [f64],
    z_buf: &mut [f64],
) -> f64 {
    let m = ys.len();
    let d = mu.len();
    let d2 = d * d;
    let d_log2pi = (d as f64) * (2.0 * std::f64::consts::PI).ln();
    let mut ll = 0.0_f64;
    for i in 0..m {
        for idx in 0..d2 {
            v_ic[idx] = t_mat[idx] + cs[i][idx];
        }
        chol_decomp_into(v_ic, d, l_ic);
        for j in 0..d {
            diff[j] = ys[i][j] - mu[j];
        }
        let quad = chol_quad_buf(l_ic, d, diff, z_buf);
        ll -= 0.5 * (d_log2pi + chol_logdet(l_ic, d) + quad);
    }
    ll
}

#[allow(clippy::too_many_arguments)]
fn eval_ll_comp_std(
    ys: &[Vec<f64>],
    cs: &[Vec<f64>],
    comp: usize,
    k: usize,
    log_w_c: f64,
    mean_c: &[f64],
    tau_c: &[f64],
    lp_mat: &[f64],
    out_lp_c: &mut [f64],
    v_ic: &mut [f64],
    l_ic: &mut [f64],
    diff: &mut [f64],
    z_buf: &mut [f64],
) -> f64 {
    let m = ys.len();
    let d = mean_c.len();
    let d2 = d * d;
    let d_log2pi = (d as f64) * (2.0 * std::f64::consts::PI).ln();
    let mut ll = 0.0_f64;
    for i in 0..m {
        for idx in 0..d2 {
            v_ic[idx] = tau_c[idx] + cs[i][idx];
        }
        chol_decomp_into(v_ic, d, l_ic);
        for j in 0..d {
            diff[j] = ys[i][j] - mean_c[j];
        }
        let quad = chol_quad_buf(l_ic, d, diff, z_buf);
        let lp_c = log_w_c - 0.5 * (d_log2pi + chol_logdet(l_ic, d) + quad);
        out_lp_c[i] = lp_c;
        let row = &lp_mat[i * k..(i + 1) * k];
        let mut lse = lp_c;
        for c in 0..k {
            if c != comp && row[c] > lse {
                lse = row[c];
            }
        }
        let mut s_exp = (lp_c - lse).exp();
        for c in 0..k {
            if c != comp {
                s_exp += (row[c] - lse).exp();
            }
        }
        ll += lse + s_exp.ln();
    }
    ll
}

fn eval_ll_orig(
    y: &[Vec<f64>],
    cov: &[Vec<f64>],
    weights: &[f64],
    means: &[Vec<f64>],
    tau_cov: &[Vec<f64>],
) -> f64 {
    let k = weights.len();
    let d = y[0].len();
    let d_log2pi = (d as f64) * (2.0 * std::f64::consts::PI).ln();
    let mut v_ic = vec![0.0_f64; d * d];
    let mut l_ic = vec![0.0_f64; d * d];
    let mut diff = vec![0.0_f64; d];
    let mut z_buf = vec![0.0_f64; d];
    let mut lps = [0.0_f64; 16];
    let mut ll = 0.0_f64;
    for i in 0..y.len() {
        let mut lse = f64::NEG_INFINITY;
        for c in 0..k {
            for idx in 0..(d * d) {
                v_ic[idx] = tau_cov[c][idx] + cov[i][idx];
            }
            chol_decomp_into(&v_ic, d, &mut l_ic);
            for j in 0..d {
                diff[j] = y[i][j] - means[c][j];
            }
            let quad = chol_quad_buf(&l_ic, d, &diff, &mut z_buf);
            let lp = weights[c].max(1e-12).ln() - 0.5 * (d_log2pi + chol_logdet(&l_ic, d) + quad);
            lps[c] = lp;
            if lp > lse {
                lse = lp;
            }
        }
        let s: f64 = lps[..k].iter().map(|&v| (v - lse).exp()).sum();
        ll += lse + s.ln();
    }
    ll
}

// ---------- Full-Covariance Extreme Deconvolution ECM ----------

fn run_ecm_fit_std(
    ys: &[Vec<f64>],
    cs: &[Vec<f64>],
    k: usize,
    n_init: usize,
    max_iter: usize,
    tol: f64,
    min_cluster_frac: f64,
    seed: u64,
) -> StandardizedParams {
    let m = ys.len();
    let d = ys[0].len();
    let d2 = d * d;
    let d_log2pi = (d as f64) * (2.0 * std::f64::consts::PI).ln();

    // Workspace buffers allocated once per call
    let mut v_ic = vec![0.0_f64; d2];
    let mut l_ic = vec![0.0_f64; d2];
    let mut inv_v = vec![0.0_f64; d2];
    let mut w_ic = vec![0.0_f64; d2];
    let mut b_cov = vec![0.0_f64; d2];
    let mut diff = vec![0.0_f64; d];
    let mut b_hat = vec![0.0_f64; d];
    let mut z_buf = vec![0.0_f64; d];
    let mut rhs_buf = vec![0.0_f64; d];
    let mut x_buf = vec![0.0_f64; d];

    if k == 1 {
        let mut t_zero = vec![0.0_f64; d2];
        let mut p_sum0 = vec![0.0_f64; d2];
        let mut py_sum0 = vec![0.0_f64; d];
        for i in 0..m {
            chol_decomp_into(&cs[i], d, &mut l_ic);
            chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
            for r in 0..d {
                for c in 0..d {
                    let pv = inv_v[r * d + c];
                    p_sum0[r * d + c] += pv;
                    py_sum0[r] += pv * ys[i][c];
                }
            }
        }
        let mut mu_0 = vec![0.0_f64; d];
        chol_decomp_into(&p_sum0, d, &mut l_ic);
        chol_solve_vec_buf(&l_ic, d, &py_sum0, &mut z_buf, &mut mu_0);
        let ll_0 = eval_ll_k1_std(ys, cs, &mu_0, &t_zero, &mut v_ic, &mut l_ic, &mut diff, &mut z_buf);

        let mut t_mat = vec![0.0_f64; d2];
        for j in 0..d {
            t_mat[j * d + j] = 0.25;
        }
        let mut mu = vec![0.0_f64; d];
        let mut p_sum = vec![0.0_f64; d2];
        let mut py_sum = vec![0.0_f64; d];
        for i in 0..m {
            for idx in 0..d2 {
                v_ic[idx] = t_mat[idx] + cs[i][idx];
            }
            chol_decomp_into(&v_ic, d, &mut l_ic);
            chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
            for r in 0..d {
                for c in 0..d {
                    let pv = inv_v[r * d + c];
                    p_sum[r * d + c] += pv;
                    py_sum[r] += pv * ys[i][c];
                }
            }
        }
        chol_decomp_into(&p_sum, d, &mut l_ic);
        chol_solve_vec_buf(&l_ic, d, &py_sum, &mut z_buf, &mut mu);

        let mut prev_ll = f64::NEG_INFINITY;
        let mut ll = f64::NEG_INFINITY;
        let mut converged = false;
        let mut t_new = vec![0.0_f64; d2];
        let mut t_try = vec![0.0_f64; d2];
        let mut l_tmp = vec![0.0_f64; d2];
        let mut lp_sum = vec![0.0_f64; d2];

        for it in 0..max_iter {
            ll = 0.0;
            for v in lp_sum.iter_mut() {
                *v = 0.0;
            }
            for v in py_sum.iter_mut() {
                *v = 0.0;
            }
            for i in 0..m {
                for idx in 0..d2 {
                    v_ic[idx] = t_mat[idx] + cs[i][idx];
                }
                chol_decomp_into(&v_ic, d, &mut l_ic);
                for j in 0..d {
                    diff[j] = ys[i][j] - mu[j];
                }
                let quad = chol_quad_buf(&l_ic, d, &diff, &mut z_buf);
                ll -= 0.5 * (d_log2pi + chol_logdet(&l_ic, d) + quad);

                chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
                for r in 0..d {
                    for c in 0..d {
                        let pv = inv_v[r * d + c];
                        lp_sum[r * d + c] += pv;
                        py_sum[r] += pv * ys[i][c];
                    }
                }
            }
            if it > 2 && (ll - prev_ll).abs() <= tol * (1.0 + ll.abs()) {
                converged = true;
                break;
            }
            let max_diag = (0..d).map(|j| t_mat[j * d + j]).fold(0.0_f64, f64::max);
            if it > 1 && max_diag < 0.02 && ll_0 >= ll - 1e-8 {
                mu.copy_from_slice(&mu_0);
                t_mat.copy_from_slice(&t_zero);
                ll = ll_0;
                converged = true;
                break;
            }
            prev_ll = ll;

            // CM-step 1: precision-weighted GLS update for mu
            chol_decomp_into(&lp_sum, d, &mut l_ic);
            chol_solve_vec_buf(&l_ic, d, &py_sum, &mut z_buf, &mut mu);

            // CM-step 2: full-covariance T update using posterior latent mean & cov
            for v in t_new.iter_mut() {
                *v = 0.0;
            }
            for i in 0..m {
                for idx in 0..d2 {
                    v_ic[idx] = t_mat[idx] + cs[i][idx];
                }
                chol_decomp_into(&v_ic, d, &mut l_ic);
                chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
                for r in 0..d {
                    for c in 0..d {
                        let mut s = 0.0_f64;
                        for q in 0..d {
                            s += t_mat[r * d + q] * inv_v[q * d + c];
                        }
                        w_ic[r * d + c] = s;
                    }
                }
                for j in 0..d {
                    diff[j] = ys[i][j] - mu[j];
                }
                for r in 0..d {
                    let mut s = 0.0_f64;
                    for c in 0..d {
                        s += w_ic[r * d + c] * diff[c];
                    }
                    b_hat[r] = s; // = b_i - mu
                }
                for r in 0..d {
                    for c in 0..d {
                        let mut wt = 0.0_f64;
                        for q in 0..d {
                            wt += w_ic[r * d + q] * t_mat[q * d + c];
                        }
                        b_cov[r * d + c] = t_mat[r * d + c] - wt;
                    }
                }
                for r in 0..d {
                    for c in 0..d {
                        t_new[r * d + c] += b_hat[r] * b_hat[c] + b_cov[r * d + c];
                    }
                }
            }
            let inv_m = 1.0 / (m as f64);
            for v in t_new.iter_mut() {
                *v *= inv_m;
            }
            clamp_sym_psd(&mut t_new, d);

            // Monotone over-relaxation step for Steer 65(a) convergence
            let ll_em = eval_ll_k1_std(ys, cs, &mu, &t_new, &mut v_ic, &mut l_ic, &mut diff, &mut z_buf);
            let mut accepted = false;
            for &alpha in &[4.0_f64, 2.0, 1.5] {
                for idx in 0..d2 {
                    t_try[idx] = t_mat[idx] + alpha * (t_new[idx] - t_mat[idx]);
                }
                clamp_sym_psd(&mut t_try, d);
                if is_psd_tol(&t_try, d, &mut l_tmp) {
                    let ll_try = eval_ll_k1_std(ys, cs, &mu, &t_try, &mut v_ic, &mut l_ic, &mut diff, &mut z_buf);
                    if ll_try > ll_em + 1e-12 {
                        t_mat.copy_from_slice(&t_try);
                        accepted = true;
                        break;
                    }
                }
            }
            if !accepted {
                t_mat.copy_from_slice(&t_new);
            }
        }
        if !converged {
            ll = eval_ll_k1_std(ys, cs, &mu, &t_mat, &mut v_ic, &mut l_ic, &mut diff, &mut z_buf);
            if ll_0 >= ll - 1e-8 {
                mu.copy_from_slice(&mu_0);
                t_mat.copy_from_slice(&t_zero);
                ll = ll_0;
                converged = true;
            } else if (ll - prev_ll).abs() <= tol * (1.0 + ll.abs()) {
                converged = true;
            }
        }
        let _ = &mut t_zero;

        // Compute Fisher SE from (sum_i (T + S_i)^{-1})^{-1}
        for v in lp_sum.iter_mut() {
            *v = 0.0;
        }
        for i in 0..m {
            for idx in 0..d2 {
                v_ic[idx] = t_mat[idx] + cs[i][idx];
            }
            chol_decomp_into(&v_ic, d, &mut l_ic);
            chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
            for idx in 0..d2 {
                lp_sum[idx] += inv_v[idx];
            }
        }
        chol_decomp_into(&lp_sum, d, &mut l_ic);
        chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
        let se: Vec<f64> = (0..d).map(|j| inv_v[j * d + j].max(0.0).sqrt()).collect();

        return StandardizedParams {
            k: 1,
            d,
            weights: vec![1.0],
            means: vec![mu],
            tau_cov: vec![t_mat],
            ll,
            converged,
            valid_min_size: true,
            assignments: vec![0; m],
            max_probs: vec![1.0; m],
            n_assigned: vec![m],
            mean_se: vec![se],
        };
    }

    let mut best: Option<StandardizedParams> = None;
    let n_starts = n_init.max(1);
    let mut t_new = vec![0.0_f64; d2];
    let mut p_sum = vec![0.0_f64; d2];
    let mut py_sum = vec![0.0_f64; d];
    let mut mu_new = vec![0.0_f64; d];

    for init_i in 0..n_starts {
        let mut rng = ChaCha8Rng::seed_from_u64(
            seed.wrapping_add((k as u64) * 1_000_003) ^ ((init_i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
        );
        let mut centers: Vec<Vec<f64>> = Vec::with_capacity(k);
        if init_i == 0 {
            let mut best_j = 0usize;
            let mut best_var = -1.0_f64;
            for j in 0..d {
                let v: f64 = ys.iter().map(|r| r[j] * r[j]).sum();
                if v > best_var {
                    best_var = v;
                    best_j = j;
                }
            }
            let mut ord: Vec<usize> = (0..m).collect();
            ord.sort_by(|&a, &b| ys[a][best_j].total_cmp(&ys[b][best_j]));
            for c in 0..k {
                let q_idx = ((2 * c + 1) * m) / (2 * k);
                centers.push(ys[ord[q_idx.min(m - 1)]].clone());
            }
        } else {
            let first = rng.gen_range(0..m);
            centers.push(ys[first].clone());
            let mut dist2 = vec![f64::INFINITY; m];
            for _ in 1..k {
                let mut sum_d = 0.0_f64;
                for i in 0..m {
                    let last = centers.last().unwrap();
                    let d2v: f64 = (0..d).map(|j| (ys[i][j] - last[j]).powi(2)).sum();
                    if d2v < dist2[i] {
                        dist2[i] = d2v;
                    }
                    sum_d += dist2[i];
                }
                let pick = if sum_d <= 1e-18 {
                    rng.gen_range(0..m)
                } else {
                    let target = rng.gen::<f64>() * sum_d;
                    let mut cum = 0.0_f64;
                    let mut chosen = m - 1;
                    for i in 0..m {
                        cum += dist2[i];
                        if cum >= target {
                            chosen = i;
                            break;
                        }
                    }
                    chosen
                };
                centers.push(ys[pick].clone());
            }
        }

        let mut weights = vec![1.0 / (k as f64); k];
        let mut means = centers;
        let mut tau_cov: Vec<Vec<f64>> = (0..k)
            .map(|_| {
                let mut tm = vec![0.0_f64; d2];
                for j in 0..d {
                    tm[j * d + j] = 0.35;
                }
                tm
            })
            .collect();
        let mut r_mat = vec![0.0_f64; m * k];
        let mut lp_mat = vec![0.0_f64; m * k];
        let mut n_k = vec![0.0_f64; k];
        let mut old_weights = weights.clone();
        let mut inv_v_cache = vec![0.0_f64; m * d2];
        let mut old_tc = vec![0.0_f64; d2];
        let mut best_t = vec![0.0_f64; d2];
        let mut t_try_c = vec![0.0_f64; d2];
        let mut l_tmp_c = vec![0.0_f64; d2];
        let mut cand_lps = vec![0.0_f64; m];
        let mut best_lps = vec![0.0_f64; m];
        let mut prev_ll = f64::NEG_INFINITY;
        let mut ll = f64::NEG_INFINITY;
        let mut converged = false;

        for it in 0..max_iter {
            ll = 0.0;
            for i in 0..m {
                let mut lse = f64::NEG_INFINITY;
                let row = &mut r_mat[i * k..(i + 1) * k];
                let lp_row = &mut lp_mat[i * k..(i + 1) * k];
                for c in 0..k {
                    for idx in 0..d2 {
                        v_ic[idx] = tau_cov[c][idx] + cs[i][idx];
                    }
                    chol_decomp_into(&v_ic, d, &mut l_ic);
                    for j in 0..d {
                        diff[j] = ys[i][j] - means[c][j];
                    }
                    let quad = chol_quad_buf(&l_ic, d, &diff, &mut z_buf);
                    let lp = weights[c].max(1e-12).ln() - 0.5 * (d_log2pi + chol_logdet(&l_ic, d) + quad);
                    row[c] = lp;
                    lp_row[c] = lp;
                    if lp > lse {
                        lse = lp;
                    }
                }
                let mut s_exp = 0.0_f64;
                for c in 0..k {
                    let e = (row[c] - lse).exp();
                    row[c] = e;
                    s_exp += e;
                }
                let inv_s = 1.0 / s_exp.max(1e-30);
                for c in 0..k {
                    row[c] *= inv_s;
                }
                ll += lse + s_exp.ln();
            }

            if it > 2 && (ll - prev_ll).abs() <= tol * (1.0 + ll.abs()) {
                converged = true;
                break;
            }
            prev_ll = ll;

            for v in n_k.iter_mut() {
                *v = 0.0;
            }
            for i in 0..m {
                let row = &r_mat[i * k..(i + 1) * k];
                for c in 0..k {
                    n_k[c] += row[c];
                }
            }
            old_weights.copy_from_slice(&weights);
            let mut w_tot = 0.0_f64;
            for c in 0..k {
                weights[c] = (n_k[c] / (m as f64)).max(1e-4);
                w_tot += weights[c];
            }
            for c in 0..k {
                weights[c] /= w_tot;
                let dlw = weights[c].max(1e-12).ln() - old_weights[c].max(1e-12).ln();
                if dlw != 0.0 {
                    for i in 0..m {
                        lp_mat[i * k + c] += dlw;
                    }
                }
            }

            for c in 0..k {
                old_tc.copy_from_slice(&tau_cov[c]);
                let nc = n_k[c].max(1e-12);
                for v in p_sum.iter_mut() {
                    *v = 0.0;
                }
                for v in py_sum.iter_mut() {
                    *v = 0.0;
                }
                for i in 0..m {
                    let rik = r_mat[i * k + c];
                    if rik <= 0.0 {
                        continue;
                    }
                    for idx in 0..d2 {
                        v_ic[idx] = tau_cov[c][idx] + cs[i][idx];
                    }
                    chol_decomp_into(&v_ic, d, &mut l_ic);
                    let inv_slice = &mut inv_v_cache[i * d2..(i + 1) * d2];
                    chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, inv_slice);
                    for r in 0..d {
                        for col in 0..d {
                            let pv = rik * inv_slice[r * d + col];
                            p_sum[r * d + col] += pv;
                            py_sum[r] += pv * ys[i][col];
                        }
                    }
                }
                // Check precision conditioning before solving for mu_new
                let mut max_dm = 0.0_f64;
                let tr_p: f64 = (0..d).map(|j| p_sum[j * d + j]).sum();
                if tr_p > 1e-12 {
                    chol_decomp_into(&p_sum, d, &mut l_ic);
                    chol_solve_vec_buf(&l_ic, d, &py_sum, &mut z_buf, &mut mu_new);
                    for j in 0..d {
                        let dm = (mu_new[j] - means[c][j]).abs();
                        if dm > max_dm {
                            max_dm = dm;
                        }
                    }
                    means[c].copy_from_slice(&mu_new);
                }

                for v in t_new.iter_mut() {
                    *v = 0.0;
                }
                for i in 0..m {
                    let rik = r_mat[i * k + c];
                    if rik <= 0.0 {
                        continue;
                    }
                    let inv_slice = &inv_v_cache[i * d2..(i + 1) * d2];
                    for r in 0..d {
                        for col in 0..d {
                            let mut s = 0.0_f64;
                            for q in 0..d {
                                s += tau_cov[c][r * d + q] * inv_slice[q * d + col];
                            }
                            w_ic[r * d + col] = s;
                        }
                    }
                    for j in 0..d {
                        diff[j] = ys[i][j] - means[c][j];
                    }
                    for r in 0..d {
                        let mut s = 0.0_f64;
                        for col in 0..d {
                            s += w_ic[r * d + col] * diff[col];
                        }
                        b_hat[r] = s;
                    }
                    for r in 0..d {
                        for col in 0..d {
                            let mut wt = 0.0_f64;
                            for q in 0..d {
                                wt += w_ic[r * d + q] * tau_cov[c][q * d + col];
                            }
                            b_cov[r * d + col] = tau_cov[c][r * d + col] - wt;
                        }
                    }
                    for r in 0..d {
                        for col in 0..d {
                            t_new[r * d + col] += rik * (b_hat[r] * b_hat[col] + b_cov[r * d + col]);
                        }
                    }
                }
                let inv_nc = 1.0 / nc;
                for v in t_new.iter_mut() {
                    *v *= inv_nc;
                }
                clamp_sym_psd(&mut t_new, d);
                let max_dt = (0..d2).map(|idx| (t_new[idx] - old_tc[idx]).abs()).fold(0.0_f64, f64::max);
                if max_dt <= 1e-10 && max_dm <= 1e-10 {
                    tau_cov[c].copy_from_slice(&t_new);
                    continue;
                }
                let log_wc = weights[c].max(1e-12).ln();
                let mut best_ll_c = eval_ll_comp_std(
                    ys, cs, c, k, log_wc, &means[c], &t_new, &lp_mat, &mut best_lps,
                    &mut v_ic, &mut l_ic, &mut diff, &mut z_buf,
                );
                best_t.copy_from_slice(&t_new);
                for &alpha in &[4.0_f64, 2.5, 1.5] {
                    for idx in 0..d2 {
                        t_try_c[idx] = old_tc[idx] + alpha * (t_new[idx] - old_tc[idx]);
                    }
                    clamp_sym_psd(&mut t_try_c, d);
                    if is_psd_tol(&t_try_c, d, &mut l_tmp_c) {
                        let ll_try = eval_ll_comp_std(
                            ys, cs, c, k, log_wc, &means[c], &t_try_c, &lp_mat, &mut cand_lps,
                            &mut v_ic, &mut l_ic, &mut diff, &mut z_buf,
                        );
                        if ll_try > best_ll_c + 1e-12 {
                            best_ll_c = ll_try;
                            best_t.copy_from_slice(&t_try_c);
                            best_lps.copy_from_slice(&cand_lps);
                            break;
                        }
                    }
                }
                let max_d_c = (0..d).map(|j| best_t[j * d + j]).fold(0.0_f64, f64::max);
                if max_d_c > 0.0 && max_d_c < 0.05 {
                    for v in t_try_c.iter_mut() {
                        *v = 0.0;
                    }
                    let ll_z = eval_ll_comp_std(
                        ys, cs, c, k, log_wc, &means[c], &t_try_c, &lp_mat, &mut cand_lps,
                        &mut v_ic, &mut l_ic, &mut diff, &mut z_buf,
                    );
                    if ll_z >= best_ll_c - 1e-10 {
                        best_t.copy_from_slice(&t_try_c);
                        best_lps.copy_from_slice(&cand_lps);
                    }
                }
                tau_cov[c].copy_from_slice(&best_t);
                for i in 0..m {
                    lp_mat[i * k + c] = best_lps[i];
                }
            }
        }
        if !converged {
            ll = 0.0;
            for i in 0..m {
                let mut lse = f64::NEG_INFINITY;
                let row = &mut r_mat[i * k..(i + 1) * k];
                for c in 0..k {
                    for idx in 0..d2 {
                        v_ic[idx] = tau_cov[c][idx] + cs[i][idx];
                    }
                    chol_decomp_into(&v_ic, d, &mut l_ic);
                    for j in 0..d {
                        diff[j] = ys[i][j] - means[c][j];
                    }
                    let quad = chol_quad_buf(&l_ic, d, &diff, &mut z_buf);
                    let lp = weights[c].max(1e-12).ln() - 0.5 * (d_log2pi + chol_logdet(&l_ic, d) + quad);
                    row[c] = lp;
                    if lp > lse {
                        lse = lp;
                    }
                }
                let mut s_exp = 0.0_f64;
                for c in 0..k {
                    let e = (row[c] - lse).exp();
                    row[c] = e;
                    s_exp += e;
                }
                let inv_s = 1.0 / s_exp.max(1e-30);
                for c in 0..k {
                    row[c] *= inv_s;
                }
                ll += lse + s_exp.ln();
            }
            if (ll - prev_ll).abs() <= tol * (1.0 + ll.abs()) {
                converged = true;
            }
        }

        let mut assignments = vec![0usize; m];
        let mut max_probs = vec![0.0_f64; m];
        let mut n_assigned = vec![0usize; k];
        for i in 0..m {
            let row = &r_mat[i * k..(i + 1) * k];
            let mut best_c = 0usize;
            let mut best_p = -1.0_f64;
            for (c, &p) in row.iter().enumerate() {
                if p > best_p {
                    best_p = p;
                    best_c = c;
                }
            }
            assignments[i] = best_c;
            max_probs[i] = best_p;
            n_assigned[best_c] += 1;
        }
        let min_cnt = ((min_cluster_frac * (m as f64)).ceil() as usize).max(3);
        let min_assigned = n_assigned.iter().copied().min().unwrap_or(0);
        let min_w = weights.iter().copied().fold(f64::INFINITY, f64::min);
        let valid_min_size = min_assigned >= min_cnt && min_w >= 0.5 * min_cluster_frac;

        let mut mean_se = vec![vec![0.0_f64; d]; k];
        for c in 0..k {
            for v in p_sum.iter_mut() {
                *v = 0.0;
            }
            for i in 0..m {
                let rik = r_mat[i * k + c];
                if rik <= 0.0 {
                    continue;
                }
                for idx in 0..d2 {
                    v_ic[idx] = tau_cov[c][idx] + cs[i][idx];
                }
                chol_decomp_into(&v_ic, d, &mut l_ic);
                chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
                for idx in 0..d2 {
                    p_sum[idx] += rik * inv_v[idx];
                }
            }
            let tr_p: f64 = (0..d).map(|j| p_sum[j * d + j]).sum();
            if tr_p > 1e-12 {
                chol_decomp_into(&p_sum, d, &mut l_ic);
                chol_inv_into(&l_ic, d, &mut rhs_buf, &mut z_buf, &mut x_buf, &mut inv_v);
                for j in 0..d {
                    mean_se[c][j] = inv_v[j * d + j].max(0.0).sqrt();
                }
            } else {
                for j in 0..d {
                    mean_se[c][j] = 1e6;
                }
            }
        }

        let cand = StandardizedParams {
            k,
            d,
            weights,
            means,
            tau_cov,
            ll,
            converged,
            valid_min_size,
            assignments,
            max_probs,
            n_assigned,
            mean_se,
        };
        let take = match &best {
            None => true,
            Some(prev) => {
                if cand.valid_min_size != prev.valid_min_size {
                    cand.valid_min_size
                } else {
                    cand.ll > prev.ll
                }
            }
        };
        if take {
            best = Some(cand);
        }
    }
    best.unwrap()
}

fn unstandardize(
    std_p: &StandardizedParams,
    shifts: &[f64],
    scales: &[f64],
    y_orig: &[Vec<f64>],
    cov_orig: &[Vec<f64>],
) -> GmmFitSummary {
    let m = y_orig.len();
    let d = std_p.d;
    let k = std_p.k;
    let mut comp_pairs: Vec<(usize, GmmComponentSummary)> = (0..k)
        .map(|c| {
            let mut mean = Vec::with_capacity(d);
            let mut tau_sd = Vec::with_capacity(d);
            let mut tau_cov_o = vec![0.0_f64; d * d];
            let mut se = Vec::with_capacity(d);
            for j in 0..d {
                mean.push(shifts[j] + scales[j] * std_p.means[c][j]);
                se.push(scales[j] * std_p.mean_se[c][j]);
                for col in 0..d {
                    tau_cov_o[j * d + col] = scales[j] * scales[col] * std_p.tau_cov[c][j * d + col];
                }
                tau_sd.push(tau_cov_o[j * d + j].max(0.0).sqrt());
            }
            (
                c,
                GmmComponentSummary {
                    k_idx: c,
                    weight: std_p.weights[c],
                    n_assigned: std_p.n_assigned[c],
                    mean,
                    tau_sd,
                    tau_cov: tau_cov_o,
                    mean_se: se,
                },
            )
        })
        .collect();
    comp_pairs.sort_by(|a, b| {
        b.1.weight
            .total_cmp(&a.1.weight)
            .then_with(|| a.1.mean[0].total_cmp(&b.1.mean[0]))
    });
    let mut components = Vec::with_capacity(k);
    for (new_i, (_, mut comp)) in comp_pairs.into_iter().enumerate() {
        comp.k_idx = new_i;
        components.push(comp);
    }
    let weights_o: Vec<f64> = components.iter().map(|c| c.weight).collect();
    let means_o: Vec<Vec<f64>> = components.iter().map(|c| c.mean.clone()).collect();
    let tau_covs_o: Vec<Vec<f64>> = components.iter().map(|c| c.tau_cov.clone()).collect();
    let ll_orig = eval_ll_orig(y_orig, cov_orig, &weights_o, &means_o, &tau_covs_o);
    let n_params = (k * (1 + d + d * (d + 1) / 2) - 1) as f64;
    let bic = -2.0 * ll_orig + n_params * (m as f64).ln();
    GmmFitSummary {
        k,
        log_likelihood: ll_orig,
        bic,
        converged: std_p.converged,
        valid_min_size: std_p.valid_min_size,
        components,
    }
}

fn remap_assignments(std_p: &StandardizedParams, shifts: &[f64], scales: &[f64]) -> Vec<usize> {
    let k = std_p.k;
    let mut order: Vec<usize> = (0..k).collect();
    order.sort_by(|&a, &b| {
        let ma0 = shifts[0] + scales[0] * std_p.means[a][0];
        let mb0 = shifts[0] + scales[0] * std_p.means[b][0];
        std_p.weights[b].total_cmp(&std_p.weights[a]).then_with(|| ma0.total_cmp(&mb0))
    });
    let mut inv = vec![0usize; k];
    for (new_i, &old_i) in order.iter().enumerate() {
        inv[old_i] = new_i;
    }
    std_p.assignments.iter().map(|&a| inv[a]).collect()
}

pub fn fit_heteroscedastic_gmm_split_halves(
    level: &str,
    feature_names: &[String],
    unit_ids: &[String],
    y_full: &[Vec<f64>],
    cov_full: &[Vec<f64>],
    half_data: Option<(&[Vec<f64>], &[Vec<f64>], &[Vec<f64>], &[Vec<f64>])>,
    n_input_events: usize,
    n_thinned_events: usize,
    n_matched_events: usize,
    n_units_raw: usize,
    cfg: &HeteroscedasticGmmConfig,
) -> ClusteringResult {
    let m = y_full.len();
    let d = feature_names.len();
    let min_m = (2 * cfg.k_max.max(2) + d).max(10);
    if m < min_m || d == 0 {
        let empty_fit = GmmFitSummary {
            k: 1,
            log_likelihood: 0.0,
            bic: 0.0,
            converged: false,
            valid_min_size: false,
            components: Vec::new(),
        };
        return ClusteringResult {
            level: level.to_string(),
            feature_names: feature_names.to_vec(),
            n_input_events,
            n_thinned_events,
            n_matched_events,
            n_units_raw,
            n_units_qualified: m,
            selected_k: 1,
            k_bic_candidate: 1,
            bic_by_k: Vec::new(),
            lrt_2_vs_1: 0.0,
            p_boot_2vs1: 1.0,
            lrt_best_vs_1: 0.0,
            p_homogeneity_k1: 1.0,
            ratio_tau_to_se_k1: 0.0,
            split_half_ari: None,
            cross_half_delta_ll: None,
            cluster_call: "INSUFFICIENT_DATA".to_string(),
            fits: Vec::new(),
            best_fit: empty_fit,
            unit_ids: unit_ids.to_vec(),
            unit_assignments: Vec::new(),
            unit_max_prob: Vec::new(),
            unit_y: Vec::new(),
            unit_se: Vec::new(),
            warning: Some(format!("Too few qualified units M={m} (< {min_m}).")),
        };
    }

    let (ys, cs, shifts, scales) = standardize_inputs(y_full, cov_full);
    let k_max = cfg.k_max.clamp(2, 6);
    let mut std_fits: Vec<StandardizedParams> = Vec::with_capacity(k_max);
    let mut fits: Vec<GmmFitSummary> = Vec::with_capacity(k_max);
    let mut bic_by_k: Vec<f64> = Vec::with_capacity(k_max);

    for k in 1..=k_max {
        let sp = run_ecm_fit_std(&ys, &cs, k, cfg.n_init, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed);
        let sum_f = unstandardize(&sp, &shifts, &scales, y_full, cov_full);
        bic_by_k.push(sum_f.bic);
        fits.push(sum_f);
        std_fits.push(sp);
    }

    // K=1 Mahalanobis Cochran Q homogeneity test
    let d2 = d * d;
    let mut p_sum = vec![0.0_f64; d2];
    let mut py_sum = vec![0.0_f64; d];
    let mut p_mats: Vec<Vec<f64>> = Vec::with_capacity(m);
    for i in 0..m {
        let l_i = chol_decomp(&cov_full[i], d);
        let p_i = chol_inv(&l_i, d);
        for r in 0..d {
            for c in 0..d {
                let pv = p_i[r * d + c];
                p_sum[r * d + c] += pv;
                py_sum[r] += pv * y_full[i][c];
            }
        }
        p_mats.push(p_i);
    }
    let l_tot = chol_decomp(&p_sum, d);
    let mu_hat = chol_solve_vec(&l_tot, d, &py_sum);
    let mut q_tot = 0.0_f64;
    let mut diff_q = vec![0.0_f64; d];
    for i in 0..m {
        for j in 0..d {
            diff_q[j] = y_full[i][j] - mu_hat[j];
        }
        let p_i = &p_mats[i];
        let mut qi = 0.0_f64;
        for r in 0..d {
            for c in 0..d {
                qi += diff_q[r] * p_i[r * d + c] * diff_q[c];
            }
        }
        q_tot += qi.max(0.0);
    }
    let df_q = ((m - 1) * d).max(1) as f64;
    let two_nine = 2.0 / (9.0 * df_q);
    let z_wh = ((q_tot / df_q).powf(1.0 / 3.0) - (1.0 - two_nine)) / two_nine.sqrt();
    let p_homogeneity_k1 = if z_wh > 0.0 {
        0.5 * erfc_abs(z_wh / std::f64::consts::SQRT_2)
    } else {
        1.0
    };

    let mut ratio_sum = 0.0_f64;
    for j in 0..d {
        let mean_v_j: f64 = cov_full.iter().map(|c| c[j * d + j]).sum::<f64>() / (m as f64);
        let tau1_sq = fits[0].components[0].tau_cov[j * d + j].max(0.0);
        ratio_sum += tau1_sq / mean_v_j.max(1e-18);
    }
    let ratio_tau_to_se_k1 = ratio_sum / (d as f64);

    // Best valid BIC candidate among K >= 1
    let mut best_k_idx = 0usize;
    let mut best_bic = bic_by_k[0];
    for idx in 1..k_max {
        if fits[idx].valid_min_size && bic_by_k[idx] < best_bic {
            best_bic = bic_by_k[idx];
            best_k_idx = idx;
        }
    }
    let k_bic_candidate = best_k_idx + 1;
    let lrt_2_vs_1 = 2.0 * (fits[1].log_likelihood - fits[0].log_likelihood).max(0.0);
    let lrt_best_vs_1 = 2.0 * (fits[best_k_idx].log_likelihood - fits[0].log_likelihood).max(0.0);

    // Parametric bootstrap LRT under fitted full-covariance K=1 null N(mu_1, T_1 + S_i)
    let nb = cfg.n_boot.max(19);
    let mu1_s = &std_fits[0].means[0];
    let t1_s = &std_fits[0].tau_cov[0];
    let unit_chol_null: Vec<Vec<f64>> = (0..m)
        .map(|i| {
            let mut v_i = vec![0.0_f64; d2];
            for idx in 0..d2 {
                v_i[idx] = t1_s[idx] + cs[i][idx];
            }
            chol_decomp(&v_i, d)
        })
        .collect();
    let n_boot_init = cfg.n_init.min(4).max(2);
    let ge_boot: usize = if lrt_2_vs_1 <= 1e-9 {
        nb
    } else {
        (0..nb)
            .into_par_iter()
            .filter(|&bi| {
                let mut rng = ChaCha8Rng::seed_from_u64(
                    cfg.seed.wrapping_add(77_000_003) ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
                );
                let mut yb = vec![vec![0.0_f64; d]; m];
                let mut zvec = vec![0.0_f64; d];
                for i in 0..m {
                    for j in 0..d {
                        let u1: f64 = rng.gen::<f64>().clamp(1e-12, 1.0 - 1e-12);
                        let u2: f64 = rng.gen::<f64>();
                        zvec[j] = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                    }
                    let l_i = &unit_chol_null[i];
                    for r in 0..d {
                        let mut delta = 0.0_f64;
                        for c in 0..=r {
                            delta += l_i[r * d + c] * zvec[c];
                        }
                        yb[i][r] = mu1_s[r] + delta;
                    }
                }
                let f1 = run_ecm_fit_std(&yb, &cs, 1, 1, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed + bi as u64);
                let f2 = run_ecm_fit_std(
                    &yb, &cs, 2, n_boot_init, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed.wrapping_add(1000) + bi as u64,
                );
                let lrt_b = 2.0 * (f2.ll - f1.ll).max(0.0);
                lrt_b >= lrt_2_vs_1 - 1e-9
            })
            .count()
    };
    let p_boot_2vs1 = ((1 + ge_boot) as f64) / ((nb + 1) as f64);

    // Split-half replication when k_bic_candidate >= 2
    let (split_half_ari, cross_half_delta_ll) = if let Some((ya, ca, yb, cb)) = half_data {
        if k_bic_candidate >= 2 {
            let (ysa, csa, sh_a, sc_a) = standardize_inputs(ya, ca);
            let (ysb, csb, sh_b, sc_b) = standardize_inputs(yb, cb);
            let fa_1 = unstandardize(
                &run_ecm_fit_std(&ysa, &csa, 1, 1, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed + 11),
                &sh_a, &sc_a, ya, ca,
            );
            let sa_k = run_ecm_fit_std(&ysa, &csa, k_bic_candidate, cfg.n_init, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed + 13);
            let fa_k = unstandardize(&sa_k, &sh_a, &sc_a, ya, ca);
            let la = remap_assignments(&sa_k, &sh_a, &sc_a);

            let fb_1 = unstandardize(
                &run_ecm_fit_std(&ysb, &csb, 1, 1, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed + 17),
                &sh_b, &sc_b, yb, cb,
            );
            let sb_k = run_ecm_fit_std(&ysb, &csb, k_bic_candidate, cfg.n_init, cfg.max_iter, cfg.tol, cfg.min_cluster_frac, cfg.seed + 19);
            let fb_k = unstandardize(&sb_k, &sh_b, &sc_b, yb, cb);
            let lb = remap_assignments(&sb_k, &sh_b, &sc_b);

            let ari = adjusted_rand_index(&la, &lb);
            let ll_on_b_k = eval_ll_orig(
                yb, cb,
                &fa_k.components.iter().map(|c| c.weight).collect::<Vec<_>>(),
                &fa_k.components.iter().map(|c| c.mean.clone()).collect::<Vec<_>>(),
                &fa_k.components.iter().map(|c| c.tau_cov.clone()).collect::<Vec<_>>(),
            );
            let ll_on_b_1 = eval_ll_orig(
                yb, cb,
                &[1.0],
                &[fa_1.components[0].mean.clone()],
                &[fa_1.components[0].tau_cov.clone()],
            );
            let ll_on_a_k = eval_ll_orig(
                ya, ca,
                &fb_k.components.iter().map(|c| c.weight).collect::<Vec<_>>(),
                &fb_k.components.iter().map(|c| c.mean.clone()).collect::<Vec<_>>(),
                &fb_k.components.iter().map(|c| c.tau_cov.clone()).collect::<Vec<_>>(),
            );
            let ll_on_a_1 = eval_ll_orig(
                ya, ca,
                &[1.0],
                &[fb_1.components[0].mean.clone()],
                &[fb_1.components[0].tau_cov.clone()],
            );
            let dll = 0.5 * ((ll_on_b_k - ll_on_b_1) + (ll_on_a_k - ll_on_a_1));
            (Some(ari), Some(dll))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    let bic_gain = bic_by_k[0] - bic_by_k[best_k_idx];
    let any_non_conv = !fits[0].converged || !fits[best_k_idx].converged;
    let (selected_k, chosen_idx, cluster_call, warning_msg) = if any_non_conv {
        (
            1,
            0,
            "NON_CONVERGED".to_string(),
            Some(format!(
                "ECM fit did not converge within max_iter={} (k1_conv={}, kbic{}_conv={}).",
                cfg.max_iter, fits[0].converged, k_bic_candidate, fits[best_k_idx].converged
            )),
        )
    } else if k_bic_candidate >= 2 && p_boot_2vs1 <= 0.05 && bic_gain > 6.0 {
        if let (Some(ari), Some(dll)) = (split_half_ari, cross_half_delta_ll) {
            if ari >= 0.25 && dll > 0.0 {
                (k_bic_candidate, best_k_idx, "REPLICATED_SUBGROUPS".to_string(), None)
            } else {
                (1, 0, "UNRESOLVED_DISCRETE_VS_CONTINUOUS".to_string(), None)
            }
        } else {
            (k_bic_candidate, best_k_idx, "UNREPLICATED_SUBGROUPS".to_string(), None)
        }
    } else if p_boot_2vs1 <= 0.05 {
        (1, 0, "UNRESOLVED_DISCRETE_VS_CONTINUOUS".to_string(), None)
    } else {
        (1, 0, "UNIMODAL_K1".to_string(), None)
    };

    let unit_assignments = remap_assignments(&std_fits[chosen_idx], &shifts, &scales);
    let unit_max_prob = std_fits[chosen_idx].max_probs.clone();
    let unit_se: Vec<Vec<f64>> = cov_full
        .iter()
        .map(|row| (0..d).map(|j| row[j * d + j].max(0.0).sqrt()).collect())
        .collect();

    ClusteringResult {
        level: level.to_string(),
        feature_names: feature_names.to_vec(),
        n_input_events,
        n_thinned_events,
        n_matched_events,
        n_units_raw,
        n_units_qualified: m,
        selected_k,
        k_bic_candidate,
        bic_by_k,
        lrt_2_vs_1,
        p_boot_2vs1,
        lrt_best_vs_1,
        p_homogeneity_k1,
        ratio_tau_to_se_k1,
        split_half_ari,
        cross_half_delta_ll,
        cluster_call,
        best_fit: fits[chosen_idx].clone(),
        fits,
        unit_ids: unit_ids.to_vec(),
        unit_assignments,
        unit_max_prob,
        unit_y: y_full.to_vec(),
        unit_se,
        warning: warning_msg,
    }
}

// ---------- Per-Event Feature Extraction ----------

struct ExtractedEvent147 {
    ci: usize,
    p_orig: i64,
    grp: i32,
    ev_w: f64,
    d_rot: Complex64,
    q_rot: f64,
    dx: [f64; 7],
    d_gc: f64,
    tw_xtx: [[f64; 7]; 7],
    tw_xty: [f64; 7],
}

fn extract_matched_147_events(
    corpus: &TranslationalCorpus,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
    groups_by_c: Option<&BTreeMap<String, Vec<i32>>>,
    mask_radius: i32,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    seed: u64,
) -> (usize, usize, Vec<ExtractedEvent147>) {
    let mut n_in = 0usize;
    let mut thinned: Vec<(usize, i64, i8, i32)> = Vec::new();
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

        let mut valid: Vec<(i64, i8, i32)> = Vec::new();
        for (i, &p) in raw.iter().enumerate() {
            if p >= 252 && p + 252 < l && w[p as usize] != 0 {
                let s = str_arr.map(|sa| if sa[i] < 0 { -1 } else { 1 }).unwrap_or(1);
                let g = grp_arr.map(|ga| ga[i]).unwrap_or(-1);
                valid.push((p, s, g));
            }
        }
        if valid.is_empty() {
            continue;
        }
        valid.sort_by_key(|&(p, _, _)| p);
        valid.dedup_by_key(|x| x.0);
        if thin_bp <= 0 || valid.len() <= 1 {
            for (p, s, g) in valid {
                thinned.push((ci, p, s, g));
            }
            continue;
        }
        let n_u = valid.len();
        let mut rng = ChaCha8Rng::seed_from_u64(seed.wrapping_add((ci as u64) * 131 + 17));
        let mut order: Vec<usize> = (0..n_u).collect();
        for i in (1..n_u).rev() {
            let j = rng.gen_range(0..=i);
            order.swap(i, j);
        }
        let pos_only: Vec<i64> = valid.iter().map(|&(p, _, _)| p).collect();
        let mut used = vec![false; n_u];
        let mut kept_local = Vec::new();
        for idx in order {
            if used[idx] {
                continue;
            }
            let p = pos_only[idx];
            kept_local.push(valid[idx]);
            let l_lo = pos_only.partition_point(|&v| v < p - thin_bp + 1);
            let l_hi = pos_only.partition_point(|&v| v < p + thin_bp);
            for u in &mut used[l_lo..l_hi] {
                *u = true;
            }
        }
        kept_local.sort_by_key(|&(p, _, _)| p);
        for (p, s, g) in kept_local {
            thinned.push((ci, p, s, g));
        }
    }

    let n_thinned = thinned.len();
    if let Some(cap) = max_events {
        if cap > 0 && thinned.len() > cap {
            let mut rng = ChaCha8Rng::seed_from_u64(seed.wrapping_add(99991));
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
        return (n_in, n_thinned, Vec::new());
    }

    let t_s = t_step_146();
    let mat_147 = build_masked_gls_matrix(&t_s, &[F0, 1.0 / 7.5, 1.0 / 15.0], mask_radius as f64, Taper::Dpss, 1.0);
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

    let tmpls = load_mouse_templates();
    let best_m = *tmpls.keys().min_by_key(|&&k| (k - mask_radius).abs()).expect("templates loaded");
    let tmpl = &tmpls[&best_m];
    let mut w12_lr = [0.0_f64; 17];
    let mut w12_li = [0.0_f64; 17];
    for d in 0..16 {
        w12_lr[d] = tmpl.w12_conj[d].re;
        w12_li[d] = tmpl.w12_conj[d].im;
    }

    let x_comp: Vec<i32> = (-200..=200).collect();
    let comp_core_idx: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() > mask_radius && x.abs() <= 65).map(|(i, _)| i).collect();
    let comp_flank_idx: Vec<usize> = x_comp.iter().enumerate().filter(|&(_, &x)| x.abs() >= 95 && x.abs() <= 195).map(|(i, _)| i).collect();
    let inv_cc = 1.0 / (comp_core_idx.len().max(1) as f64);
    let inv_cf = 1.0 / (comp_flank_idx.len().max(1) as f64);

    let mut by_c: Vec<Vec<(i64, i8, i32)>> = vec![Vec::new(); corpus.chroms.len()];
    for (ci, p, s, g) in thinned {
        by_c[ci].push((p, s, g));
    }

    let mut all_events: Vec<ExtractedEvent147> = Vec::new();
    for (ci, evs) in by_c.into_iter().enumerate() {
        if evs.is_empty() {
            continue;
        }
        let seq_b = &corpus.seqb_by_c[ci];
        let pos_vec: Vec<i64> = evs.iter().map(|&(p, _, _)| p).collect();
        let match_seed = seed ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03));
        let mt = corpus.kmer_idx_by_c[ci].sample_k_twins_mh(&pos_vec, k_twins, d_min, d_max, match_seed);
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

        let local_res: Vec<ExtractedEvent147> = (0..mt.kept_pos.len())
            .into_par_iter()
            .map(|ei| {
                let ix = mt.kept_indices[ei];
                let (p_orig, s_ev, grp) = evs[ix];
                let ev_w = mt.ev_weight_sum[ei];
                let (z_ev, q_ev, x_ev, gc_ev) = extract_rot147_and_comp(
                    seq_b, mt.kept_pos[ei], s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2,
                    inv_l2, &w12_lr, &w12_li, &comp_core_idx, &comp_flank_idx, inv_cc, inv_cf,
                );
                let mut tw_z = Complex64::new(0.0, 0.0);
                let mut tw_q = 0.0_f64;
                let mut tw_x = [0.0_f64; 7];
                let mut tw_gc = 0.0_f64;
                let mut tw_xtx = [[0.0_f64; 7]; 7];
                let mut tw_xty = [0.0_f64; 7];
                for (&tw, &w_ij) in mt.flat_twins[tw_starts[ei]..tw_ends[ei]]
                    .iter()
                    .zip(&mt.flat_weights[tw_starts[ei]..tw_ends[ei]])
                {
                    let (zt, qt, xt, gct) = extract_rot147_and_comp(
                        seq_b, tw, s_ev, keep_147, &pr0, &pi0, &pr1, &pi1, &pr2, &pi2,
                        inv_l2, &w12_lr, &w12_li, &comp_core_idx, &comp_flank_idx, inv_cc, inv_cf,
                    );
                    tw_z += zt * w_ij;
                    tw_q += qt * w_ij;
                    tw_gc += gct * w_ij;
                    for r in 0..7 {
                        tw_x[r] += xt[r] * w_ij;
                        tw_xty[r] += w_ij * xt[r] * qt;
                        for c in 0..7 {
                            tw_xtx[r][c] += w_ij * xt[r] * xt[c];
                        }
                    }
                }
                let mut dx = [0.0_f64; 7];
                for r in 0..7 {
                    dx[r] = ev_w * x_ev[r] - tw_x[r];
                }
                ExtractedEvent147 {
                    ci,
                    p_orig,
                    grp,
                    ev_w,
                    d_rot: z_ev * ev_w - tw_z,
                    q_rot: q_ev * ev_w - tw_q,
                    dx,
                    d_gc: gc_ev * ev_w - tw_gc,
                    tw_xtx,
                    tw_xty,
                }
            })
            .collect();
        all_events.extend(local_res);
    }
    (n_in, n_thinned, all_events)
}

/// Empirical-Bayes shrunk d x d sub-block sampling covariance estimator (prior nu0 = 20).
fn summarize_unit_block_moments_cov(
    block_sums: &[(f64, f64, Vec<f64>)], // (w_b, w2_b, [s_0..s_{d-1}])
    sigma0: &[f64],
    d: usize,
) -> (Vec<f64>, Vec<f64>) {
    let m_blk = block_sums.len();
    let w_tot: f64 = block_sums.iter().map(|x| x.0).sum::<f64>().max(1e-12);
    let w2_tot: f64 = block_sums.iter().map(|x| x.1).sum::<f64>().max(1e-12);
    let mut mu = vec![0.0_f64; d];
    for (_wb, _w2b, sb) in block_sums {
        for j in 0..d {
            mu[j] += sb[j];
        }
    }
    for j in 0..d {
        mu[j] /= w_tot;
    }

    let inv_w_sq = 1.0 / (w_tot * w_tot);
    let s0_scale = w2_tot * inv_w_sq;
    let d2 = d * d;
    let mut s0_i = vec![0.0_f64; d2];
    for idx in 0..d2 {
        s0_i[idx] = sigma0[idx] * s0_scale;
    }

    let mut cov = if m_blk >= 2 {
        let nu_i = (m_blk - 1) as f64;
        let bessel = (m_blk as f64) / nu_i;
        let mut s_blk = vec![0.0_f64; d2];
        for (wb, _w2b, sb) in block_sums {
            for r in 0..d {
                let rr = sb[r] - wb * mu[r];
                for c in 0..d {
                    s_blk[r * d + c] += rr * (sb[c] - wb * mu[c]);
                }
            }
        }
        for v in s_blk.iter_mut() {
            *v *= bessel * inv_w_sq;
        }
        let nu0 = 20.0_f64;
        let mut out = vec![0.0_f64; d2];
        for idx in 0..d2 {
            out[idx] = (nu0 * s0_i[idx] + nu_i * s_blk[idx]) / (nu0 + nu_i);
        }
        out
    } else {
        s0_i
    };

    for j in 0..d {
        cov[j * d + j] = cov[j * d + j].max(1e-12);
    }
    clamp_sym_psd(&mut cov, d);
    for j in 0..d {
        cov[j * d + j] = cov[j * d + j].max(1e-12);
    }
    (mu, cov)
}

/// Level 1 Unsupervised Clustering: cluster individual donors with length-balanced alternating chrom halves.
#[allow(clippy::too_many_arguments)]
pub fn run_cluster_donors_core(
    corpus: &TranslationalCorpus,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
    groups_by_c: &BTreeMap<String, Vec<i32>>,
    mask_radius: i32,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    min_events_per_half: usize,
    cfg: &HeteroscedasticGmmConfig,
) -> ClusteringResult {
    let fnames = vec![
        "rot_re".to_string(),
        "rot_im".to_string(),
        "q_incoh_adj".to_string(),
        "gc_cmf".to_string(),
    ];
    let d = 4usize;
    let (n_in, n_thinned, events) = extract_matched_147_events(
        corpus, events_by_c, strands_by_c, Some(groups_by_c),
        mask_radius, thin_bp, max_events, k_twins, d_min, d_max, cfg.seed,
    );
    let n_ev = events.len();
    if n_ev < 100 {
        return fit_heteroscedastic_gmm_split_halves(
            "donors", &fnames, &[], &[], &[], None, n_in, n_thinned, n_ev, 0, cfg,
        );
    }

    // 7-feature twin OLS beta_q
    let mut xtx = [[0.0_f64; 7]; 7];
    let mut xty = [0.0_f64; 7];
    for e in &events {
        for r in 0..7 {
            xty[r] += e.tw_xty[r];
            for c in 0..7 {
                xtx[r][c] += e.tw_xtx[r][c];
            }
        }
    }
    let (beta_q, _) = solve_7x7_ols_and_inv(&xtx, &xty);
    let q_adj: Vec<f64> = events
        .iter()
        .map(|e| {
            let mut bdx = 0.0_f64;
            for r in 0..7 {
                bdx += beta_q[r] * e.dx[r];
            }
            e.q_rot - bdx
        })
        .collect();

    // Global per-unit-weight d x d event covariance Sigma_0
    let n_tot: f64 = events.iter().map(|e| e.ev_w).sum::<f64>().max(1.0);
    let w2_glob: f64 = events.iter().map(|e| e.ev_w * e.ev_w).sum::<f64>().max(1.0);
    let g_mu = [
        events.iter().map(|e| e.d_rot.re).sum::<f64>() / n_tot,
        events.iter().map(|e| e.d_rot.im).sum::<f64>() / n_tot,
        q_adj.iter().sum::<f64>() / n_tot,
        events.iter().map(|e| e.d_gc).sum::<f64>() / n_tot,
    ];
    let mut sigma0 = vec![0.0_f64; d * d];
    for (i, e) in events.iter().enumerate() {
        let vals = [e.d_rot.re, e.d_rot.im, q_adj[i], e.d_gc];
        for r in 0..d {
            let rr = vals[r] - e.ev_w * g_mu[r];
            for c in 0..d {
                sigma0[r * d + c] += rr * (vals[c] - e.ev_w * g_mu[c]);
            }
        }
    }
    for v in sigma0.iter_mut() {
        *v /= w2_glob;
    }
    for j in 0..d {
        sigma0[j * d + j] = sigma0[j * d + j].max(1e-12);
    }
    clamp_sym_psd(&mut sigma0, d);

    // Alternating length-balanced chromosome halves across active chromosomes
    let mut active_c: Vec<usize> = events.iter().map(|e| e.ci).collect();
    active_c.sort_unstable();
    active_c.dedup();
    active_c.sort_by(|&a, &b| corpus.seqb_by_c[b].len().cmp(&corpus.seqb_by_c[a].len()));
    let mut half_of_c = vec![0usize; corpus.chroms.len()];
    for (rank, &ci) in active_c.iter().enumerate() {
        half_of_c[ci] = rank & 1;
    }

    // Aggregate per (donor, half, 10kb_block) storing (w_b, w2_b, [s_0..s_3])
    struct DonorData {
        n_half: [usize; 2],
        blocks: [BTreeMap<i64, (f64, f64, [f64; 4])>; 2],
    }
    let mut by_donor: BTreeMap<i32, DonorData> = BTreeMap::new();
    for (i, e) in events.iter().enumerate() {
        if e.grp < 0 {
            continue;
        }
        let h = half_of_c[e.ci];
        let blk_k = (e.ci as i64) * 1_000_000 + (e.p_orig / 10_000);
        let ent = by_donor.entry(e.grp).or_insert_with(|| DonorData {
            n_half: [0, 0],
            blocks: [BTreeMap::new(), BTreeMap::new()],
        });
        ent.n_half[h] += 1;
        let b_ent = ent.blocks[h].entry(blk_k).or_insert((0.0, 0.0, [0.0; 4]));
        b_ent.0 += e.ev_w;
        b_ent.1 += e.ev_w * e.ev_w;
        b_ent.2[0] += e.d_rot.re;
        b_ent.2[1] += e.d_rot.im;
        b_ent.2[2] += q_adj[i];
        b_ent.2[3] += e.d_gc;
    }

    let n_units_raw = by_donor.len();
    let min_ev = min_events_per_half.max(5);
    let mut unit_ids = Vec::new();
    let (mut y_full, mut c_full) = (Vec::new(), Vec::new());
    let (mut ya, mut ca, mut yb, mut cb) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    for (gid, dd) in by_donor {
        if dd.n_half[0] < min_ev || dd.n_half[1] < min_ev || dd.blocks[0].len() < 3 || dd.blocks[1].len() < 3 {
            continue;
        }
        let to_vec = |map: &BTreeMap<i64, (f64, f64, [f64; 4])>| -> Vec<(f64, f64, Vec<f64>)> {
            map.values().map(|&(w, w2, arr)| (w, w2, arr.to_vec())).collect()
        };
        let ba = to_vec(&dd.blocks[0]);
        let bb = to_vec(&dd.blocks[1]);
        let mut bf = Vec::with_capacity(ba.len() + bb.len());
        bf.extend(ba.iter().cloned());
        bf.extend(bb.iter().cloned());

        let (mf, cf) = summarize_unit_block_moments_cov(&bf, &sigma0, d);
        let (ma, c_a) = summarize_unit_block_moments_cov(&ba, &sigma0, d);
        let (mb, c_b) = summarize_unit_block_moments_cov(&bb, &sigma0, d);

        unit_ids.push(format!("donor_{gid}"));
        y_full.push(mf);
        c_full.push(cf);
        ya.push(ma);
        ca.push(c_a);
        yb.push(mb);
        cb.push(c_b);
    }

    fit_heteroscedastic_gmm_split_halves(
        "donors",
        &fnames,
        &unit_ids,
        &y_full,
        &c_full,
        Some((&ya, &ca, &yb, &cb)),
        n_in,
        n_thinned,
        n_ev,
        n_units_raw,
        cfg,
    )
}

fn residualize_gc_quadratic(y: &mut [Vec<f64>], cov: &[Vec<f64>], gc: &[f64]) {
    let m = y.len();
    if m < 12 {
        return;
    }
    let d = y[0].len();
    for j in 0..d {
        let mut xtx = [[0.0_f64; 3]; 3];
        let mut xty = [0.0_f64; 3];
        for i in 0..m {
            let w = 1.0 / cov[i][j * d + j].max(1e-12);
            let g = gc[i];
            let xs = [1.0, g, g * g];
            for r in 0..3 {
                xty[r] += w * xs[r] * y[i][j];
                for c in 0..3 {
                    xtx[r][c] += w * xs[r] * xs[c];
                }
            }
        }
        let mut a = [[0.0_f64; 4]; 3];
        for r in 0..3 {
            for c in 0..3 {
                a[r][c] = xtx[r][c] + if r == c { 1e-8 } else { 0.0 };
            }
            a[r][3] = xty[r];
        }
        let mut pivot_ok = true;
        for col in 0..3 {
            let mut piv = col;
            for r in (col + 1)..3 {
                if a[r][col].abs() > a[piv][col].abs() {
                    piv = r;
                }
            }
            a.swap(col, piv);
            let div = a[col][col];
            if div.abs() < 1e-18 {
                pivot_ok = false;
                break;
            }
            for c in col..4 {
                a[col][c] /= div;
            }
            for r in 0..3 {
                if r != col {
                    let fac = a[r][col];
                    for c in col..4 {
                        a[r][c] -= fac * a[col][c];
                    }
                }
            }
        }
        if !pivot_ok {
            continue;
        }
        let (b0, b1, b2) = (a[0][3], a[1][3], a[2][3]);
        for i in 0..m {
            let g = gc[i];
            y[i][j] -= b0 + b1 * g + b2 * g * g;
        }
    }
}

/// Level 2 Unsupervised Clustering: configurable-bp (default 500-kb) genomic domains
/// with 5 even vs 5 odd sub-blocks & GC-quadratic residualization.
#[allow(clippy::too_many_arguments)]
pub fn run_cluster_domains_core(
    corpus: &TranslationalCorpus,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    strands_by_c: Option<&BTreeMap<String, Vec<i8>>>,
    mask_radius: i32,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    domain_bp: i64,
    min_events_per_half: usize,
    cfg: &HeteroscedasticGmmConfig,
) -> ClusteringResult {
    let fnames = vec![
        "rot_re_gc_res".to_string(),
        "rot_im_gc_res".to_string(),
        "q_incoh_adj_gc_res".to_string(),
    ];
    let d = 3usize;
    let dom_bp = domain_bp.max(20_000);
    let sub_bp = (dom_bp / 10).max(1_000);

    let (n_in, n_thinned, events) = extract_matched_147_events(
        corpus, events_by_c, strands_by_c, None,
        mask_radius, thin_bp, max_events, k_twins, d_min, d_max, cfg.seed,
    );
    let n_ev = events.len();
    if n_ev < 200 {
        return fit_heteroscedastic_gmm_split_halves(
            "domains", &fnames, &[], &[], &[], None, n_in, n_thinned, n_ev, 0, cfg,
        );
    }

    let mut xtx = [[0.0_f64; 7]; 7];
    let mut xty = [0.0_f64; 7];
    for e in &events {
        for r in 0..7 {
            xty[r] += e.tw_xty[r];
            for c in 0..7 {
                xtx[r][c] += e.tw_xtx[r][c];
            }
        }
    }
    let (beta_q, _) = solve_7x7_ols_and_inv(&xtx, &xty);
    let q_adj: Vec<f64> = events
        .iter()
        .map(|e| {
            let mut bdx = 0.0_f64;
            for r in 0..7 {
                bdx += beta_q[r] * e.dx[r];
            }
            e.q_rot - bdx
        })
        .collect();

    let n_tot: f64 = events.iter().map(|e| e.ev_w).sum::<f64>().max(1.0);
    let w2_glob: f64 = events.iter().map(|e| e.ev_w * e.ev_w).sum::<f64>().max(1.0);
    let g_mu = [
        events.iter().map(|e| e.d_rot.re).sum::<f64>() / n_tot,
        events.iter().map(|e| e.d_rot.im).sum::<f64>() / n_tot,
        q_adj.iter().sum::<f64>() / n_tot,
    ];
    let mut sigma0 = vec![0.0_f64; d * d];
    for (i, e) in events.iter().enumerate() {
        let vals = [e.d_rot.re, e.d_rot.im, q_adj[i]];
        for r in 0..d {
            let rr = vals[r] - e.ev_w * g_mu[r];
            for c in 0..d {
                sigma0[r * d + c] += rr * (vals[c] - e.ev_w * g_mu[c]);
            }
        }
    }
    for v in sigma0.iter_mut() {
        *v /= w2_glob;
    }
    for j in 0..d {
        sigma0[j * d + j] = sigma0[j * d + j].max(1e-12);
    }
    clamp_sym_psd(&mut sigma0, d);

    struct DomainData {
        n_half: [usize; 2],
        sub_blocks: [HashMap<i64, (f64, f64, [f64; 3])>; 2],
    }
    let mut by_dom: BTreeMap<(usize, i64), DomainData> = BTreeMap::new();
    for (i, e) in events.iter().enumerate() {
        let dom_start = (e.p_orig / dom_bp) * dom_bp;
        let sb_idx = e.p_orig / sub_bp;
        let h = (sb_idx & 1) as usize;
        let ent = by_dom.entry((e.ci, dom_start)).or_insert_with(|| DomainData {
            n_half: [0, 0],
            sub_blocks: [HashMap::new(), HashMap::new()],
        });
        ent.n_half[h] += 1;
        let b_ent = ent.sub_blocks[h].entry(sb_idx).or_insert((0.0, 0.0, [0.0; 3]));
        b_ent.0 += e.ev_w;
        b_ent.1 += e.ev_w * e.ev_w;
        b_ent.2[0] += e.d_rot.re;
        b_ent.2[1] += e.d_rot.im;
        b_ent.2[2] += q_adj[i];
    }

    let n_units_raw = by_dom.len();
    let min_ev = min_events_per_half.max(3);
    let mut unit_ids = Vec::new();
    let mut gc_dom = Vec::new();
    let (mut y_full, mut c_full) = (Vec::new(), Vec::new());
    let (mut ya, mut ca, mut yb, mut cb) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    for ((ci, dom_start), dd) in by_dom {
        if dd.n_half[0] < min_ev || dd.n_half[1] < min_ev || dd.sub_blocks[0].len() < 2 || dd.sub_blocks[1].len() < 2 {
            continue;
        }
        let seq_b = &corpus.seqb_by_c[ci];
        let s_lo = (dom_start as usize).min(seq_b.len());
        let s_hi = ((dom_start + dom_bp) as usize).min(seq_b.len());
        let (mut gc_c, mut acgt_c) = (0usize, 0usize);
        for &b in &seq_b[s_lo..s_hi] {
            if b < 4 {
                acgt_c += 1;
                if b == 1 || b == 2 {
                    gc_c += 1;
                }
            }
        }
        let g_val = if acgt_c > 0 { (gc_c as f64) / (acgt_c as f64) } else { 0.41 };

        let to_vec = |map: &HashMap<i64, (f64, f64, [f64; 3])>| -> Vec<(f64, f64, Vec<f64>)> {
            map.values().map(|&(w, w2, arr)| (w, w2, arr.to_vec())).collect()
        };
        let ba = to_vec(&dd.sub_blocks[0]);
        let bb = to_vec(&dd.sub_blocks[1]);
        let mut bf = Vec::with_capacity(ba.len() + bb.len());
        bf.extend(ba.iter().cloned());
        bf.extend(bb.iter().cloned());

        let (mf, cf) = summarize_unit_block_moments_cov(&bf, &sigma0, d);
        let (ma, c_a) = summarize_unit_block_moments_cov(&ba, &sigma0, d);
        let (mb, c_b) = summarize_unit_block_moments_cov(&bb, &sigma0, d);

        unit_ids.push(format!("{}:{dom_start}", corpus.chroms[ci]));
        gc_dom.push(g_val);
        y_full.push(mf);
        c_full.push(cf);
        ya.push(ma);
        ca.push(c_a);
        yb.push(mb);
        cb.push(c_b);
    }

    residualize_gc_quadratic(&mut y_full, &c_full, &gc_dom);
    residualize_gc_quadratic(&mut ya, &ca, &gc_dom);
    residualize_gc_quadratic(&mut yb, &cb, &gc_dom);

    let min_dom = (2 * cfg.k_max.max(2) + 3).max(30);
    if y_full.len() < min_dom {
        return fit_heteroscedastic_gmm_split_halves(
            "domains", &fnames, &unit_ids, &[], &[], None, n_in, n_thinned, n_ev, n_units_raw, cfg,
        );
    }

    fit_heteroscedastic_gmm_split_halves(
        "domains",
        &fnames,
        &unit_ids,
        &y_full,
        &c_full,
        Some((&ya, &ca, &yb, &cb)),
        n_in,
        n_thinned,
        n_ev,
        n_units_raw,
        cfg,
    )
}
