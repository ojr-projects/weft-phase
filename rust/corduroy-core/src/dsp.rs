use num_complex::Complex64;
use rayon::prelude::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Taper {
    Dpss,
    Boxcar,
}

#[derive(Debug, Clone)]
pub struct MaskedGlsMatrix {
    pub l_steps: usize,
    pub n_freqs: usize,
    /// Full dense matrix of shape (l_steps, n_freqs), row-major.
    pub full: Vec<Complex64>,
    /// Unmasked step indices (0..l_steps) where |t| > mask_radius.
    pub keep_idx: Vec<usize>,
    /// Compact real coefficients of shape (keep_idx.len(), n_freqs).
    pub p_re: Vec<f64>,
    /// Compact imag coefficients of shape (keep_idx.len(), n_freqs).
    pub p_im: Vec<f64>,
}

#[inline]
pub fn wrap_deg(deg: f64) -> f64 {
    ((deg + 180.0).rem_euclid(360.0)) - 180.0
}

#[inline]
pub fn phase_sign(deg: f64) -> &'static str {
    if wrap_deg(deg).abs() < 90.0 {
        "OUT"
    } else {
        "IN"
    }
}

pub fn narrowband_metrics(s_on: &[f64], s_sb: &[f64]) -> (f64, f64) {
    let max_on = s_on.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let max_sb = s_sb.iter().copied().map(f64::abs).fold(0.0_f64, f64::max);
    let r_nb = if max_sb > 0.0 && max_on > 0.0 {
        max_on / max_sb
    } else {
        0.0
    };
    let d_nb = max_on - max_sb;
    (r_nb, d_nb)
}

fn percentile_linear(sorted: &[f64], q: f64) -> f64 {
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

pub fn circular_phase_ci_deg(center_deg: f64, boot_degs: &[f64]) -> ([f64; 2], f64, f64) {
    if boot_degs.is_empty() || !boot_degs.iter().all(|v| v.is_finite()) {
        return ([-180.0, 180.0], 180.0, 360.0);
    }
    let mut deltas: Vec<f64> = boot_degs
        .iter()
        .map(|&a| ((a - center_deg + 180.0).rem_euclid(360.0)) - 180.0)
        .collect();
    let mean = deltas.iter().sum::<f64>() / (deltas.len() as f64);
    let se = if deltas.len() > 1 {
        let var = deltas
            .iter()
            .map(|&d| (d - mean) * (d - mean))
            .sum::<f64>()
            / ((deltas.len() - 1) as f64);
        var.sqrt()
    } else {
        0.0
    };
    deltas.sort_by(|a, b| a.total_cmp(b));
    let lo_d = percentile_linear(&deltas, 2.5);
    let hi_d = percentile_linear(&deltas, 97.5);
    let width = hi_d - lo_d;
    (
        [
            (wrap_deg(center_deg + lo_d) * 100.0).round() / 100.0,
            (wrap_deg(center_deg + hi_d) * 100.0).round() / 100.0,
        ],
        (se * 100.0).round() / 100.0,
        (width * 100.0).round() / 100.0,
    )
}

/// Exact DPSS-0 (Slepian) taper via symmetric tridiagonal Sturm bisection + inverse iteration.
pub fn dpss0(len: usize, nw: f64) -> Vec<f64> {
    assert!(len >= 2, "dpss0 requires len >= 2");
    let w = nw / (len as f64);
    let cos_w = (2.0 * std::f64::consts::PI * w).cos();
    let mid = 0.5 * ((len - 1) as f64);
    let mut d = Vec::with_capacity(len);
    for k in 0..len {
        let dk = mid - (k as f64);
        d.push(dk * dk * cos_w);
    }
    let mut e = Vec::with_capacity(len - 1);
    for k in 0..(len - 1) {
        e.push(0.5 * ((k + 1) as f64) * ((len - 1 - k) as f64));
    }

    // Diagonal max <= lambda_max <= Gershgorin max
    let mut lo = d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut hi = f64::NEG_INFINITY;
    for k in 0..len {
        let rad = (if k > 0 { e[k - 1].abs() } else { 0.0 })
            + (if k + 1 < len { e[k].abs() } else { 0.0 });
        hi = hi.max(d[k] + rad);
    }
    hi += 1e-9;

    // Bisect for largest eigenvalue: count negative Sturm ratios (< x)
    for _ in 0..90 {
        let mid_x = 0.5 * (lo + hi);
        let mut count_lt = 0usize;
        let mut s = d[0] - mid_x;
        if s < 0.0 {
            count_lt += 1;
        }
        for k in 1..len {
            let ek_sq = e[k - 1] * e[k - 1];
            let denom = if s.abs() < 1e-300 {
                if s.is_sign_negative() { -1e-300 } else { 1e-300 }
            } else {
                s
            };
            s = (d[k] - mid_x) - ek_sq / denom;
            if s < 0.0 {
                count_lt += 1;
            }
        }
        if count_lt < len {
            lo = mid_x;
        } else {
            hi = mid_x;
        }
    }
    let lambda_max = 0.5 * (lo + hi);

    // Shifted inverse iteration via Thomas tridiagonal solve with slight offset
    let shift = lambda_max + 1e-11 * lambda_max.abs().max(1.0);
    let mut a_diag: Vec<f64> = d.iter().map(|&dk| dk - shift).collect();
    // Forward elimination factors of shifted tridiagonal system
    let mut cp = vec![0.0_f64; len - 1];
    let mut inv_piv = vec![0.0_f64; len];
    let piv0 = if a_diag[0].abs() < 1e-300 { -1e-300 } else { a_diag[0] };
    inv_piv[0] = 1.0 / piv0;
    for k in 0..(len - 1) {
        cp[k] = e[k] * inv_piv[k];
        a_diag[k + 1] -= e[k] * cp[k];
        let pk = if a_diag[k + 1].abs() < 1e-300 { -1e-300 } else { a_diag[k + 1] };
        inv_piv[k + 1] = 1.0 / pk;
    }

    let mut v = vec![1.0 / (len as f64).sqrt(); len];
    let mut w_tmp = vec![0.0_f64; len];
    for _ in 0..6 {
        // Forward substitution
        w_tmp[0] = v[0] * inv_piv[0];
        for k in 1..len {
            w_tmp[k] = (v[k] - e[k - 1] * w_tmp[k - 1]) * inv_piv[k];
        }
        // Back substitution
        v[len - 1] = w_tmp[len - 1];
        for k in (0..(len - 1)).rev() {
            v[k] = w_tmp[k] - cp[k] * v[k + 1];
        }
        let norm = v.iter().map(|&x| x * x).sum::<f64>().sqrt();
        for x in &mut v {
            *x /= norm;
        }
    }
    if v.iter().sum::<f64>() < 0.0 {
        for x in &mut v {
            *x = -*x;
        }
    }
    v
}

pub fn build_masked_gls_matrix(
    t_coords: &[f64],
    freqs: &[f64],
    mask_radius: f64,
    taper: Taper,
    nw: f64,
) -> MaskedGlsMatrix {
    let l = t_coords.len();
    let keep_idx: Vec<usize> = (0..l).filter(|&i| t_coords[i].abs() > mask_radius).collect();
    let m = keep_idx.len();
    assert!(m >= 16, "mask_radius={mask_radius} leaves too few points ({m})");

    let w_full = match taper {
        Taper::Dpss => dpss0(l, nw),
        Taper::Boxcar => vec![1.0; l],
    };
    let w_m: Vec<f64> = keep_idx.iter().map(|&i| w_full[i]).collect();
    assert!(w_m.iter().all(|&x| x > 0.0), "Non-positive taper weights");
    let w_sum: f64 = w_m.iter().sum();
    let sqw: Vec<f64> = w_m.iter().map(|&w| (w / w_sum).sqrt()).collect();

    let t_max = t_coords
        .iter()
        .map(|&t| t.abs())
        .fold(1.0_f64, f64::max);
    let t_m: Vec<f64> = keep_idx.iter().map(|&i| t_coords[i]).collect();

    // Weighted [1, u, u^2] columns -> orthonormal Q (3 vectors of length m) via modified Gram-Schmidt
    let mut q_cols = [vec![0.0_f64; m], vec![0.0_f64; m], vec![0.0_f64; m]];
    for i in 0..m {
        let u = t_m[i] / t_max;
        let s = sqw[i];
        q_cols[0][i] = s;
        q_cols[1][i] = u * s;
        q_cols[2][i] = u * u * s;
    }
    for c in 0..3 {
        for prev in 0..c {
            let dot: f64 = (0..m).map(|i| q_cols[prev][i] * q_cols[c][i]).sum();
            for i in 0..m {
                q_cols[c][i] -= dot * q_cols[prev][i];
            }
        }
        let norm = q_cols[c].iter().map(|&x| x * x).sum::<f64>().sqrt();
        for i in 0..m {
            q_cols[c][i] /= norm;
        }
    }

    let nf = freqs.len();
    let mut full = vec![Complex64::new(0.0, 0.0); l * nf];
    let mut p_re = vec![0.0_f64; m * nf];
    let mut p_im = vec![0.0_f64; m * nf];

    let mut ctw0 = vec![0.0_f64; m];
    let mut ctw1 = vec![0.0_f64; m];
    for (fi, &f) in freqs.iter().enumerate() {
        let two_pi_f = 2.0 * std::f64::consts::PI * f;
        for i in 0..m {
            let arg = two_pi_f * t_m[i];
            ctw0[i] = arg.cos() * sqw[i];
            ctw1[i] = arg.sin() * sqw[i];
        }
        for col in &q_cols {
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
        let det = g00 * g11 - g01 * g01;
        let inv00 = g11 / det;
        let inv01 = -g01 / det;
        let inv11 = g00 / det;

        for i in 0..m {
            let m0 = (inv00 * ctw0[i] + inv01 * ctw1[i]) * sqw[i];
            let m1 = (inv01 * ctw0[i] + inv11 * ctw1[i]) * sqw[i];
            p_re[i * nf + fi] = m0;
            p_im[i * nf + fi] = -m1;
            full[keep_idx[i] * nf + fi] = Complex64::new(m0, -m1);
        }
    }

    MaskedGlsMatrix {
        l_steps: l,
        n_freqs: nf,
        full,
        keep_idx,
        p_re,
        p_im,
    }
}

/// Project pre-encoded windows `enc_u8` (n_rows, win_len) across channels `w_conj_list`.
pub fn proj_gls_batch_windows(
    enc_u8: &[u8],
    n_rows: usize,
    win_len: usize,
    p_mat: &MaskedGlsMatrix,
    w_conj_list: &[[Complex64; 16]],
) -> Vec<Vec<Complex64>> {
    let nf = p_mat.n_freqs;
    if n_rows == 0 || nf == 0 || w_conj_list.is_empty() {
        return vec![Vec::new(); w_conj_list.len()];
    }
    assert_eq!(enc_u8.len(), n_rows * win_len);
    assert_eq!(win_len - 1, p_mat.l_steps);

    let luts: Vec<([f64; 17], [f64; 17])> = w_conj_list
        .iter()
        .map(|wc| {
            let mut lr = [0.0_f64; 17];
            let mut li = [0.0_f64; 17];
            for d in 0..16 {
                lr[d] = wc[d].re;
                li[d] = wc[d].im;
            }
            (lr, li)
        })
        .collect();

    let n_ch = w_conj_list.len();
    let mut outputs = vec![vec![Complex64::new(0.0, 0.0); n_rows * nf]; n_ch];

    for (ch, (lr, li)) in luts.iter().enumerate() {
        let out_ch = &mut outputs[ch];
        let process_row = |(ri, out_row): (usize, &mut [Complex64])| {
            let row = &enc_u8[ri * win_len..(ri + 1) * win_len];
            let mut acc_re = vec![0.0_f64; nf];
            let mut acc_im = vec![0.0_f64; nf];
            for (ki, &step) in p_mat.keep_idx.iter().enumerate() {
                let b0 = row[step];
                let b1 = row[step + 1];
                if b0 < 4 && b1 < 4 {
                    let d = (b0 as usize) * 4 + (b1 as usize);
                    let wr = lr[d];
                    let wi = li[d];
                    let pr = &p_mat.p_re[ki * nf..(ki + 1) * nf];
                    let pi = &p_mat.p_im[ki * nf..(ki + 1) * nf];
                    for f in 0..nf {
                        acc_re[f] += wr * pr[f] - wi * pi[f];
                        acc_im[f] += wr * pi[f] + wi * pr[f];
                    }
                }
            }
            for f in 0..nf {
                out_row[f] = Complex64::new(acc_re[f], acc_im[f]);
            }
        };

        if n_rows >= 64 {
            out_ch.par_chunks_mut(nf).enumerate().for_each(process_row);
        } else {
            out_ch.chunks_mut(nf).enumerate().for_each(process_row);
        }
    }

    outputs
}

/// Project genome coordinates directly without materializing dense window arrays.
pub fn proj_gls_batch_flat(
    seq_b: &[u8],
    positions: &[i64],
    win_start_offset: i64,
    p_mat: &MaskedGlsMatrix,
    w_conj_list: &[[Complex64; 16]],
) -> Vec<Vec<Complex64>> {
    let nf = p_mat.n_freqs;
    let n_rows = positions.len();
    let n_ch = w_conj_list.len();
    if n_rows == 0 || nf == 0 || n_ch == 0 {
        return vec![Vec::new(); n_ch];
    }

    let luts: Vec<([f64; 17], [f64; 17])> = w_conj_list
        .iter()
        .map(|wc| {
            let mut lr = [0.0_f64; 17];
            let mut li = [0.0_f64; 17];
            for d in 0..16 {
                lr[d] = wc[d].re;
                li[d] = wc[d].im;
            }
            (lr, li)
        })
        .collect();

    let mut outputs = vec![vec![Complex64::new(0.0, 0.0); n_rows * nf]; n_ch];

    // Process row-by-row over keep_idx sharing seq_b lookup across all channels simultaneously
    let chunk_size = 256usize;
    let n_chunks = n_rows.div_ceil(chunk_size);
    let mut chunk_results: Vec<(usize, Vec<Vec<Complex64>>)> = (0..n_chunks)
        .into_par_iter()
        .map(|ci| {
            let st = ci * chunk_size;
            let en = (st + chunk_size).min(n_rows);
            let m_rows = en - st;
            let mut loc = vec![vec![Complex64::new(0.0, 0.0); m_rows * nf]; n_ch];
            for (ri, &pos) in positions[st..en].iter().enumerate() {
                let base_idx = pos + win_start_offset;
                for (ki, &step) in p_mat.keep_idx.iter().enumerate() {
                    let g = (base_idx + (step as i64)) as usize;
                    let b0 = seq_b[g];
                    let b1 = seq_b[g + 1];
                    if b0 < 4 && b1 < 4 {
                        let d = (b0 as usize) * 4 + (b1 as usize);
                        let pr = &p_mat.p_re[ki * nf..(ki + 1) * nf];
                        let pi = &p_mat.p_im[ki * nf..(ki + 1) * nf];
                        for ch in 0..n_ch {
                            let wr = luts[ch].0[d];
                            let wi = luts[ch].1[d];
                            let row_out = &mut loc[ch][ri * nf..(ri + 1) * nf];
                            for f in 0..nf {
                                row_out[f].re += wr * pr[f] - wi * pi[f];
                                row_out[f].im += wr * pi[f] + wi * pr[f];
                            }
                        }
                    }
                }
            }
            (st, loc)
        })
        .collect();

    for (st, loc) in chunk_results.drain(..) {
        let m_rows = loc[0].len() / nf;
        for ch in 0..n_ch {
            outputs[ch][st * nf..(st + m_rows) * nf].copy_from_slice(&loc[ch]);
        }
    }
    outputs
}
