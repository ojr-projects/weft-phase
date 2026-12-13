use std::collections::BTreeMap;

use num_complex::Complex64;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::Serialize;

use crate::constants::{all_freqs, f0_idx, N_ON};
use crate::dsp::{
    circular_phase_ci_deg, narrowband_metrics, phase_sign, proj_gls_batch_flat, wrap_deg,
    MaskedGlsMatrix,
};

#[derive(Debug, Clone)]
pub struct ClusterSums {
    pub ids: Vec<i64>,
    pub n_events: Vec<f64>,
    pub z_ww: Vec<Vec<Complex64>>,
    pub z_r12: Vec<Vec<Complex64>>,
}

#[derive(Debug, Clone)]
pub struct SingleChannelClusters {
    pub ids: Vec<i64>,
    pub n_events: Vec<f64>,
    pub z: Vec<Vec<Complex64>>,
}

#[derive(Debug, Clone, Serialize)]
pub struct A1ChannelStats {
    pub p_star_bp: f64,
    pub r_nb: f64,
    pub delta_nb: f64,
    pub p_fwer: f64,
    pub p_f0: f64,
    pub passes_joint_a1_gate: bool,
    pub snr_z_f0: f64,
    pub phi_pred_deg: f64,
    pub phi_ci95_deg: [f64; 2],
    pub phi_ci95_width_deg: f64,
    pub phi_se_deg: f64,
    pub sign: String,
    pub amp_norm_f0: f64,
    pub s1_spectrum: Vec<f64>,
    pub all_freqs_bp_inv: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PairedSwapStats {
    pub n_clusters: usize,
    pub amp_cell_f0: f64,
    pub amp_naked_f0: f64,
    pub amp_diff_cell_minus_naked: f64,
    pub amp_diff_boot95_ci: [f64; 2],
    pub proj_diff_along_cell_phase: f64,
    pub proj_diff_boot95_ci: [f64; 2],
    pub p_swap: f64,
    pub p_f0_swap: f64,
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

pub fn aggregate_macroblocks_from_matched<'a, I>(
    chrom_chunks: I,
    p_mat: &MaskedGlsMatrix,
    win_start_offset: i64,
    w_ww_conj: &[Complex64; 16],
    w_12_conj: &[Complex64; 16],
    use_groups: bool,
) -> (ClusterSums, SingleChannelClusters)
where
    I: IntoIterator<
        Item = (
            usize,        // chrom_idx
            &'a [u8],     // seq_b
            &'a [i64],    // kept_pos
            &'a [i64],    // flat_twins
            &'a [u32],    // lens
            Option<&'a [i32]>, // optional group ids aligned with kept_pos
        ),
    >,
{
    let nf = p_mat.n_freqs;
    let w_list = [*w_ww_conj, *w_12_conj];

    let mut mb_acc: BTreeMap<i64, (f64, Vec<Complex64>, Vec<Complex64>)> = BTreeMap::new();
    let mut gmb_acc: BTreeMap<i64, (f64, Vec<Complex64>)> = BTreeMap::new();

    for (ci, seq_b, kept_pos, flat_twins, lens, grp_opt) in chrom_chunks {
        let n_ev = kept_pos.len();
        if n_ev == 0 {
            continue;
        }
        assert_eq!(lens.len(), n_ev);
        if let Some(gs) = grp_opt {
            assert_eq!(gs.len(), n_ev);
        }

        // Build twin offsets across kept_pos
        let mut tw_starts = Vec::with_capacity(n_ev);
        let mut tw_ends = Vec::with_capacity(n_ev);
        let mut cur = 0usize;
        for &ln in lens {
            assert!(ln > 0, "each matched event must have >= 1 twin");
            tw_starts.push(cur);
            cur += ln as usize;
            tw_ends.push(cur);
        }
        assert_eq!(cur, flat_twins.len());

        let chunk_sz = 10_000usize;
        for st in (0..n_ev).step_by(chunk_sz) {
            let en = (st + chunk_sz).min(n_ev);
            let pb = &kept_pos[st..en];
            let flat_slice = &flat_twins[tw_starts[st]..tw_ends[en - 1]];

            let mut u_tw = flat_slice.to_vec();
            u_tw.sort_unstable();
            u_tw.dedup();

            let z_ev_list = proj_gls_batch_flat(seq_b, pb, win_start_offset, p_mat, &w_list);
            let z_tw_list = proj_gls_batch_flat(seq_b, &u_tw, win_start_offset, p_mat, &w_list);

            // Map each twin coordinate inside flat_slice to its index inside u_tw
            let inv_tw: Vec<usize> = flat_slice
                .par_iter()
                .map(|tw| u_tw.binary_search(tw).expect("dedup twin lookup"))
                .collect();

            let base_tw = tw_starts[st];
            for local_i in 0..(en - st) {
                let p = pb[local_i];
                let gen_mb = (ci as i64) * 1_000_000 + (p / 10_000);
                let mb_id = match (use_groups, grp_opt) {
                    (true, Some(gs)) => gs[st + local_i] as i64,
                    _ => gen_mb,
                };

                let ts = tw_starts[st + local_i] - base_tw;
                let te = tw_ends[st + local_i] - base_tw;
                let inv_len = 1.0 / ((te - ts) as f64);

                let mut res_r12_buf = [Complex64::new(0.0, 0.0); 63];
                let use_buf = nf <= 63;
                let mut res_r12_vec = if use_buf { Vec::new() } else { vec![Complex64::new(0.0, 0.0); nf] };
                {
                    let entry = mb_acc.entry(mb_id).or_insert_with(|| {
                        (
                            0.0,
                            vec![Complex64::new(0.0, 0.0); nf],
                            vec![Complex64::new(0.0, 0.0); nf],
                        )
                    });
                    entry.0 += 1.0;

                    let ev_ww = &z_ev_list[0][local_i * nf..(local_i + 1) * nf];
                    let ev_r12 = &z_ev_list[1][local_i * nf..(local_i + 1) * nf];

                    for f in 0..nf {
                        let mut sum_ww = Complex64::new(0.0, 0.0);
                        let mut sum_r12 = Complex64::new(0.0, 0.0);
                        for &ui in &inv_tw[ts..te] {
                            sum_ww += z_tw_list[0][ui * nf + f];
                            sum_r12 += z_tw_list[1][ui * nf + f];
                        }
                        entry.1[f] += ev_ww[f] - sum_ww * inv_len;
                        let res_r12 = ev_r12[f] - sum_r12 * inv_len;
                        entry.2[f] += res_r12;
                        if use_groups {
                            if use_buf {
                                res_r12_buf[f] = res_r12;
                            } else {
                                res_r12_vec[f] = res_r12;
                            }
                        }
                    }
                }
                if use_groups {
                    let ge = gmb_acc
                        .entry(gen_mb)
                        .or_insert_with(|| (0.0, vec![Complex64::new(0.0, 0.0); nf]));
                    ge.0 += 1.0;
                    let src = if use_buf { &res_r12_buf[..nf] } else { &res_r12_vec[..nf] };
                    for f in 0..nf {
                        ge.1[f] += src[f];
                    }
                }
            }
        }
    }

    let b = mb_acc.len();
    let mut ids = Vec::with_capacity(b);
    let mut n_events = Vec::with_capacity(b);
    let mut z_ww = Vec::with_capacity(b);
    let mut z_r12 = Vec::with_capacity(b);
    for (id, (n, w, r)) in mb_acc {
        ids.push(id);
        n_events.push(n);
        z_ww.push(w);
        z_r12.push(r);
    }

    let gmb = if use_groups {
        let gb = gmb_acc.len();
        let mut g_ids = Vec::with_capacity(gb);
        let mut g_n = Vec::with_capacity(gb);
        let mut g_z = Vec::with_capacity(gb);
        for (id, (n, r)) in gmb_acc {
            g_ids.push(id);
            g_n.push(n);
            g_z.push(r);
        }
        SingleChannelClusters {
            ids: g_ids,
            n_events: g_n,
            z: g_z,
        }
    } else {
        SingleChannelClusters {
            ids: ids.clone(),
            n_events: n_events.clone(),
            z: z_r12.clone(),
        }
    };

    (
        ClusterSums {
            ids,
            n_events,
            z_ww,
            z_r12,
        },
        gmb,
    )
}

pub fn summarize_channel(
    z_mb: &[Vec<Complex64>],
    mb_n: &[f64],
    n_pairs: usize,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
    explicit_signs: Option<&[f64]>, // shape n_perm * B
) -> A1ChannelStats {
    let freqs = all_freqs();
    let nf = freqs.len();
    let f0_i = f0_idx();
    let b = z_mb.len();
    assert_eq!(mb_n.len(), b, "mb_n length mismatch");
    if b == 0 || n_pairs == 0 {
        return A1ChannelStats {
            p_star_bp: 1.0 / freqs[f0_i],
            r_nb: 0.0,
            delta_nb: 0.0,
            p_fwer: 1.0,
            p_f0: 1.0,
            passes_joint_a1_gate: false,
            snr_z_f0: 0.0,
            phi_pred_deg: 0.0,
            phi_ci95_deg: [-180.0, 180.0],
            phi_ci95_width_deg: 360.0,
            phi_se_deg: 180.0,
            sign: "OUT".to_string(),
            amp_norm_f0: 0.0,
            s1_spectrum: vec![0.0; nf],
            all_freqs_bp_inv: freqs.to_vec(),
        };
    }
    if let Some(sg) = explicit_signs {
        assert_eq!(sg.len(), n_perm * b, "explicit_signs length mismatch");
    }
    let n_f = n_pairs as f64;

    let mut z_sum = vec![Complex64::new(0.0, 0.0); nf];
    for row in z_mb {
        for f in 0..nf {
            z_sum[f] += row[f];
        }
    }
    let z_bar: Vec<Complex64> = z_sum.iter().map(|&z| z / n_f).collect();
    let s1_spec: Vec<f64> = z_bar.iter().map(|z| z.norm_sqr()).collect();
    let (r_nb, d_nb) = narrowband_metrics(&s1_spec[..N_ON], &s1_spec[N_ON..]);

    let mut argmax_on = 0usize;
    let mut max_on = f64::NEG_INFINITY;
    for i in 0..N_ON {
        if s1_spec[i] > max_on {
            max_on = s1_spec[i];
            argmax_on = i;
        }
    }
    let p_star_bp = 1.0 / freqs[argmax_on];
    let obs_f0_pow = s1_spec[f0_i];
    let phi_pred_deg = wrap_deg(z_bar[f0_i].arg().to_degrees());

    let var_mb: f64 = z_mb.iter().map(|row| row[f0_i].norm_sqr()).sum::<f64>() / (n_f * n_f);
    let snr_z_f0 = z_bar[f0_i].norm() / var_mb.max(1e-18).sqrt();

    let (ge_fwer, ge_f0): (usize, usize) = (0..n_perm)
        .into_par_iter()
        .map(|pi| {
            let mut sum_f = vec![Complex64::new(0.0, 0.0); nf];
            if let Some(sg) = explicit_signs {
                let row_s = &sg[pi * b..(pi + 1) * b];
                for bi in 0..b {
                    let s = row_s[bi];
                    let row_z = &z_mb[bi];
                    for f in 0..nf {
                        sum_f[f] += row_z[f] * s;
                    }
                }
            } else {
                let mut rng = ChaCha8Rng::seed_from_u64(
                    seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                for bi in 0..b {
                    let s = if rng.gen::<bool>() { 1.0 } else { -1.0 };
                    let row_z = &z_mb[bi];
                    for f in 0..nf {
                        sum_f[f] += row_z[f] * s;
                    }
                }
            }
            let inv_n2 = 1.0 / (n_f * n_f);
            let mut max_p_on = 0.0_f64;
            for f in 0..N_ON {
                let p = sum_f[f].norm_sqr() * inv_n2;
                if p > max_p_on {
                    max_p_on = p;
                }
            }
            let p_f0_val = sum_f[f0_i].norm_sqr() * inv_n2;
            (
                usize::from(max_p_on >= max_on),
                usize::from(p_f0_val >= obs_f0_pow),
            )
        })
        .reduce(|| (0, 0), |a, c| (a.0 + c.0, a.1 + c.1));

    let p_fwer = ((1 + ge_fwer) as f64) / ((n_perm + 1) as f64);
    let p_f0 = ((1 + ge_f0) as f64) / ((n_perm + 1) as f64);

    let z0_col: Vec<Complex64> = z_mb.iter().map(|row| row[f0_i]).collect();
    let phi_boots: Vec<f64> = (0..n_boot)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed.wrapping_add(1_000_003)
                    ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
            );
            let mut zs = Complex64::new(0.0, 0.0);
            let mut ns = 0.0_f64;
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                zs += z0_col[ix];
                ns += mb_n[ix];
            }
            (zs / ns.max(1.0)).arg().to_degrees()
        })
        .collect();

    let (phi_ci95_deg, phi_se_deg, phi_ci95_width_deg) =
        circular_phase_ci_deg(phi_pred_deg, &phi_boots);
    let sign = phase_sign(phi_pred_deg).to_string();

    A1ChannelStats {
        p_star_bp,
        r_nb,
        delta_nb: d_nb,
        p_fwer,
        p_f0,
        passes_joint_a1_gate: p_fwer <= 0.05 && r_nb >= 2.0,
        snr_z_f0,
        phi_pred_deg,
        phi_ci95_deg,
        phi_ci95_width_deg,
        phi_se_deg,
        sign,
        amp_norm_f0: z_bar[f0_i].norm(),
        s1_spectrum: s1_spec,
        all_freqs_bp_inv: freqs.to_vec(),
    }
}

pub fn summarize_a1_from_clusters(
    clusters: &ClusterSums,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
    explicit_signs: Option<&[f64]>,
) -> (A1ChannelStats, A1ChannelStats) {
    let n_pairs = clusters.n_events.iter().sum::<f64>().round() as usize;
    let ww = summarize_channel(
        &clusters.z_ww,
        &clusters.n_events,
        n_pairs,
        n_perm,
        n_boot,
        seed,
        explicit_signs,
    );
    let r12 = summarize_channel(
        &clusters.z_r12,
        &clusters.n_events,
        n_pairs,
        n_perm,
        n_boot,
        seed.wrapping_add(7_919),
        explicit_signs,
    );
    (ww, r12)
}

pub fn compare_paired_a1(
    cell: &SingleChannelClusters,
    nak: &SingleChannelClusters,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
    explicit_swaps: Option<&[f64]>, // shape n_perm * B
) -> Option<PairedSwapStats> {
    let freqs = all_freqs();
    let nf = freqs.len();
    let f0_i = f0_idx();

    assert_eq!(cell.n_events.len(), cell.ids.len());
    assert_eq!(cell.z.len(), cell.ids.len());
    assert_eq!(nak.n_events.len(), nak.ids.len());
    assert_eq!(nak.z.len(), nak.ids.len());

    let mut map: BTreeMap<i64, (f64, Vec<Complex64>, f64, Vec<Complex64>)> = BTreeMap::new();
    for (i, &id) in cell.ids.iter().enumerate() {
        assert_eq!(cell.z[i].len(), nf);
        let e = map.entry(id).or_insert_with(|| {
            (
                0.0,
                vec![Complex64::new(0.0, 0.0); nf],
                0.0,
                vec![Complex64::new(0.0, 0.0); nf],
            )
        });
        e.0 = cell.n_events[i];
        e.1.copy_from_slice(&cell.z[i]);
    }
    for (i, &id) in nak.ids.iter().enumerate() {
        assert_eq!(nak.z[i].len(), nf);
        let e = map.entry(id).or_insert_with(|| {
            (
                0.0,
                vec![Complex64::new(0.0, 0.0); nf],
                0.0,
                vec![Complex64::new(0.0, 0.0); nf],
            )
        });
        e.2 = nak.n_events[i];
        e.3.copy_from_slice(&nak.z[i]);
    }

    let b = map.len();
    if b < 10 {
        return None;
    }
    if let Some(sw) = explicit_swaps {
        assert_eq!(sw.len(), n_perm * b, "explicit_swaps length mismatch");
    }

    let mut nc = Vec::with_capacity(b);
    let mut zc = Vec::with_capacity(b);
    let mut nn = Vec::with_capacity(b);
    let mut zn = Vec::with_capacity(b);
    for (_, (c_n, c_z, k_n, k_z)) in map {
        nc.push(c_n);
        zc.push(c_z);
        nn.push(k_n);
        zn.push(k_z);
    }

    let nc_tot = nc.iter().sum::<f64>().max(1.0);
    let nn_tot = nn.iter().sum::<f64>().max(1.0);

    let mut zc_bar = vec![Complex64::new(0.0, 0.0); nf];
    let mut zn_bar = vec![Complex64::new(0.0, 0.0); nf];
    for bi in 0..b {
        for f in 0..nf {
            zc_bar[f] += zc[bi][f];
            zn_bar[f] += zn[bi][f];
        }
    }
    for f in 0..nf {
        zc_bar[f] /= nc_tot;
        zn_bar[f] /= nn_tot;
    }

    let z_diff: Vec<Complex64> = (0..nf).map(|f| zc_bar[f] - zn_bar[f]).collect();
    let obs_s1: Vec<f64> = z_diff.iter().map(|z| z.norm_sqr()).collect();
    let max_obs_on = obs_s1[..N_ON]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let obs_f0 = obs_s1[f0_i];

    let amp_c = zc_bar[f0_i].norm();
    let amp_n = zn_bar[f0_i].norm();
    let obs_diff = amp_c - amp_n;
    let u_c = zc_bar[f0_i] / amp_c.max(1e-18);
    let proj_diff = (z_diff[f0_i] * u_c.conj()).re;
    let v_num = 1.0 / nc_tot + 1.0 / nn_tot;

    let (ge_swap, ge_f0): (usize, usize) = (0..n_perm)
        .into_par_iter()
        .map(|pi| {
            let mut ncp = 0.0_f64;
            let mut nnp = 0.0_f64;
            let mut zcp = vec![Complex64::new(0.0, 0.0); nf];
            let mut znp = vec![Complex64::new(0.0, 0.0); nf];
            if let Some(sw) = explicit_swaps {
                let row = &sw[pi * b..(pi + 1) * b];
                for bi in 0..b {
                    let s = row[bi];
                    let om = 1.0 - s;
                    ncp += om * nc[bi] + s * nn[bi];
                    nnp += om * nn[bi] + s * nc[bi];
                    for f in 0..nf {
                        zcp[f] += zc[bi][f] * om + zn[bi][f] * s;
                        znp[f] += zn[bi][f] * om + zc[bi][f] * s;
                    }
                }
            } else {
                let mut rng = ChaCha8Rng::seed_from_u64(
                    seed ^ ((pi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                for bi in 0..b {
                    if rng.gen::<bool>() {
                        ncp += nn[bi];
                        nnp += nc[bi];
                        for f in 0..nf {
                            zcp[f] += zn[bi][f];
                            znp[f] += zc[bi][f];
                        }
                    } else {
                        ncp += nc[bi];
                        nnp += nn[bi];
                        for f in 0..nf {
                            zcp[f] += zc[bi][f];
                            znp[f] += zn[bi][f];
                        }
                    }
                }
            }
            ncp = ncp.max(1.0);
            nnp = nnp.max(1.0);
            let v_scale = v_num / (1.0 / ncp + 1.0 / nnp);
            let mut max_on = 0.0_f64;
            for f in 0..N_ON {
                let p = (zcp[f] / ncp - znp[f] / nnp).norm_sqr() * v_scale;
                if p > max_on {
                    max_on = p;
                }
            }
            let p_f0_val = (zcp[f0_i] / ncp - znp[f0_i] / nnp).norm_sqr() * v_scale;
            (usize::from(max_on >= max_obs_on), usize::from(p_f0_val >= obs_f0))
        })
        .reduce(|| (0, 0), |a, c| (a.0 + c.0, a.1 + c.1));

    let zc0: Vec<Complex64> = zc.iter().map(|r| r[f0_i]).collect();
    let zn0: Vec<Complex64> = zn.iter().map(|r| r[f0_i]).collect();
    let boot_pairs: Vec<(f64, f64)> = (0..n_boot)
        .into_par_iter()
        .map(|bi| {
            let mut rng = ChaCha8Rng::seed_from_u64(
                seed.wrapping_add(500_009)
                    ^ ((bi as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
            );
            let mut bcz = Complex64::new(0.0, 0.0);
            let mut bnz = Complex64::new(0.0, 0.0);
            let mut bcn = 0.0_f64;
            let mut bnn = 0.0_f64;
            for _ in 0..b {
                let ix = rng.gen_range(0..b);
                bcz += zc0[ix];
                bnz += zn0[ix];
                bcn += nc[ix];
                bnn += nn[ix];
            }
            let bc = bcz / bcn.max(1.0);
            let bn = bnz / bnn.max(1.0);
            (bc.norm() - bn.norm(), ((bc - bn) * u_c.conj()).re)
        })
        .collect();

    let mut b_diffs: Vec<f64> = boot_pairs.iter().map(|x| x.0).collect();
    let mut b_proj: Vec<f64> = boot_pairs.iter().map(|x| x.1).collect();
    b_diffs.sort_by(|a, b| a.total_cmp(b));
    b_proj.sort_by(|a, b| a.total_cmp(b));

    Some(PairedSwapStats {
        n_clusters: b,
        amp_cell_f0: amp_c,
        amp_naked_f0: amp_n,
        amp_diff_cell_minus_naked: obs_diff,
        amp_diff_boot95_ci: [percentile_linear(&b_diffs, 2.5), percentile_linear(&b_diffs, 97.5)],
        proj_diff_along_cell_phase: proj_diff,
        proj_diff_boot95_ci: [percentile_linear(&b_proj, 2.5), percentile_linear(&b_proj, 97.5)],
        p_swap: ((1 + ge_swap) as f64) / ((n_perm + 1) as f64),
        p_f0_swap: ((1 + ge_f0) as f64) / ((n_perm + 1) as f64),
    })
}
