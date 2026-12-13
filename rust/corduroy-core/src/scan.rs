use std::collections::{BTreeMap, BTreeSet};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::Serialize;

use crate::constants::{all_freqs, encode_ascii, t_step_146, t_step_147_half};
use crate::dsp::{build_masked_gls_matrix, Taper};
use crate::inference::{
    aggregate_macroblocks_from_matched, compare_paired_a1, summarize_a1_from_clusters,
    A1ChannelStats, PairedSwapStats, SingleChannelClusters,
};
use crate::matching::{filter_and_thin_chroms, LocalKmerIndex, MatchedTwins};
use crate::templates::load_mouse_templates;

#[derive(Debug, Clone)]
pub struct ScanConfig {
    pub mask_radius: i32,
    pub is_half: bool,
    pub thin_bp: i64,
    pub max_events: Option<usize>,
    pub k_twins: usize,
    pub d_min: i64,
    pub d_max: i64,
    pub band_fallback: bool,
    pub d_max_fallback: i64,
    pub keff_fallback_thresh: f64,
    pub n_perm: usize,
    pub n_boot: usize,
    pub seed: u64,
}

impl Default for ScanConfig {
    fn default() -> Self {
        Self {
            mask_radius: 5,
            is_half: false,
            thin_bp: 200,
            max_events: None,
            k_twins: 8,
            d_min: 200,
            d_max: 500,
            band_fallback: true,
            d_max_fallback: 1500,
            keff_fallback_thresh: 4.0,
            n_perm: 1000,
            n_boot: 1000,
            seed: 42,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct EventQc {
    pub n_input: usize,
    pub n_valid_whole147bp: usize,
    pub n_thinned: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct A1ScanResult {
    pub n_a1_pairs: usize,
    pub n_events_unmatchable: usize,
    pub n_clusters: usize,
    pub cluster_unit: String,
    pub mask_m_bp: i32,
    pub is_half_int_center: bool,
    pub k_twins_requested: usize,
    pub k_eff_mean: f64,
    pub k_eff_median: f64,
    pub frac_full_k: f64,
    pub control_band_bp: Option<[i64; 2]>,
    pub band_fallback_triggered: bool,
    pub n_perm: usize,
    pub n_boot: usize,
    pub warning: Option<String>,
    pub ww_ss: Option<A1ChannelStats>,
    pub rank12: Option<A1ChannelStats>,
}

#[derive(Debug, Clone, Serialize)]
pub struct FullScanOutput {
    pub event_qc: EventQc,
    pub a1: A1ScanResult,
    pub naked_event_qc: Option<EventQc>,
    pub naked_a1: Option<A1ScanResult>,
    pub paired_cell_vs_naked_a1: Option<PairedSwapStats>,
}

fn median_u32(vals: &[u32]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2] as f64
    } else {
        0.5 * ((s[n / 2 - 1] as f64) + (s[n / 2] as f64))
    }
}

fn collect_local_pools<'a>(
    chroms: &[String],
    seqb_map: &BTreeMap<String, Vec<u8>>,
    win_ok: &BTreeMap<String, Vec<u8>>,
    sub_pos: &BTreeMap<String, Vec<i64>>,
    sub_grp: Option<&BTreeMap<String, Vec<i32>>>,
    use_groups: bool,
    is_half: bool,
    d_min: i64,
    d_max: i64,
    k_twins: usize,
    seed: u64,
) -> (
    BTreeMap<String, MatchedTwins>,
    BTreeMap<String, Vec<i32>>,
    Vec<u32>,
    usize,
) {
    let mut matched_by_c = BTreeMap::new();
    let mut grp_by_c = BTreeMap::new();
    let mut ke_all = Vec::new();
    let mut n_unmatchable = 0usize;

    for (ci, c) in chroms.iter().enumerate() {
        let ps = match sub_pos.get(c) {
            Some(v) if !v.is_empty() => v,
            _ => continue,
        };
        let seq_b = &seqb_map[c];
        let w_ok = &win_ok[c];
        let idx = LocalKmerIndex::build(seq_b, w_ok, is_half);
        let mt = idx.sample_k_twins(
            ps,
            k_twins,
            d_min,
            d_max,
            seed ^ ((ci as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)),
        );
        n_unmatchable += mt.n_unmatchable;
        if mt.kept_pos.is_empty() {
            continue;
        }
        if use_groups {
            if let Some(gs) = sub_grp.and_then(|g| g.get(c)) {
                let kg: Vec<i32> = mt.kept_indices.iter().map(|&ix| gs[ix]).collect();
                grp_by_c.insert(c.clone(), kg);
            }
        }
        ke_all.extend_from_slice(&mt.lens);
        matched_by_c.insert(c.clone(), mt);
    }

    let _ = seqb_map;
    (matched_by_c, grp_by_c, ke_all, n_unmatchable)
}

pub fn run_single_a1_core(
    chroms: &[String],
    seqb_map: &BTreeMap<String, Vec<u8>>,
    win_ok: &BTreeMap<String, Vec<u8>>,
    pos_by_c: &BTreeMap<String, Vec<i64>>,
    groups_by_c: Option<&BTreeMap<String, Vec<i32>>>,
    controls_by_c: Option<&BTreeMap<String, Vec<i64>>>,
    cfg: &ScanConfig,
    seed: u64,
) -> (A1ScanResult, Option<SingleChannelClusters>) {
    assert!(cfg.k_twins >= 1, "k_twins must be >= 1");
    assert!(cfg.d_min >= 1 && cfg.d_max >= cfg.d_min, "invalid band");

    let tmpls = load_mouse_templates();
    let tmpl = tmpls
        .get(&cfg.mask_radius)
        .unwrap_or_else(|| panic!("Unsupported mask_radius={}", cfg.mask_radius));
    let mut rng = ChaCha8Rng::seed_from_u64(seed);

    let mut all_ev: Vec<(usize, i64, i32)> = Vec::new();
    for (ci, c) in chroms.iter().enumerate() {
        if let Some(pa) = pos_by_c.get(c) {
            let ga = groups_by_c.and_then(|g| g.get(c));
            if let Some(v) = ga {
                assert_eq!(v.len(), pa.len(), "groups_by_c[{c}] length mismatch");
            }
            for (i, &p) in pa.iter().enumerate() {
                all_ev.push((ci, p, ga.map(|v| v[i]).unwrap_or(0)));
            }
        }
    }
    if all_ev.is_empty() {
        return (
            A1ScanResult {
                n_a1_pairs: 0,
                n_events_unmatchable: 0,
                n_clusters: 0,
                cluster_unit: "10kb_macroblocks".to_string(),
                mask_m_bp: cfg.mask_radius,
                is_half_int_center: cfg.is_half,
                k_twins_requested: cfg.k_twins,
                k_eff_mean: 0.0,
                k_eff_median: 0.0,
                frac_full_k: 0.0,
                control_band_bp: Some([cfg.d_min, cfg.d_max]),
                band_fallback_triggered: false,
                n_perm: cfg.n_perm,
                n_boot: cfg.n_boot,
                warning: Some("No events survived filtering.".to_string()),
                ww_ss: None,
                rank12: None,
            },
            None,
        );
    }

    if let Some(cap) = cfg.max_events {
        if cap > 0 && all_ev.len() > cap {
            let n = all_ev.len();
            let mut chosen = Vec::with_capacity(cap);
            let mut pool: Vec<usize> = (0..n).collect();
            for i in 0..cap {
                let j = rng.gen_range(i..n);
                pool.swap(i, j);
                chosen.push(pool[i]);
            }
            chosen.sort_unstable();
            all_ev = chosen.into_iter().map(|i| all_ev[i]).collect();
        }
    }

    let mut sub_pos: BTreeMap<String, Vec<i64>> = BTreeMap::new();
    let mut sub_grp: BTreeMap<String, Vec<i32>> = BTreeMap::new();
    for c in chroms {
        sub_pos.insert(c.clone(), Vec::new());
        sub_grp.insert(c.clone(), Vec::new());
    }
    for (ci, p, g) in all_ev {
        let c = &chroms[ci];
        sub_pos.get_mut(c).unwrap().push(p);
        sub_grp.get_mut(c).unwrap().push(g);
    }

    let mut use_groups = false;
    if groups_by_c.is_some() {
        let uniq: BTreeSet<i32> = sub_grp.values().flat_map(|v| v.iter().copied()).collect();
        if uniq.len() >= 20 {
            use_groups = true;
        }
    }
    let sub_grp_opt = if groups_by_c.is_some() {
        Some(&sub_grp)
    } else {
        None
    };

    let mut band_fallback_triggered = false;
    let mut active_d_max: Option<i64> = Some(cfg.d_max);
    let mut k_req = cfg.k_twins;

    let (matched_by_c, grp_by_c, ke_all, n_unmatchable) = if let Some(ctrls) = controls_by_c {
        k_req = 1;
        active_d_max = None;
        let mut mb = BTreeMap::new();
        let mut gb = BTreeMap::new();
        let mut ke = Vec::new();
        let mut nun = 0usize;
        for c in chroms {
            let ps = &sub_pos[c];
            if ps.is_empty() {
                continue;
            }
            let cs = ctrls.get(c).map(|v| v.as_slice()).unwrap_or(&[]);
            if cs.is_empty() {
                nun += ps.len();
                continue;
            }
            let seq_len = seqb_map[c].len();
            let hi_lim = if cfg.is_half {
                seq_len.saturating_sub(80)
            } else {
                seq_len.saturating_sub(76)
            } as i64;
            let mut kpos = Vec::new();
            let mut kgrp = Vec::new();
            let mut ftw = Vec::new();
            let mut lns = Vec::new();
            let mut kind = Vec::new();
            // Sample without replacement when cs.len() >= ps.len() (parity with np.random.Generator.choice)
            let sampled_ctrl: Vec<i64> = if cs.len() >= ps.len() {
                let mut pool: Vec<usize> = (0..cs.len()).collect();
                let mut out = Vec::with_capacity(ps.len());
                for i in 0..ps.len() {
                    let j = rng.gen_range(i..cs.len());
                    pool.swap(i, j);
                    out.push(cs[pool[i]]);
                }
                out
            } else {
                (0..ps.len())
                    .map(|_| cs[rng.gen_range(0..cs.len())])
                    .collect()
            };
            for (i, (&p, cp)) in ps.iter().zip(sampled_ctrl.into_iter()).enumerate() {
                if cp < 80 || cp >= hi_lim {
                    nun += 1;
                } else {
                    kind.push(i);
                    kpos.push(p);
                    if use_groups {
                        kgrp.push(sub_grp[c][i]);
                    }
                    ftw.push(cp);
                    lns.push(1u32);
                    ke.push(1u32);
                }
            }
            if !kpos.is_empty() {
                mb.insert(
                    c.clone(),
                    MatchedTwins {
                        kept_pos: kpos,
                        kept_indices: kind,
                        flat_twins: ftw,
                        lens: lns,
                        n_unmatchable: 0,
                    },
                );
                if use_groups {
                    gb.insert(c.clone(), kgrp);
                }
            }
        }
        (mb, gb, ke, nun)
    } else {
        let s1 = rng.gen::<u64>();
        let (mb, gb, ke, nun) = collect_local_pools(
            chroms,
            seqb_map,
            win_ok,
            &sub_pos,
            sub_grp_opt,
            use_groups,
            cfg.is_half,
            cfg.d_min,
            cfg.d_max,
            k_req,
            s1,
        );
        let mean_ke = if ke.is_empty() {
            0.0
        } else {
            (ke.iter().map(|&x| x as f64).sum::<f64>()) / (ke.len() as f64)
        };
        if cfg.band_fallback
            && k_req > 1
            && cfg.d_max < cfg.d_max_fallback
            && (ke.is_empty() || mean_ke < cfg.keff_fallback_thresh)
        {
            let s_fb = rng.gen::<u64>();
            active_d_max = Some(cfg.d_max_fallback);
            band_fallback_triggered = true;
            collect_local_pools(
                chroms,
                seqb_map,
                win_ok,
                &sub_pos,
                sub_grp_opt,
                use_groups,
                cfg.is_half,
                cfg.d_min,
                cfg.d_max_fallback,
                k_req,
                s_fb,
            )
        } else {
            (mb, gb, ke, nun)
        }
    };

    if use_groups {
        let surv_uniq: BTreeSet<i32> = grp_by_c.values().flat_map(|v| v.iter().copied()).collect();
        if surv_uniq.len() < 20 {
            use_groups = false;
        }
    }
    let cluster_unit = if use_groups {
        "user_groups".to_string()
    } else {
        "10kb_macroblocks".to_string()
    };

    let t_step = if cfg.is_half {
        t_step_147_half()
    } else {
        t_step_146()
    };
    let p_mat = build_masked_gls_matrix(
        t_step,
        all_freqs(),
        cfg.mask_radius as f64,
        Taper::Dpss,
        1.0,
    );

    let chunk_iter = chroms.iter().enumerate().filter_map(|(ci, c)| {
        let mt = matched_by_c.get(c)?;
        let g_opt = if use_groups {
            grp_by_c.get(c).map(|v| v.as_slice())
        } else {
            None
        };
        Some((
            ci,
            seqb_map[c].as_slice(),
            mt.kept_pos.as_slice(),
            mt.flat_twins.as_slice(),
            mt.lens.as_slice(),
            g_opt,
        ))
    });

    let (clusters, gmb_r12) = aggregate_macroblocks_from_matched(
        chunk_iter,
        &p_mat,
        -73,
        &tmpl.w_ww_conj,
        &tmpl.w12_conj,
        use_groups,
    );

    let b = clusters.ids.len();
    let n_pairs = clusters.n_events.iter().sum::<f64>().round() as usize;
    let ke_mean = if ke_all.is_empty() {
        0.0
    } else {
        ke_all.iter().map(|&x| x as f64).sum::<f64>() / (ke_all.len() as f64)
    };
    let ke_med = median_u32(&ke_all);
    let frac_full = if ke_all.is_empty() {
        0.0
    } else {
        ke_all.iter().filter(|&&x| (x as usize) == k_req).count() as f64 / (ke_all.len() as f64)
    };

    if b < 10 || n_pairs < 50 {
        return (
            A1ScanResult {
                n_a1_pairs: n_pairs,
                n_events_unmatchable: n_unmatchable,
                n_clusters: b,
                cluster_unit,
                mask_m_bp: cfg.mask_radius,
                is_half_int_center: cfg.is_half,
                k_twins_requested: k_req,
                k_eff_mean: ke_mean,
                k_eff_median: ke_med,
                frac_full_k: frac_full,
                control_band_bp: active_d_max.map(|dm| [cfg.d_min, dm]),
                band_fallback_triggered,
                n_perm: cfg.n_perm,
                n_boot: cfg.n_boot,
                warning: Some(format!(
                    "Insufficient pairs/clusters for inference (n_pairs={n_pairs}, B={b}; need >=50 pairs and >=10 clusters)."
                )),
                ww_ss: None,
                rank12: None,
            },
            None,
        );
    }

    let (ww, r12) = summarize_a1_from_clusters(&clusters, cfg.n_perm, cfg.n_boot, seed, None);

    (
        A1ScanResult {
            n_a1_pairs: n_pairs,
            n_events_unmatchable: n_unmatchable,
            n_clusters: b,
            cluster_unit,
            mask_m_bp: cfg.mask_radius,
            is_half_int_center: cfg.is_half,
            k_twins_requested: k_req,
            k_eff_mean: ke_mean,
            k_eff_median: ke_med,
            frac_full_k: frac_full,
            control_band_bp: active_d_max.map(|dm| [cfg.d_min, dm]),
            band_fallback_triggered,
            n_perm: cfg.n_perm,
            n_boot: cfg.n_boot,
            warning: None,
            ww_ss: Some(ww),
            rank12: Some(r12),
        },
        Some(gmb_r12),
    )
}

pub fn run_mapfree_scan_core(
    seqs: &BTreeMap<String, Vec<u8>>,
    seqs_are_encoded: bool,
    events_by_c: &BTreeMap<String, Vec<i64>>,
    win_ok: &BTreeMap<String, Vec<u8>>,
    groups_by_c: Option<&BTreeMap<String, Vec<i32>>>,
    controls_by_c: Option<&BTreeMap<String, Vec<i64>>>,
    naked_events_by_c: Option<&BTreeMap<String, Vec<i64>>>,
    cfg: &ScanConfig,
) -> FullScanOutput {
    let chroms: Vec<String> = seqs.keys().cloned().collect();
    let seqb_map: BTreeMap<String, Vec<u8>> = if seqs_are_encoded {
        seqs.clone()
    } else {
        seqs.iter()
            .map(|(k, v)| (k.clone(), encode_ascii(v)))
            .collect()
    };

    let (ev_t, gr_t, n_in, n_valid, n_thin) = filter_and_thin_chroms(
        events_by_c,
        win_ok,
        groups_by_c,
        cfg.thin_bp,
        cfg.is_half,
        cfg.seed,
    );
    let ctrl_t = controls_by_c.map(|c| {
        filter_and_thin_chroms(c, win_ok, None, cfg.thin_bp, cfg.is_half, cfg.seed.wrapping_add(11)).0
    });

    let (a1_res, gmb_cell) = run_single_a1_core(
        &chroms,
        &seqb_map,
        win_ok,
        &ev_t,
        gr_t.as_ref(),
        ctrl_t.as_ref(),
        cfg,
        cfg.seed,
    );

    let (naked_event_qc, naked_a1, paired_cell_vs_naked_a1) = if let Some(nak_ev) = naked_events_by_c {
        let (nak_t, _, ni, nv, nt) = filter_and_thin_chroms(
            nak_ev,
            win_ok,
            None,
            cfg.thin_bp,
            cfg.is_half,
            cfg.seed.wrapping_add(23),
        );
        let (a1_nak, gmb_nak) = run_single_a1_core(
            &chroms,
            &seqb_map,
            win_ok,
            &nak_t,
            None,
            None,
            cfg,
            cfg.seed.wrapping_add(29),
        );
        let swap = match (gmb_cell.as_ref(), gmb_nak.as_ref()) {
            (Some(zc), Some(zn)) => compare_paired_a1(zc, zn, cfg.n_perm, cfg.n_boot, cfg.seed.wrapping_add(101), None),
            _ => None,
        };
        (
            Some(EventQc {
                n_input: ni,
                n_valid_whole147bp: nv,
                n_thinned: nt,
            }),
            Some(a1_nak),
            swap,
        )
    } else {
        (None, None, None)
    };

    FullScanOutput {
        event_qc: EventQc {
            n_input: n_in,
            n_valid_whole147bp: n_valid,
            n_thinned: n_thin,
        },
        a1: a1_res,
        naked_event_qc,
        naked_a1,
        paired_cell_vs_naked_a1,
    }
}
