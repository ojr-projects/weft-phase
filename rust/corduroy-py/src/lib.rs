use std::collections::BTreeMap;

use num_complex::Complex64;
use numpy::{
    PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use corduroy_core::{
    aggregate_macroblocks_from_matched, compare_paired_a1, dpss0, encode_ascii,
    expand_win147_to_win501, greedy_thin_positions, load_mouse_templates, proj_gls_batch_windows,
    run_mapfree_scan_core, run_structural_decomposition_core, run_translational_scan_core,
    summarize_a1_from_clusters, A1ChannelStats, DecompositionConfig, LocalKmerIndex,
    MaskedGlsMatrix, PairedSwapStats, ScanConfig, SingleChannelClusters, Taper,
    TranslationalConfig, TranslationalCorpus, TranslationalTemplate,
};

fn round_n(v: f64, dec: i32) -> f64 {
    let f = 10.0_f64.powi(dec);
    let r = (v * f).round() / f;
    if r == 0.0 { 0.0 } else { r }
}

fn format_p_bound(p: f64, n_perm: usize) -> String {
    if n_perm == 0 {
        return "N/A (0 draws)".to_string();
    }
    let floor = 1.0 / ((n_perm + 1) as f64);
    if p <= floor * 1.05 {
        format!("<= {:.3} ({} draws)", 1.0 / (n_perm as f64), n_perm)
    } else {
        format!("= {:.4} ({} draws)", p, n_perm)
    }
}

fn channel_stats_to_dict<'py>(py: Python<'py>, st: &A1ChannelStats, n_perm: usize) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("P_star_bp", round_n(st.p_star_bp, 3))?;
    d.set_item("R_nb", round_n(st.r_nb, 3))?;
    d.set_item("Delta_nb", round_n(st.delta_nb, 8))?;
    d.set_item("p_FWER", round_n(st.p_fwer, 5))?;
    d.set_item("p_FWER_str", format_p_bound(st.p_fwer, n_perm))?;
    d.set_item("p_f0", round_n(st.p_f0, 5))?;
    d.set_item("passes_joint_A1_gate", st.passes_joint_a1_gate)?;
    d.set_item("snr_z_f0", round_n(st.snr_z_f0, 3))?;
    d.set_item("phi_pred_deg", round_n(st.phi_pred_deg, 2))?;
    d.set_item("phi_ci95_deg", st.phi_ci95_deg.to_vec())?;
    d.set_item("phi_ci95_width_deg", st.phi_ci95_width_deg)?;
    d.set_item("phi_se_deg", st.phi_se_deg)?;
    let ori = if st.sign == "OUT" {
        "Minor-Groove-OUT (~0 deg)"
    } else {
        "Minor-Groove-IN (~180 deg)"
    };
    d.set_item("orientation", ori)?;
    d.set_item("sign", &st.sign)?;
    d.set_item("amp_norm_f0", round_n(st.amp_norm_f0, 6))?;
    d.set_item(
        "s1_spectrum",
        st.s1_spectrum.iter().map(|&x| round_n(x, 8)).collect::<Vec<f64>>(),
    )?;
    d.set_item("s1_spectrum_raw", st.s1_spectrum.clone())?;
    d.set_item("R_nb_raw", st.r_nb)?;
    d.set_item("Delta_nb_raw", st.delta_nb)?;
    d.set_item("snr_z_f0_raw", st.snr_z_f0)?;
    d.set_item("phi_pred_deg_raw", st.phi_pred_deg)?;
    d.set_item("amp_norm_f0_raw", st.amp_norm_f0)?;
    d.set_item(
        "all_freqs_bp_inv",
        st.all_freqs_bp_inv.iter().map(|&x| round_n(x, 7)).collect::<Vec<f64>>(),
    )?;
    Ok(d)
}

fn swap_to_dict<'py>(py: Python<'py>, sw: &PairedSwapStats, n_perm: usize) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("n_clusters", sw.n_clusters)?;
    d.set_item("amp_cell_f0", round_n(sw.amp_cell_f0, 6))?;
    d.set_item("amp_naked_f0", round_n(sw.amp_naked_f0, 6))?;
    d.set_item("amp_diff_cell_minus_naked", round_n(sw.amp_diff_cell_minus_naked, 6))?;
    d.set_item("amp_diff_cell_minus_naked_raw", sw.amp_diff_cell_minus_naked)?;
    d.set_item(
        "amp_diff_boot95_ci",
        vec![round_n(sw.amp_diff_boot95_ci[0], 6), round_n(sw.amp_diff_boot95_ci[1], 6)],
    )?;
    d.set_item("proj_diff_along_cell_phase", round_n(sw.proj_diff_along_cell_phase, 6))?;
    d.set_item("proj_diff_along_cell_phase_raw", sw.proj_diff_along_cell_phase)?;
    d.set_item(
        "proj_diff_boot95_ci",
        vec![round_n(sw.proj_diff_boot95_ci[0], 6), round_n(sw.proj_diff_boot95_ci[1], 6)],
    )?;
    d.set_item("p_swap", round_n(sw.p_swap, 5))?;
    d.set_item("p_f0_swap", round_n(sw.p_f0_swap, 5))?;
    d.set_item("p_swap_raw", sw.p_swap)?;
    d.set_item("p_f0_swap_raw", sw.p_f0_swap)?;
    d.set_item("p_swap_str", format_p_bound(sw.p_swap, n_perm))?;
    Ok(d)
}

#[pyfunction]
#[pyo3(signature = (length, nw = 1.0))]
fn dpss0_rs<'py>(py: Python<'py>, length: usize, nw: f64) -> PyResult<Bound<'py, PyArray1<f64>>> {
    if length < 2 {
        return Err(PyValueError::new_err("length must be >= 2"));
    }
    let v = dpss0(length, nw);
    Ok(PyArray1::from_vec(py, v))
}

#[pyfunction]
#[pyo3(signature = (t_coords, freqs, mask_radius = 0.0, taper = "dpss", nw = 1.0))]
fn build_masked_gls_matrix_rs<'py>(
    py: Python<'py>,
    t_coords: PyReadonlyArray1<'py, f64>,
    freqs: PyReadonlyArray1<'py, f64>,
    mask_radius: f64,
    taper: &str,
    nw: f64,
) -> PyResult<Bound<'py, PyArray2<Complex64>>> {
    let tp = match taper {
        "dpss" => Taper::Dpss,
        "boxcar" => Taper::Boxcar,
        _ => return Err(PyValueError::new_err(format!("Unknown taper: {taper}"))),
    };
    let tc: Vec<f64> = t_coords.as_array().iter().copied().collect();
    let fr: Vec<f64> = freqs.as_array().iter().copied().collect();
    if tc.len() < 2 {
        return Err(PyValueError::new_err("t_coords must have length >= 2"));
    }
    let keep_cnt = tc.iter().filter(|&&t| t.abs() > mask_radius).count();
    if keep_cnt < 16 {
        return Err(PyValueError::new_err(format!(
            "mask_radius={mask_radius} leaves too few points ({keep_cnt} < 16)"
        )));
    }
    if matches!(tp, Taper::Dpss) {
        let w = dpss0(tc.len(), nw);
        if tc
            .iter()
            .zip(w.iter())
            .any(|(&t, &wt)| t.abs() > mask_radius && wt <= 0.0)
        {
            return Err(PyValueError::new_err("Non-positive DPSS taper weights encountered"));
        }
    }
    let mat = corduroy_core::build_masked_gls_matrix(&tc, &fr, mask_radius, tp, nw);
    let out = PyArray2::zeros(py, [mat.l_steps, mat.n_freqs], false);
    unsafe {
        out.as_slice_mut()?.copy_from_slice(&mat.full);
    }
    Ok(out)
}

#[pyfunction]
fn proj_gls_batch_rs<'py>(
    py: Python<'py>,
    enc_u8: PyReadonlyArray2<'py, u8>,
    p_mat: PyReadonlyArray2<'py, Complex64>,
    w_conj_list: &Bound<'py, PyList>,
) -> PyResult<Vec<Bound<'py, PyArray2<Complex64>>>> {
    let sh_e = enc_u8.shape();
    let n_rows = sh_e[0];
    let win_len = sh_e[1];
    let sh_p = p_mat.shape();
    let l_steps = sh_p[0];
    let nf = sh_p[1];

    if n_rows > 0 && win_len != l_steps + 1 {
        return Err(PyValueError::new_err(format!(
            "enc_u8 width ({win_len}) must equal p_mat rows + 1 ({})",
            l_steps + 1
        )));
    }

    let mut w_vecs: Vec<[Complex64; 16]> = Vec::with_capacity(w_conj_list.len());
    for item in w_conj_list.iter() {
        let arr: PyReadonlyArray1<Complex64> = item.extract()?;
        let sl = arr.as_slice()?;
        if sl.len() != 16 {
            return Err(PyValueError::new_err("each w_conj must have length 16"));
        }
        let mut buf = [Complex64::new(0.0, 0.0); 16];
        buf.copy_from_slice(sl);
        w_vecs.push(buf);
    }

    if n_rows == 0 {
        return Ok(w_vecs
            .iter()
            .map(|_| PyArray2::zeros(py, [0, nf], false))
            .collect());
    }

    let p_owned: Vec<Complex64> = p_mat.as_array().iter().copied().collect();
    let mut keep_idx = Vec::new();
    let mut p_re = Vec::new();
    let mut p_im = Vec::new();
    for s in 0..l_steps {
        let row = &p_owned[s * nf..(s + 1) * nf];
        if row.iter().any(|z| z.re != 0.0 || z.im != 0.0) {
            keep_idx.push(s);
            for z in row {
                p_re.push(z.re);
                p_im.push(z.im);
            }
        }
    }
    let m_mat = MaskedGlsMatrix {
        l_steps,
        n_freqs: nf,
        full: p_owned,
        keep_idx,
        p_re,
        p_im,
    };

    let enc_owned: Vec<u8> = enc_u8.as_array().iter().copied().collect();
    let res = py.allow_threads(|| proj_gls_batch_windows(&enc_owned, n_rows, win_len, &m_mat, &w_vecs));

    let mut py_outs = Vec::with_capacity(res.len());
    for ch_vec in res {
        let arr = PyArray2::zeros(py, [n_rows, nf], false);
        unsafe {
            arr.as_slice_mut()?.copy_from_slice(&ch_vec);
        }
        py_outs.push(arr);
    }
    Ok(py_outs)
}

#[pyfunction]
#[pyo3(signature = (positions, min_dist = 200, seed = 42))]
fn greedy_thin_rs<'py>(
    py: Python<'py>,
    positions: PyReadonlyArray1<'py, i64>,
    min_dist: i64,
    seed: u64,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let sl = positions.as_slice()?;
    let kept = py.allow_threads(|| greedy_thin_positions(sl, min_dist, seed));
    Ok(PyArray1::from_vec(py, kept))
}

#[pyfunction]
#[pyo3(signature = (positions, seq_bytes, win_ok, is_half = false, k_twins = 8, d_min = 200, d_max = 500, seed = 42))]
fn match_local_ktwins_rs<'py>(
    py: Python<'py>,
    positions: PyReadonlyArray1<'py, i64>,
    seq_bytes: PyReadonlyArray1<'py, u8>,
    win_ok: PyReadonlyArray1<'py, bool>,
    is_half: bool,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    seed: u64,
) -> PyResult<(
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<usize>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<u32>>,
    usize,
)> {
    if k_twins < 1 {
        return Err(PyValueError::new_err("k_twins must be >= 1"));
    }
    if d_min < 1 || d_max < d_min {
        return Err(PyValueError::new_err("invalid control band: require 1 <= d_min <= d_max"));
    }
    let pos_v: Vec<i64> = positions.as_array().iter().copied().collect();
    let seq_v: Vec<u8> = seq_bytes.as_array().iter().copied().collect();
    let wok_v: Vec<u8> = win_ok.as_array().iter().map(|&b| u8::from(b)).collect();
    if seq_v.len() != wok_v.len() {
        return Err(PyValueError::new_err("seq_bytes and win_ok length mismatch"));
    }
    if seq_v.len() > u32::MAX as usize {
        return Err(PyValueError::new_err("sequence length exceeds u32::MAX"));
    }
    let mt = py.allow_threads(|| {
        let idx = LocalKmerIndex::build(&seq_v, &wok_v, is_half);
        idx.sample_k_twins(&pos_v, k_twins, d_min, d_max, seed)
    });
    Ok((
        PyArray1::from_vec(py, mt.kept_pos),
        PyArray1::from_vec(py, mt.kept_indices),
        PyArray1::from_vec(py, mt.flat_twins),
        PyArray1::from_vec(py, mt.lens),
        mt.n_unmatchable,
    ))
}

fn extract_seqb_map<'py>(seqs_dict: &Bound<'py, PyDict>) -> PyResult<BTreeMap<String, Vec<u8>>> {
    let mut out = BTreeMap::new();
    for (k_any, v_any) in seqs_dict.iter() {
        let k: String = k_any.extract()?;
        if let Ok(s) = v_any.extract::<String>() {
            out.insert(k, encode_ascii(s.as_bytes()));
        } else {
            let arr: PyReadonlyArray1<u8> = v_any.extract()?;
            out.insert(k, arr.as_array().iter().copied().collect());
        }
    }
    Ok(out)
}

#[pyfunction]
#[pyo3(signature = (seqb_dict, matched_dict, groups_dict = None, mask_radius = 5, is_half = false, n_perm = 1000, n_boot = 1000, seed = 42, explicit_signs = None))]
fn run_a1_from_matched_rs<'py>(
    py: Python<'py>,
    seqb_dict: &Bound<'py, PyDict>,
    matched_dict: &Bound<'py, PyDict>,
    groups_dict: Option<&Bound<'py, PyDict>>,
    mask_radius: i32,
    is_half: bool,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
    explicit_signs: Option<PyReadonlyArray2<'py, f64>>,
) -> PyResult<Bound<'py, PyDict>> {
    let seqb_map = extract_seqb_map(seqb_dict)?;
    let mut matched_owned: Vec<(String, Vec<i64>, Vec<i64>, Vec<u32>, Option<Vec<i32>>)> = Vec::new();
    let mut chroms: Vec<String> = seqb_map.keys().cloned().collect();
    chroms.sort();

    for c in &chroms {
        if let Some(val) = matched_dict.get_item(c)? {
            let (kp, ftw, lns): (
                PyReadonlyArray1<i64>,
                PyReadonlyArray1<i64>,
                PyReadonlyArray1<u32>,
            ) = val.extract()?;
            let grp = match groups_dict {
                Some(gd) => match gd.get_item(c)? {
                    Some(gval) => {
                        let ga: PyReadonlyArray1<i32> = gval.extract()?;
                        Some(ga.as_array().iter().copied().collect())
                    }
                    None => None,
                },
                None => None,
            };
            matched_owned.push((
                c.clone(),
                kp.as_array().iter().copied().collect(),
                ftw.as_array().iter().copied().collect(),
                lns.as_array().iter().copied().collect(),
                grp,
            ));
        }
    }

    let use_groups = groups_dict.is_some();
    let r_tail = if is_half { 74i64 } else { 73i64 };
    for (c, kp, ftw, lns, grp) in &matched_owned {
        if kp.len() != lns.len() {
            return Err(PyValueError::new_err(format!("matched[{c}]: kept_pos and lens length mismatch")));
        }
        if lns.iter().any(|&ln| ln == 0) {
            return Err(PyValueError::new_err(format!("matched[{c}]: lens entries must be >= 1")));
        }
        let sum_lns: usize = lns.iter().map(|&ln| ln as usize).sum();
        if sum_lns != ftw.len() {
            return Err(PyValueError::new_err(format!("matched[{c}]: sum(lens) != len(flat_twins)")));
        }
        if let Some(g) = grp {
            if g.len() != kp.len() {
                return Err(PyValueError::new_err(format!("groups[{c}] length mismatch")));
            }
        }
        let seq_len = seqb_map[c].len() as i64;
        if kp.iter().chain(ftw.iter()).any(|&p| p < 73 || p + r_tail >= seq_len) {
            return Err(PyValueError::new_err(format!(
                "matched[{c}]: position outside valid 147/148-bp window bounds [73, {})",
                seq_len - r_tail
            )));
        }
    }

    let signs_shape = explicit_signs.as_ref().map(|s| (s.shape()[0], s.shape()[1]));
    let signs_vec: Option<Vec<f64>> = explicit_signs.map(|s| s.as_array().iter().copied().collect());

    let tmpls = load_mouse_templates();
    let tmpl = tmpls
        .get(&mask_radius)
        .ok_or_else(|| PyValueError::new_err(format!("Unsupported mask_radius={mask_radius}")))?;

    let (clusters, gmb) = py.allow_threads(|| {
        let t_step = if is_half {
            corduroy_core::t_step_147_half()
        } else {
            corduroy_core::t_step_146()
        };
        let p_mat = corduroy_core::build_masked_gls_matrix(
            t_step,
            corduroy_core::all_freqs(),
            mask_radius as f64,
            Taper::Dpss,
            1.0,
        );
        let chunk_iter = matched_owned
            .iter()
            .enumerate()
            .map(|(ci, (c, kp, ftw, lns, grp))| {
                (
                    ci,
                    seqb_map[c].as_slice(),
                    kp.as_slice(),
                    ftw.as_slice(),
                    lns.as_slice(),
                    grp.as_deref(),
                )
            });
        aggregate_macroblocks_from_matched(
            chunk_iter,
            &p_mat,
            -73,
            &tmpl.w_ww_conj,
            &tmpl.w12_conj,
            use_groups,
        )
    });

    let n_pairs = clusters.n_events.iter().sum::<f64>().round() as usize;
    if clusters.ids.is_empty() || n_pairs == 0 {
        return Err(PyValueError::new_err("No matched pairs available for A1 summary"));
    }
    if let Some((sr, sc)) = signs_shape {
        if sr != n_perm || sc != clusters.ids.len() {
            return Err(PyValueError::new_err(format!(
                "explicit_signs shape ({sr}, {sc}) must match (n_perm={n_perm}, n_clusters={})",
                clusters.ids.len()
            )));
        }
    }
    let (ww, r12) = py.allow_threads(|| {
        summarize_a1_from_clusters(
            &clusters,
            n_perm,
            n_boot,
            seed,
            signs_vec.as_deref(),
        )
    });

    let out = PyDict::new(py);
    out.set_item("n_a1_pairs", n_pairs)?;
    out.set_item("n_clusters", clusters.ids.len())?;
    out.set_item("WW-SS", channel_stats_to_dict(py, &ww, n_perm)?)?;
    out.set_item("rank12", channel_stats_to_dict(py, &r12, n_perm)?)?;
    out.set_item("cluster_ids", clusters.ids)?;
    out.set_item("gmb_cluster_ids", gmb.ids)?;
    Ok(out)
}

#[pyfunction]
#[pyo3(signature = (cell_ids, cell_n, cell_z_r12, nak_ids, nak_n, nak_z_r12, n_perm = 1000, n_boot = 1000, seed = 101, explicit_swaps = None))]
fn compare_paired_a1_rs<'py>(
    py: Python<'py>,
    cell_ids: PyReadonlyArray1<'py, i64>,
    cell_n: PyReadonlyArray1<'py, f64>,
    cell_z_r12: PyReadonlyArray2<'py, Complex64>,
    nak_ids: PyReadonlyArray1<'py, i64>,
    nak_n: PyReadonlyArray1<'py, f64>,
    nak_z_r12: PyReadonlyArray2<'py, Complex64>,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
    explicit_swaps: Option<PyReadonlyArray2<'py, f64>>,
) -> PyResult<Bound<'py, PyDict>> {
    let nf_expected = corduroy_core::all_freqs().len();
    let nf = cell_z_r12.shape()[1];
    let nf_nak = nak_z_r12.shape()[1];
    if nf != nf_expected || nf_nak != nf_expected {
        return Err(PyValueError::new_err(format!(
            "z_r12 frequency width ({nf}, {nf_nak}) must equal {nf_expected}"
        )));
    }
    let c_ids: Vec<i64> = cell_ids.as_array().iter().copied().collect();
    let c_n: Vec<f64> = cell_n.as_array().iter().copied().collect();
    let n_ids: Vec<i64> = nak_ids.as_array().iter().copied().collect();
    let n_n: Vec<f64> = nak_n.as_array().iter().copied().collect();
    if c_ids.len() != c_n.len() || c_ids.len() != cell_z_r12.shape()[0] {
        return Err(PyValueError::new_err("cell_ids, cell_n, and cell_z_r12 length mismatch"));
    }
    if n_ids.len() != n_n.len() || n_ids.len() != nak_z_r12.shape()[0] {
        return Err(PyValueError::new_err("nak_ids, nak_n, and nak_z_r12 length mismatch"));
    }

    let mut uniq_ids = std::collections::BTreeSet::new();
    uniq_ids.extend(c_ids.iter().copied());
    uniq_ids.extend(n_ids.iter().copied());
    let b_tot = uniq_ids.len();
    if let Some(ref sw) = explicit_swaps {
        if b_tot >= 10 && (sw.shape()[0] != n_perm || sw.shape()[1] != b_tot) {
            return Err(PyValueError::new_err(format!(
                "explicit_swaps shape ({}, {}) must match (n_perm={n_perm}, n_clusters={b_tot})",
                sw.shape()[0],
                sw.shape()[1]
            )));
        }
    }

    let c_flat: Vec<Complex64> = cell_z_r12.as_array().iter().copied().collect();
    let n_flat: Vec<Complex64> = nak_z_r12.as_array().iter().copied().collect();
    let cell = SingleChannelClusters {
        ids: c_ids,
        n_events: c_n,
        z: c_flat.chunks(nf).map(|s| s.to_vec()).collect(),
    };
    let nak = SingleChannelClusters {
        ids: n_ids,
        n_events: n_n,
        z: n_flat.chunks(nf).map(|s| s.to_vec()).collect(),
    };
    let sw_vec: Option<Vec<f64>> = explicit_swaps.map(|s| s.as_array().iter().copied().collect());
    let res = py.allow_threads(|| compare_paired_a1(&cell, &nak, n_perm, n_boot, seed, sw_vec.as_deref()));
    match res {
        Some(sw) => swap_to_dict(py, &sw, n_perm),
        None => {
            let d = PyDict::new(py);
            d.set_item("n_clusters", b_tot)?;
            d.set_item("warning", "Too few clusters for paired swap test.")?;
            Ok(d)
        }
    }
}

fn extract_i64_map<'py>(d: &Bound<'py, PyDict>) -> PyResult<BTreeMap<String, Vec<i64>>> {
    let mut out = BTreeMap::new();
    for (k_any, v_any) in d.iter() {
        let k: String = k_any.extract()?;
        let arr: PyReadonlyArray1<i64> = v_any.extract()?;
        out.insert(k, arr.as_array().iter().copied().collect());
    }
    Ok(out)
}

fn extract_i32_map<'py>(d: &Bound<'py, PyDict>) -> PyResult<BTreeMap<String, Vec<i32>>> {
    let mut out = BTreeMap::new();
    for (k_any, v_any) in d.iter() {
        let k: String = k_any.extract()?;
        let arr: PyReadonlyArray1<i32> = v_any.extract()?;
        out.insert(k, arr.as_array().iter().copied().collect());
    }
    Ok(out)
}

fn extract_bool_map<'py>(d: &Bound<'py, PyDict>) -> PyResult<BTreeMap<String, Vec<u8>>> {
    let mut out = BTreeMap::new();
    for (k_any, v_any) in d.iter() {
        let k: String = k_any.extract()?;
        let arr: PyReadonlyArray1<bool> = v_any.extract()?;
        out.insert(k, arr.as_array().iter().map(|&b| u8::from(b)).collect());
    }
    Ok(out)
}

fn a1_res_to_dict<'py>(py: Python<'py>, r: &corduroy_core::A1ScanResult) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("n_a1_pairs", r.n_a1_pairs)?;
    d.set_item("n_events_unmatchable", r.n_events_unmatchable)?;
    d.set_item("n_clusters", r.n_clusters)?;
    d.set_item("cluster_unit", &r.cluster_unit)?;
    d.set_item("mask_M_bp", r.mask_m_bp)?;
    d.set_item("is_half_int_center", r.is_half_int_center)?;
    d.set_item("k_twins_requested", r.k_twins_requested)?;
    d.set_item("K_eff_mean", round_n(r.k_eff_mean, 3))?;
    d.set_item("K_eff_median", round_n(r.k_eff_median, 2))?;
    d.set_item("frac_full_K", round_n(r.frac_full_k, 4))?;
    d.set_item("control_band_bp", r.control_band_bp.map(|b| vec![b[0], b[1]]))?;
    d.set_item("band_fallback_triggered", r.band_fallback_triggered)?;
    d.set_item("n_perm", r.n_perm)?;
    d.set_item("n_boot", r.n_boot)?;
    if let Some(ref w) = r.warning {
        d.set_item("warning", w)?;
    }
    if let Some(ref ww) = r.ww_ss {
        d.set_item("WW-SS", channel_stats_to_dict(py, ww, r.n_perm)?)?;
    }
    if let Some(ref r12) = r.rank12 {
        d.set_item("rank12", channel_stats_to_dict(py, r12, r.n_perm)?)?;
    }
    Ok(d)
}

#[pyfunction]
#[pyo3(signature = (
    seqs,
    events_by_c,
    win_ok,
    mask_radius = 5,
    is_half = false,
    thin_bp = 200,
    max_events = None,
    k_twins = 8,
    d_min = 200,
    d_max = 500,
    band_fallback = true,
    d_max_fallback = 1500,
    keff_fallback_thresh = 4.0,
    groups_by_c = None,
    controls_by_c = None,
    naked_events_by_c = None,
    n_perm = 1000,
    n_boot = 1000,
    seed = 42,
))]
#[allow(clippy::too_many_arguments)]
fn run_mapfree_scan_rs<'py>(
    py: Python<'py>,
    seqs: &Bound<'py, PyDict>,
    events_by_c: &Bound<'py, PyDict>,
    win_ok: &Bound<'py, PyDict>,
    mask_radius: i32,
    is_half: bool,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    band_fallback: bool,
    d_max_fallback: i64,
    keff_fallback_thresh: f64,
    groups_by_c: Option<&Bound<'py, PyDict>>,
    controls_by_c: Option<&Bound<'py, PyDict>>,
    naked_events_by_c: Option<&Bound<'py, PyDict>>,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> PyResult<Bound<'py, PyDict>> {
    if k_twins < 1 {
        return Err(PyValueError::new_err("k_twins must be >= 1"));
    }
    if d_min < 1 || d_max < d_min {
        return Err(PyValueError::new_err("invalid control band"));
    }
    if !load_mouse_templates().contains_key(&mask_radius) {
        return Err(PyValueError::new_err(format!("Unsupported mask_radius={mask_radius}")));
    }
    let seqb_map = extract_seqb_map(seqs)?;
    let ev_map = extract_i64_map(events_by_c)?;
    let wok_map = extract_bool_map(win_ok)?;
    let grp_map = groups_by_c.map(extract_i32_map).transpose()?;
    let ctrl_map = controls_by_c.map(extract_i64_map).transpose()?;
    let nak_map = naked_events_by_c.map(extract_i64_map).transpose()?;

    for (c, seq) in &seqb_map {
        if let Some(w) = wok_map.get(c) {
            if w.len() != seq.len() {
                return Err(PyValueError::new_err(format!(
                    "win_ok[{c}] length ({}) != seqs[{c}] length ({})",
                    w.len(),
                    seq.len()
                )));
            }
        }
    }
    if let Some(ref gm) = grp_map {
        for (c, evs) in &ev_map {
            if let Some(gs) = gm.get(c) {
                if gs.len() != evs.len() {
                    return Err(PyValueError::new_err(format!(
                        "groups_by_c[{c}] length ({}) != events_by_c[{c}] length ({})",
                        gs.len(),
                        evs.len()
                    )));
                }
            }
        }
    }

    let cfg = ScanConfig {
        mask_radius,
        is_half,
        thin_bp,
        max_events,
        k_twins,
        d_min,
        d_max,
        band_fallback,
        d_max_fallback,
        keff_fallback_thresh,
        n_perm,
        n_boot,
        seed,
    };

    let full = py.allow_threads(|| {
        run_mapfree_scan_core(
            &seqb_map,
            true,
            &ev_map,
            &wok_map,
            grp_map.as_ref(),
            ctrl_map.as_ref(),
            nak_map.as_ref(),
            &cfg,
        )
    });

    let out = PyDict::new(py);
    out.set_item("mode", "mapfree_A1_scan")?;
    out.set_item("engine", "corduroy-rust-v1.1.0")?;
    out.set_item(
        "template",
        format!(
            "Bundled mouse ESC H4S47C chemical Kirchhoff rank-12 & WW-SS (M={mask_radius} bp; zero target-species map used)"
        ),
    )?;

    let qc = PyDict::new(py);
    qc.set_item("n_input", full.event_qc.n_input)?;
    qc.set_item("n_valid_whole147bp", full.event_qc.n_valid_whole147bp)?;
    qc.set_item("n_thinned", full.event_qc.n_thinned)?;
    out.set_item("event_qc", qc)?;
    out.set_item("A1", a1_res_to_dict(py, &full.a1)?)?;

    if let (Some(ref nqc), Some(ref na1)) = (full.naked_event_qc, full.naked_a1) {
        let qd = PyDict::new(py);
        qd.set_item("n_input", nqc.n_input)?;
        qd.set_item("n_valid_whole147bp", nqc.n_valid_whole147bp)?;
        qd.set_item("n_thinned", nqc.n_thinned)?;
        out.set_item("naked_event_qc", qd)?;
        out.set_item("naked_A1", a1_res_to_dict(py, na1)?)?;
        if let Some(ref sw) = full.paired_cell_vs_naked_a1 {
            out.set_item("paired_cell_vs_naked_A1", swap_to_dict(py, sw, n_perm)?)?;
        } else {
            let swd = PyDict::new(py);
            swd.set_item("warning", "Too few clusters for paired swap test.")?;
            out.set_item("paired_cell_vs_naked_A1", swd)?;
        }
    }
    Ok(out)
}

#[pyfunction]
fn expand_win147_to_win501_rs<'py>(
    py: Python<'py>,
    win147: PyReadonlyArray1<'py, bool>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let sl: Vec<u8> = win147.as_array().iter().map(|&b| u8::from(b)).collect();
    let res = py.allow_threads(|| expand_win147_to_win501(&sl));
    let out: Vec<bool> = res.into_iter().map(|v| v != 0).collect();
    Ok(PyArray1::from_vec(py, out))
}

#[pyfunction]
#[pyo3(signature = (
    seqs,
    events_by_c,
    win501_ok,
    strands_by_c = None,
    template_json = None,
    mask_radius = 6,
    thin_bp = 200,
    max_events = None,
    k_twins = 8,
    d_min = 600,
    d_max = 2000,
    use_twins = true,
    n_perm = 1000,
    n_boot = 1000,
    seed = 42,
))]
#[allow(clippy::too_many_arguments)]
fn run_translational_scan_json_rs<'py>(
    py: Python<'py>,
    seqs: &Bound<'py, PyDict>,
    events_by_c: &Bound<'py, PyDict>,
    win501_ok: &Bound<'py, PyDict>,
    strands_by_c: Option<&Bound<'py, PyDict>>,
    template_json: Option<&str>,
    mask_radius: i32,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    use_twins: bool,
    n_perm: usize,
    n_boot: usize,
    seed: u64,
) -> PyResult<String> {
    if k_twins < 1 {
        return Err(PyValueError::new_err("k_twins must be >= 1"));
    }
    if d_min < 1 || d_max < d_min {
        return Err(PyValueError::new_err("invalid control band"));
    }
    let seqb_map = extract_seqb_map(seqs)?;
    let ev_map = extract_i64_map(events_by_c)?;
    let wok_map = extract_bool_map(win501_ok)?;
    for (c, s) in &seqb_map {
        let w = wok_map
            .get(c)
            .ok_or_else(|| PyValueError::new_err(format!("win501_ok missing chromosome '{c}'")))?;
        if w.len() != s.len() {
            return Err(PyValueError::new_err(format!(
                "win501_ok length ({}) != seq length ({}) for '{c}'",
                w.len(),
                s.len()
            )));
        }
    }
    let str_map: Option<BTreeMap<String, Vec<i8>>> = if let Some(sd) = strands_by_c {
        let mut m = BTreeMap::new();
        for (k_any, v_any) in sd.iter() {
            let k: String = k_any.extract()?;
            let arr: PyReadonlyArray1<i8> = v_any.extract()?;
            if let Some(ev) = ev_map.get(&k) {
                if arr.len() != ev.len() {
                    return Err(PyValueError::new_err(format!(
                        "strands_by_c length != events length for '{k}'"
                    )));
                }
            }
            m.insert(k, arr.as_array().iter().copied().collect());
        }
        Some(m)
    } else {
        None
    };

    let tmpl_parsed: Option<TranslationalTemplate> = match template_json {
        Some(js) => Some(
            serde_json::from_str(js)
                .map_err(|e| PyValueError::new_err(format!("invalid template_json: {e}")))?,
        ),
        None => None,
    };

    let cfg = TranslationalConfig {
        mask_radius,
        thin_bp,
        max_events,
        k_twins,
        d_min,
        d_max,
        use_twins,
        n_perm,
        n_boot,
        seed,
    };

    let res = py.allow_threads(|| {
        run_translational_scan_core(
            &seqb_map,
            true,
            &ev_map,
            str_map.as_ref(),
            &wok_map,
            tmpl_parsed.as_ref(),
            &cfg,
        )
    });
    serde_json::to_string(&res).map_err(|e| PyValueError::new_err(format!("json encode err: {e}")))
}

#[pyclass(name = "TranslationalIndex")]
struct PyTranslationalIndex {
    corpus: TranslationalCorpus,
}

#[pymethods]
impl PyTranslationalIndex {
    #[new]
    fn new<'py>(
        py: Python<'py>,
        seqs: &Bound<'py, PyDict>,
        win501_ok: &Bound<'py, PyDict>,
    ) -> PyResult<Self> {
        let seqb_map = extract_seqb_map(seqs)?;
        let wok_map = extract_bool_map(win501_ok)?;
        for (c, s) in &seqb_map {
            let w = wok_map
                .get(c)
                .ok_or_else(|| PyValueError::new_err(format!("win501_ok missing chromosome '{c}'")))?;
            if w.len() != s.len() {
                return Err(PyValueError::new_err(format!(
                    "win501_ok length ({}) != seq length ({}) for '{c}'",
                    w.len(),
                    s.len()
                )));
            }
        }
        let corpus = py.allow_threads(|| TranslationalCorpus::new(&seqb_map, true, &wok_map));
        Ok(Self { corpus })
    }

    #[pyo3(signature = (
        events_by_c,
        strands_by_c = None,
        template_json = None,
        mask_radius = 6,
        thin_bp = 200,
        max_events = None,
        k_twins = 8,
        d_min = 600,
        d_max = 2000,
        use_twins = true,
        n_perm = 1000,
        n_boot = 1000,
        seed = 42,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn scan_json<'py>(
        &self,
        py: Python<'py>,
        events_by_c: &Bound<'py, PyDict>,
        strands_by_c: Option<&Bound<'py, PyDict>>,
        template_json: Option<&str>,
        mask_radius: i32,
        thin_bp: i64,
        max_events: Option<usize>,
        k_twins: usize,
        d_min: i64,
        d_max: i64,
        use_twins: bool,
        n_perm: usize,
        n_boot: usize,
        seed: u64,
    ) -> PyResult<String> {
        if k_twins < 1 {
            return Err(PyValueError::new_err("k_twins must be >= 1"));
        }
        if d_min < 1 || d_max < d_min {
            return Err(PyValueError::new_err("invalid control band"));
        }
        let ev_map = extract_i64_map(events_by_c)?;
        let str_map: Option<BTreeMap<String, Vec<i8>>> = if let Some(sd) = strands_by_c {
            let mut m = BTreeMap::new();
            for (k_any, v_any) in sd.iter() {
                let k: String = k_any.extract()?;
                let arr: PyReadonlyArray1<i8> = v_any.extract()?;
                if let Some(ev) = ev_map.get(&k) {
                    if arr.len() != ev.len() {
                        return Err(PyValueError::new_err(format!(
                            "strands_by_c length != events length for '{k}'"
                        )));
                    }
                }
                m.insert(k, arr.as_array().iter().copied().collect());
            }
            Some(m)
        } else {
            None
        };
        let tmpl_parsed: Option<TranslationalTemplate> = match template_json {
            Some(js) => Some(
                serde_json::from_str(js)
                    .map_err(|e| PyValueError::new_err(format!("invalid template_json: {e}")))?,
            ),
            None => None,
        };
        let cfg = TranslationalConfig {
            mask_radius,
            thin_bp,
            max_events,
            k_twins,
            d_min,
            d_max,
            use_twins,
            n_perm,
            n_boot,
            seed,
        };
        let res = py.allow_threads(|| self.corpus.scan(&ev_map, str_map.as_ref(), tmpl_parsed.as_ref(), &cfg));
        serde_json::to_string(&res).map_err(|e| PyValueError::new_err(format!("json encode err: {e}")))
    }

    #[pyo3(signature = (
        events_by_c,
        strands_by_c = None,
        groups_by_c = None,
        mask_radius = 6,
        thin_bp = 200,
        max_events = None,
        k_twins = 8,
        d_min = 600,
        d_max = 2000,
        n_perm = 300,
        n_perm_spatial = 300,
        seed = 42,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn decompose_json<'py>(
        &self,
        py: Python<'py>,
        events_by_c: &Bound<'py, PyDict>,
        strands_by_c: Option<&Bound<'py, PyDict>>,
        groups_by_c: Option<&Bound<'py, PyDict>>,
        mask_radius: i32,
        thin_bp: i64,
        max_events: Option<usize>,
        k_twins: usize,
        d_min: i64,
        d_max: i64,
        n_perm: usize,
        n_perm_spatial: usize,
        seed: u64,
    ) -> PyResult<String> {
        if k_twins < 1 {
            return Err(PyValueError::new_err("k_twins must be >= 1"));
        }
        if d_min < 1 || d_max < d_min {
            return Err(PyValueError::new_err("invalid control band"));
        }
        let ev_map = extract_i64_map(events_by_c)?;
        let str_map: Option<BTreeMap<String, Vec<i8>>> = if let Some(sd) = strands_by_c {
            let mut m = BTreeMap::new();
            for (k_any, v_any) in sd.iter() {
                let k: String = k_any.extract()?;
                let arr: PyReadonlyArray1<i8> = v_any.extract()?;
                if let Some(ev) = ev_map.get(&k) {
                    if arr.len() != ev.len() {
                        return Err(PyValueError::new_err(format!(
                            "strands_by_c length != events length for '{k}'"
                        )));
                    }
                }
                m.insert(k, arr.as_array().iter().copied().collect());
            }
            Some(m)
        } else {
            None
        };
        let grp_map: Option<BTreeMap<String, Vec<i32>>> = if let Some(gd) = groups_by_c {
            let mut m = BTreeMap::new();
            for (k_any, v_any) in gd.iter() {
                let k: String = k_any.extract()?;
                let arr: PyReadonlyArray1<i32> = v_any.extract()?;
                if let Some(ev) = ev_map.get(&k) {
                    if arr.len() != ev.len() {
                        return Err(PyValueError::new_err(format!(
                            "groups_by_c length != events length for '{k}'"
                        )));
                    }
                }
                m.insert(k, arr.as_array().iter().copied().collect());
            }
            Some(m)
        } else {
            None
        };
        let cfg = DecompositionConfig {
            mask_radius,
            thin_bp,
            max_events,
            k_twins,
            d_min,
            d_max,
            n_perm,
            n_perm_spatial,
            seed,
        };
        let res = py.allow_threads(|| {
            run_structural_decomposition_core(
                &self.corpus,
                &ev_map,
                str_map.as_ref(),
                grp_map.as_ref(),
                &cfg,
            )
        });
        serde_json::to_string(&res).map_err(|e| PyValueError::new_err(format!("json encode err: {e}")))
    }
}

#[pyfunction]
#[pyo3(signature = (
    seqs,
    events_by_c,
    win501_ok,
    strands_by_c = None,
    groups_by_c = None,
    mask_radius = 6,
    thin_bp = 200,
    max_events = None,
    k_twins = 8,
    d_min = 600,
    d_max = 2000,
    n_perm = 300,
    n_perm_spatial = 300,
    seed = 42,
))]
#[allow(clippy::too_many_arguments)]
fn run_structural_decomposition_json_rs<'py>(
    py: Python<'py>,
    seqs: &Bound<'py, PyDict>,
    events_by_c: &Bound<'py, PyDict>,
    win501_ok: &Bound<'py, PyDict>,
    strands_by_c: Option<&Bound<'py, PyDict>>,
    groups_by_c: Option<&Bound<'py, PyDict>>,
    mask_radius: i32,
    thin_bp: i64,
    max_events: Option<usize>,
    k_twins: usize,
    d_min: i64,
    d_max: i64,
    n_perm: usize,
    n_perm_spatial: usize,
    seed: u64,
) -> PyResult<String> {
    let idx = PyTranslationalIndex::new(py, seqs, win501_ok)?;
    idx.decompose_json(
        py,
        events_by_c,
        strands_by_c,
        groups_by_c,
        mask_radius,
        thin_bp,
        max_events,
        k_twins,
        d_min,
        d_max,
        n_perm,
        n_perm_spatial,
        seed,
    )
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyTranslationalIndex>()?;
    m.add_function(wrap_pyfunction!(dpss0_rs, m)?)?;
    m.add_function(wrap_pyfunction!(build_masked_gls_matrix_rs, m)?)?;
    m.add_function(wrap_pyfunction!(proj_gls_batch_rs, m)?)?;
    m.add_function(wrap_pyfunction!(greedy_thin_rs, m)?)?;
    m.add_function(wrap_pyfunction!(match_local_ktwins_rs, m)?)?;
    m.add_function(wrap_pyfunction!(run_a1_from_matched_rs, m)?)?;
    m.add_function(wrap_pyfunction!(compare_paired_a1_rs, m)?)?;
    m.add_function(wrap_pyfunction!(run_mapfree_scan_rs, m)?)?;
    m.add_function(wrap_pyfunction!(expand_win147_to_win501_rs, m)?)?;
    m.add_function(wrap_pyfunction!(run_translational_scan_json_rs, m)?)?;
    m.add_function(wrap_pyfunction!(run_structural_decomposition_json_rs, m)?)?;
    Ok(())
}
