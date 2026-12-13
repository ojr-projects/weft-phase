use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use std::collections::BTreeMap;

pub fn crc32_ieee(bytes: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFFu32;
    for &b in bytes {
        crc ^= b as u32;
        for _ in 0..8 {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (0xEDB8_8320 & mask);
        }
    }
    !crc
}

pub fn greedy_thin_positions(positions: &[i64], min_dist: i64, seed: u64) -> Vec<i64> {
    if positions.is_empty() {
        return Vec::new();
    }
    let mut pos = positions.to_vec();
    pos.sort_unstable();
    pos.dedup();
    if pos.len() <= 1 || min_dist <= 0 {
        return pos;
    }

    let n = pos.len();
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let j = rng.gen_range(0..=i);
        order.swap(i, j);
    }

    let mut used = vec![false; n];
    let mut kept = Vec::new();
    for idx in order {
        if used[idx] {
            continue;
        }
        let p = pos[idx];
        kept.push(p);
        let lo = pos.partition_point(|&v| v < p.saturating_sub(min_dist).saturating_add(1));
        let hi = pos.partition_point(|&v| v < p.saturating_add(min_dist));
        for u in &mut used[lo..hi] {
            *u = true;
        }
    }
    kept.sort_unstable();
    kept
}

pub fn filter_and_thin_chroms(
    events_by_c: &BTreeMap<String, Vec<i64>>,
    win_ok: &BTreeMap<String, Vec<u8>>,
    groups_by_c: Option<&BTreeMap<String, Vec<i32>>>,
    thin_bp: i64,
    is_half: bool,
    seed: u64,
) -> (
    BTreeMap<String, Vec<i64>>,
    Option<BTreeMap<String, Vec<i32>>>,
    usize,
    usize,
    usize,
) {
    let mut out_p = BTreeMap::new();
    let mut out_g = groups_by_c.map(|_| BTreeMap::new());
    let mut n_in = 0usize;
    let mut n_valid = 0usize;
    let mut n_thin = 0usize;

    for (c, w) in win_ok {
        let raw = events_by_c.get(c).map(|v| v.as_slice()).unwrap_or(&[]);
        n_in += raw.len();
        if raw.is_empty() {
            out_p.insert(c.clone(), Vec::new());
            if let Some(ref mut og) = out_g {
                og.insert(c.clone(), Vec::new());
            }
            continue;
        }
        let l = w.len() as i64;
        let hi_lim = if is_half { l - 80 } else { l - 76 };
        let grp_raw = groups_by_c.and_then(|g| g.get(c)).map(|v| v.as_slice());

        let mut p_ok = Vec::new();
        let mut g_ok = Vec::new();
        for (i, &pv) in raw.iter().enumerate() {
            if pv >= 80 && pv < hi_lim {
                let idx = pv as usize;
                let ok = if is_half {
                    w[idx] != 0 && w[idx + 1] != 0
                } else {
                    w[idx] != 0
                };
                if ok {
                    p_ok.push(pv);
                    if let Some(gr) = grp_raw {
                        g_ok.push(gr[i]);
                    }
                }
            }
        }
        n_valid += p_ok.len();
        if p_ok.is_empty() {
            out_p.insert(c.clone(), Vec::new());
            if let Some(ref mut og) = out_g {
                og.insert(c.clone(), Vec::new());
            }
            continue;
        }

        if let Some(ref mut og) = out_g {
            if let Some(gr) = grp_raw {
                assert_eq!(gr.len(), raw.len(), "groups_by_c[{c}] length mismatch");
                let mut by_g: BTreeMap<i32, Vec<i64>> = BTreeMap::new();
                for (&pv, &gv) in p_ok.iter().zip(g_ok.iter()) {
                    by_g.entry(gv).or_default().push(pv);
                }
                let mut pairs: Vec<(i64, i32)> = Vec::new();
                for (gv, p_list) in by_g {
                    let pt = greedy_thin_positions(&p_list, thin_bp, seed.wrapping_add(gv as u64));
                    for pv in pt {
                        pairs.push((pv, gv));
                    }
                }
                pairs.sort_by_key(|&(pv, _)| pv);
                n_thin += pairs.len();
                out_p.insert(c.clone(), pairs.iter().map(|&(p, _)| p).collect());
                og.insert(c.clone(), pairs.iter().map(|&(_, g)| g).collect());
            } else {
                let crc = (crc32_ieee(c.as_bytes()) % 10_000) as u64;
                let pt = greedy_thin_positions(&p_ok, thin_bp, seed.wrapping_add(crc));
                n_thin += pt.len();
                og.insert(c.clone(), vec![0i32; pt.len()]);
                out_p.insert(c.clone(), pt);
            }
        } else {
            let crc = (crc32_ieee(c.as_bytes()) % 10_000) as u64;
            let pt = greedy_thin_positions(&p_ok, thin_bp, seed.wrapping_add(crc));
            n_thin += pt.len();
            out_p.insert(c.clone(), pt);
        }
    }

    (out_p, out_g, n_in, n_valid, n_thin)
}

#[derive(Debug, Clone)]
pub struct MatchedTwins {
    pub kept_pos: Vec<i64>,
    pub kept_indices: Vec<usize>,
    pub flat_twins: Vec<i64>,
    pub lens: Vec<u32>,
    pub n_unmatchable: usize,
}

#[derive(Debug, Clone)]
pub struct LocalKmerIndex {
    pub is_half: bool,
    pub k_mer: usize,
    pub hi_lim: usize,
    pub codes: Vec<i16>,
    pub offsets: Vec<usize>,
    pub sorted_pos: Vec<u32>,
}

impl LocalKmerIndex {
    /// Linear-time O(L) bucket index of all valid `is_half` (2-mer `[p, p+1]`) or integer (3-mer `[p-1, p, p+1]`) positions.
    pub fn build(seq_b: &[u8], win_ok: &[u8], is_half: bool) -> Self {
        let l = seq_b.len();
        assert_eq!(win_ok.len(), l, "seq_b and win_ok length mismatch");
        assert!(l <= u32::MAX as usize, "sequence length exceeds u32::MAX");
        let k_mer = if is_half { 2 } else { 3 };
        let n_codes = 1usize << (2 * k_mer);
        let hi_lim = if is_half {
            l.saturating_sub(80)
        } else {
            l.saturating_sub(76)
        };
        let mut codes = vec![-1_i16; l];
        let mut counts = vec![0usize; n_codes];

        if hi_lim > 80 {
            for p in 80..hi_lim {
                let valid = if is_half {
                    win_ok[p] != 0 && win_ok[p + 1] != 0
                } else {
                    win_ok[p] != 0
                };
                if !valid {
                    continue;
                }
                let code = if is_half {
                    let b0 = seq_b[p];
                    let b1 = seq_b[p + 1];
                    if b0 < 4 && b1 < 4 {
                        ((b0 as i16) << 2) | (b1 as i16)
                    } else {
                        -1
                    }
                } else {
                    let b0 = seq_b[p - 1];
                    let b1 = seq_b[p];
                    let b2 = seq_b[p + 1];
                    if b0 < 4 && b1 < 4 && b2 < 4 {
                        ((b0 as i16) << 4) | ((b1 as i16) << 2) | (b2 as i16)
                    } else {
                        -1
                    }
                };
                if code >= 0 {
                    codes[p] = code;
                    counts[code as usize] += 1;
                }
            }
        }

        let mut offsets = vec![0usize; n_codes + 1];
        for c in 0..n_codes {
            offsets[c + 1] = offsets[c] + counts[c];
        }
        let total = offsets[n_codes];
        let mut sorted_pos = vec![0u32; total];
        let mut write_ptr = offsets[..n_codes].to_vec();
        if hi_lim > 80 {
            for p in 80..hi_lim {
                let c = codes[p];
                if c >= 0 {
                    let ci = c as usize;
                    sorted_pos[write_ptr[ci]] = p as u32;
                    write_ptr[ci] += 1;
                }
            }
        }

        Self {
            is_half,
            k_mer,
            hi_lim,
            codes,
            offsets,
            sorted_pos,
        }
    }

    pub fn sample_k_twins(
        &self,
        positions: &[i64],
        k_twins: usize,
        d_min: i64,
        d_max: i64,
        seed: u64,
    ) -> MatchedTwins {
        assert!(k_twins >= 1, "k_twins must be >= 1");
        assert!(d_min >= 1 && d_max >= d_min, "invalid control band");
        let per_event: Vec<Option<(usize, i64, Vec<i64>)>> = positions
            .par_iter()
            .enumerate()
            .map(|(ev_i, &p)| {
                if p < 80 || (p as usize) >= self.hi_lim {
                    return None;
                }
                let code = self.codes[p as usize];
                if code < 0 {
                    return None;
                }
                let bucket = &self.sorted_pos[self.offsets[code as usize]..self.offsets[code as usize + 1]];
                let l_start = p.saturating_sub(d_max);
                let l_end = p.saturating_sub(d_min);
                let (l_lo, l_hi) = if l_end >= 80 && l_end >= l_start {
                    let lo = bucket.partition_point(|&v| (v as i64) < l_start);
                    let hi = bucket.partition_point(|&v| (v as i64) <= l_end);
                    (lo, hi.max(lo))
                } else {
                    (0, 0)
                };

                let r_start = p.saturating_add(d_min);
                let r_end = p.saturating_add(d_max);
                let (r_lo, r_hi) = if r_end >= r_start {
                    let lo = bucket.partition_point(|&v| (v as i64) < r_start);
                    let hi = bucket.partition_point(|&v| (v as i64) <= r_end);
                    (lo, hi.max(lo))
                } else {
                    (0, 0)
                };

                let nl = l_hi - l_lo;
                let nr = r_hi - r_lo;
                let nt = nl + nr;
                if nt == 0 {
                    return None;
                }

                let m = nt.min(k_twins);
                let mut twins = Vec::with_capacity(m);
                if nt <= k_twins {
                    for &v in &bucket[l_lo..l_hi] {
                        twins.push(v as i64);
                    }
                    for &v in &bucket[r_lo..r_hi] {
                        twins.push(v as i64);
                    }
                } else {
                    let mut rng = ChaCha8Rng::seed_from_u64(
                        seed ^ (ev_i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15),
                    );
                    let mut chosen: Vec<usize> = Vec::with_capacity(m);
                    if m <= 32 {
                        while chosen.len() < m {
                            let idx = rng.gen_range(0..nt);
                            if !chosen.contains(&idx) {
                                chosen.push(idx);
                            }
                        }
                    } else {
                        let mut pool: Vec<usize> = (0..nt).collect();
                        for i in 0..m {
                            let j = rng.gen_range(i..nt);
                            pool.swap(i, j);
                            chosen.push(pool[i]);
                        }
                    }
                    for pick in chosen {
                        let tw = if pick < nl {
                            bucket[l_lo + pick]
                        } else {
                            bucket[r_lo + (pick - nl)]
                        };
                        twins.push(tw as i64);
                    }
                }
                Some((ev_i, p, twins))
            })
            .collect();

        let n_unmatchable = per_event.iter().filter(|x| x.is_none()).count();
        let mut kept_pos = Vec::with_capacity(positions.len() - n_unmatchable);
        let mut kept_indices = Vec::with_capacity(positions.len() - n_unmatchable);
        let mut lens = Vec::with_capacity(positions.len() - n_unmatchable);
        let mut flat_twins = Vec::with_capacity((positions.len() - n_unmatchable) * k_twins.min(8));

        for item in per_event.into_iter().flatten() {
            let (idx, p, tws) = item;
            kept_indices.push(idx);
            kept_pos.push(p);
            lens.push(tws.len() as u32);
            flat_twins.extend_from_slice(&tws);
        }

        MatchedTwins {
            kept_pos,
            kept_indices,
            flat_twins,
            lens,
            n_unmatchable,
        }
    }
}
