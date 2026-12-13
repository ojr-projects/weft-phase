use std::sync::OnceLock;

pub const N_ON: usize = 13;
pub const F0: f64 = 1.0 / 10.3;
pub const F0_IDX: usize = 6;

fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    if num == 0 {
        return Vec::new();
    }
    if num == 1 {
        return vec![start];
    }
    let step = (stop - start) / ((num - 1) as f64);
    (0..num).map(|i| start + (i as f64) * step).collect()
}

pub fn on_freqs() -> &'static [f64] {
    static V: OnceLock<Vec<f64>> = OnceLock::new();
    V.get_or_init(|| linspace(1.0 / 10.6, 1.0 / 10.0, 13))
}

pub fn sb_freqs() -> &'static [f64] {
    static V: OnceLock<Vec<f64>> = OnceLock::new();
    V.get_or_init(|| {
        let mut out = linspace(1.0 / 9.0, 1.0 / 7.5, 25);
        out.extend(linspace(1.0 / 13.5, 1.0 / 11.5, 25));
        out
    })
}

pub fn all_freqs() -> &'static [f64] {
    static V: OnceLock<Vec<f64>> = OnceLock::new();
    V.get_or_init(|| {
        let mut out = on_freqs().to_vec();
        out.extend_from_slice(sb_freqs());
        out
    })
}

pub const fn f0() -> f64 {
    F0
}

pub fn f0_idx() -> usize {
    let freqs = on_freqs();
    let mut best_i = 0;
    let mut best_d = f64::INFINITY;
    for (i, &f) in freqs.iter().enumerate() {
        let d = (f - F0).abs();
        if d < best_d {
            best_d = d;
            best_i = i;
        }
    }
    best_i
}

pub fn t_base_147() -> &'static [f64] {
    static V: OnceLock<Vec<f64>> = OnceLock::new();
    V.get_or_init(|| (-73..=73).map(|x| x as f64).collect())
}

pub fn t_step_146() -> &'static [f64] {
    static V: OnceLock<Vec<f64>> = OnceLock::new();
    V.get_or_init(|| (0..146).map(|i| -72.5 + (i as f64)).collect())
}

pub fn t_step_147_half() -> &'static [f64] {
    t_base_147()
}

pub const fn build_base_lut() -> [u8; 256] {
    let mut lut = [4u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
}

pub fn base_lut() -> &'static [u8; 256] {
    static LUT: [u8; 256] = build_base_lut();
    &LUT
}

pub fn encode_ascii(seq: &[u8]) -> Vec<u8> {
    let lut = base_lut();
    seq.iter().map(|&b| lut[b as usize]).collect()
}
