use num_complex::Complex64;
use serde::Deserialize;
use std::collections::HashMap;
use std::sync::OnceLock;

const TEMPLATES_JSON: &str = include_str!("../../../weft_phase/data/mouse_esc_templates_v1.json");

#[derive(Debug, Clone)]
pub struct MouseTemplate {
    pub mask_m_bp: f64,
    pub phi_dyad_ww_deg: f64,
    pub lambda_ww: f64,
    pub lambda_12: f64,
    pub fisher_gain_12_vs_ww: f64,
    pub w12: [Complex64; 16],
    pub w_ww: [Complex64; 16],
    pub w12_conj: [Complex64; 16],
    pub w_ww_conj: [Complex64; 16],
}

#[derive(Deserialize)]
struct RawTemplateFile {
    templates: HashMap<String, RawTemplateEntry>,
}

#[allow(non_snake_case)]
#[derive(Deserialize)]
struct RawTemplateEntry {
    mask_M_bp: f64,
    phi_dyad_ww_deg: f64,
    lambda_ww: f64,
    lambda_12: f64,
    fisher_gain_12_vs_ww: f64,
    w12_real: Vec<f64>,
    w12_imag: Vec<f64>,
    w_ww_real: Vec<f64>,
    w_ww_imag: Vec<f64>,
}

fn to_c16(re: &[f64], im: &[f64]) -> ([Complex64; 16], [Complex64; 16]) {
    let mut v = [Complex64::new(0.0, 0.0); 16];
    let mut vc = [Complex64::new(0.0, 0.0); 16];
    for i in 0..16 {
        let z = Complex64::new(re[i], im[i]);
        v[i] = z;
        vc[i] = z.conj();
    }
    (v, vc)
}

pub fn load_mouse_templates() -> &'static HashMap<i32, MouseTemplate> {
    static MAP: OnceLock<HashMap<i32, MouseTemplate>> = OnceLock::new();
    MAP.get_or_init(|| {
        let parsed: RawTemplateFile =
            serde_json::from_str(TEMPLATES_JSON).expect("invalid bundled mouse_esc_templates_v1.json");
        let mut out = HashMap::new();
        for entry in parsed.templates.values() {
            let m_int = entry.mask_M_bp.round() as i32;
            let (w12, w12_conj) = to_c16(&entry.w12_real, &entry.w12_imag);
            let (w_ww, w_ww_conj) = to_c16(&entry.w_ww_real, &entry.w_ww_imag);
            out.insert(
                m_int,
                MouseTemplate {
                    mask_m_bp: m_int as f64,
                    phi_dyad_ww_deg: entry.phi_dyad_ww_deg,
                    lambda_ww: entry.lambda_ww,
                    lambda_12: entry.lambda_12,
                    fisher_gain_12_vs_ww: entry.fisher_gain_12_vs_ww,
                    w12,
                    w_ww,
                    w12_conj,
                    w_ww_conj,
                },
            );
        }
        out
    })
}
