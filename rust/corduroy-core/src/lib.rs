pub mod constants;
pub mod decompose;
pub mod dsp;
pub mod inference;
pub mod matching;
pub mod scan;
pub mod templates;
pub mod translational;

pub use constants::{
    all_freqs, base_lut, encode_ascii, f0, f0_idx, on_freqs, sb_freqs, t_base_147, t_step_146,
    t_step_147_half, N_ON,
};
pub use dsp::{
    build_masked_gls_matrix, circular_phase_ci_deg, dpss0, narrowband_metrics, phase_sign,
    proj_gls_batch_flat, proj_gls_batch_windows, wrap_deg, MaskedGlsMatrix, Taper,
};
pub use inference::{
    aggregate_macroblocks_from_matched, compare_paired_a1, summarize_a1_from_clusters,
    A1ChannelStats, ClusterSums, PairedSwapStats, SingleChannelClusters,
};
pub use matching::{
    crc32_ieee, filter_and_thin_chroms, greedy_thin_positions, LocalKmerIndex, MatchedTwins,
};
pub use scan::{run_mapfree_scan_core, A1ScanResult, FullScanOutput, ScanConfig};
pub use templates::{load_mouse_templates, MouseTemplate};
pub use translational::{
    expand_win147_to_win501, run_translational_scan_core, TranslationalConfig,
    TranslationalCorpus, TranslationalScanResult, TranslationalTemplate,
};
pub use decompose::{
    run_structural_decomposition_core, DecompositionConfig, DecompositionResult,
};
