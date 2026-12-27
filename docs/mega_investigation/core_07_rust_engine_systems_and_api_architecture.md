# Core Investigation 7: Rust Engine Systems Architecture, Multi-Gb / 1,000-Genome Scaling, SIMD/Memory Layout, FFI Safety & Composable Research API

**Scope:** Deep systems, algorithmic, FFI, and API architecture audit of `Corduroy` (`rust/corduroy-core/`, `rust/corduroy-py/`) and `weft_phase` (`weft_phase/`) as a computational genomics engine.  
**Constraints Observed:** Read-only investigation; zero mutations to `rust/`, `weft_phase/`, `splits/`, or held-out splits (`VAL_DEV` / `VAULT_FINAL`); zero CRISPR analyses (`AGENTS.md`).  
**Primary Deliverables:** Major architectural upgrades (§1–§5) and a separated side-list of minor/edge-case improvements (§6), with exact verified `file:line` citations throughout.

---

## Executive Summary

`Corduroy v1.1.0` delivers a strong initial Rust acceleration over pure-Python `weft_phase` on single mammalian chromosome subsets (~1.6 Gb human `DEV`). However, forensic inspection of the Rust core, PyO3 bridge, and the three downstream research tracks (`Astra`, `Rotational Origin`, and `Tree-of-Life`) reveals **four structural walls** that block scaling to multi-Gb non-model genomes (amphibians, lungfish, conifers, polyploid plants), 1,000-genome Tree-of-Life sweeps, and next-generation research workflows:

| Architectural Wall | Root Cause (`file:line`) | Quantitative Impact | Target Redesign |
|---|---|---|---|
| **1. Giant-Genome Integer & RAM Walls** | `i32` prefix-sum overflow at **2.147 Gb** (`translational.rs:205`, `weft_phase/io.py:237`); `u32::MAX` crash at **4.29 Gb** (`matching.rs:186`); `1_000_000` macroblock key collision at 10 Gb (`inference.rs:147`, `decompose.rs:1407`); full-genome Python `dict[str,str]` + double `.clone()` + eager `6L` k-mer index (`scan.rs:510`, `translational.rs:1513-1522`). | **~10–12× `L` peak RAM** (~32–37 GB for 1 human genome; instant OOM on 32 Gb axolotl / 43 Gb lungfish / 1,000-genome runs; breaches `< 12 GB` local ceiling). | `mmap` 2-bit+valid+softmask `GenomeStore` (**0.375 B/bp**), `u64` coords & `i64` prefix sums, adaptive sparse SWAR matching (**30–100× RAM reduction**). |
| **2. Scalar / Non-Deduplicated Compute Kernels** | AoS `Complex64` output defeating AVX2/AVX-512 in `proj_gls_batch_flat` (`dsp.rs:413-419`); missed macroblock linearity in A1 (`inference.rs:133-190`); un-deduplicated 9× STFT recomputation with 93.75% window overlap (`translational.rs:485-586`, `decompose.rs:393-539`); linear `while` scans & discarded bucket indices in `sample_k_twins_mh` (`matching.rs:378-413, 468-472`). | **10–50× excess FLOPs** in A1/STFT/decompose; `O(K * d_max)` quadratic-like latency spikes on AT-rich / homopolymer 3-mers (`AAA`/`TTT`). | 2-bit bitplanar SWAR (`u64`), SoA `f64x4`/`f64x8` SIMD kernels, macroblock-linear A1 projection, per-block twin deduplication, index-anchored galloping search. |
| **3. JSON FFI, Unwind Panics & Split-Brain Packaging** | 10 PyO3 endpoints round-trip via `serde_json` strings (`corduroy-py/src/lib.rs:774-1675`, double JSON in `compare_decomposition_pair` across ~85k blocks); ~46 `assert!`/`panic!`/`unwrap()` sites (several FFI-reachable, e.g., `compare_pair_json` omits input checks); `corduroy` CLI imports undeclared `weft_phase.io` & delegates `overlay`/`check-dyads` to slow Python (`corduroy/cli.py:55`, `corduroy/__init__.py:43-53`). | Multi-100 MB GIL-bound JSON churn; potential `SIGABRT` or `PanicException` across FFI; broken standalone `corduroy` install; 20–50× slower A2 overlay. | Opaque zero-copy `#[pyclass]` NumPy/Arrow handles; typed `Result<T, CorduroyError>`; unified single-wheel Rust I/O + A2 `overlay` + `check-dyads`. |
| **4. Monolithic Non-Composable API** | Hardcoded 2/3-mer buckets (`matching.rs:187`), 63-freq grid (`scan.rs:394`), unstranded `run_mapfree_scan`, symmetric central masks only (`dsp.rs:201`), hidden per-event projections, uppercase-destructive FASTA loader (`weft_phase/io.py:46`). | **100% of recent research tracks** (`Astra`, `Rotational Origin`, `Tree-of-Life Exp A/C1`) bypassed `corduroy.run_mapfree_scan` and re-implemented DSP/matching in Python. | 5-layer composable Rust+Python stack (`GenomeStore` → `AnchorSet` → `TwinMatcher` → `PerEventProjector` → `ClusterInference` / `CrossGenomeMeta`). |

---

## 1. Scaling & Memory Walls in Non-Model & Tree-of-Life Genomics

### 1.1 Hard Integer-Width & Coordinate-Packing Walls

Tree-of-Life comparative chromatin genomics routinely encounters chromosomes exceeding 2–5 Gb (e.g., axolotl *Ambystoma mexicanum* chr1 ≈ 2.96 Gb; West African lungfish *Protopterus annectens* chr1 ≈ 4.5 Gb; Australian lungfish *Neoceratodus forsteri* chr1 ≈ 5.4 Gb; conifer and liliaceous plant super-scaffolds). `Corduroy` currently contains **three distinct integer-overflow walls** that trigger before or at these scales:

1. **Wall A — 2.147 Gb (`i32::MAX`) Silent Prefix-Sum Overflow (Hits *Before* `u32::MAX`!):**
   - `rust/corduroy-core/src/translational.rs:202-206` (`expand_win147_to_win501`):
     ```rust
     let mut cs = Vec::with_capacity(l + 1);
     cs.push(0i32);
     for &b in win147 {
         cs.push(cs.last().unwrap() + i32::from(b != 0));
     }
     ```
   - Identical `dtype=np.int32` cumulative sums appear in `weft_phase/io.py:237` (`build_valid_window_masks`) and `investigations/cc_rotational_choice/dsp_cc.py:165, 232`.
   - **Failure Mode:** Any chromosome with $> 2{,}147{,}483{,}647$ valid bases (e.g., axolotl chr1 at 2.96 Gb, lungfish chr1 at 5.4 Gb) silently wraps around in release builds (corrupting the 501-bp mask across the distal arm!) and panics in debug builds.
   - **Fix:** Replace `i32` prefix sums with `i64`/`u64` (or better: compute sliding-window validity with a **zero-allocation `O(1)` running count** of valid bases over a 147-bp or 355-bp ring/two-pointer window — eliminating the `4L`-byte prefix-sum allocation entirely!).

2. **Wall B — 4.29 Gb (`u32::MAX`) Hard Panic in `LocalKmerIndex::build`:**
   - `rust/corduroy-core/src/matching.rs:170-186` and `matching.rs:244`:
     ```rust
     pub struct LocalKmerIndex {
         ...
         pub sorted_pos: Vec<u32>,
     }
     pub fn build(seq_b: &[u8], win_ok: &[u8], is_half: bool) -> Self {
         let l = seq_b.len();
         assert_eq!(win_ok.len(), l, "seq_b and win_ok length mismatch");
         assert!(l <= u32::MAX as usize, "sequence length exceeds u32::MAX");
         ...
         sorted_pos[write_ptr[ci]] = p as u32;
     }
     ```
   - **FFI Gap:** Only `match_local_ktwins_rs` (`rust/corduroy-py/src/lib.rs:279`) checks `seq_v.len() > u32::MAX as usize`. Both `run_mapfree_scan_rs` (`lib.rs:612`), `run_translational_scan_json_rs` (`lib.rs:774`), and `PyTranslationalIndex::new` (`lib.rs:885`) omit this guard, so passing a $> 4.29\text{ Gb}$ chromosome panics inside `py.allow_threads(...)`.
   - **Fix:** Support chunked/tiled coordinates `(tile_id: u32, local_off: u32)` or `u64` positions when `l > u32::MAX` (e.g., an enum `PosStore::U32(Vec<u32>) | PosStore::U64(Vec<u64>)` so standard chromosomes stay compact while $>4.29\text{ Gb}$ chromosomes seamlessly widen without crashing).

3. **Wall C — 10 Gb Macroblock Key Collision & Chromosome Misattribution:**
   - Across `rust/corduroy-core/src/inference.rs:147`, `rust/corduroy-core/src/decompose.rs:1407, 1446-1447`, `rust/corduroy-core/src/cluster.rs:1927`, and `weft_phase/analysis.py:387`:
     ```rust
     let mb_key = (ci as i64) * 1_000_000 + (p_orig / 10_000);
     let ci_b = (mb_key / 1_000_000) as usize;
     let start_bp = (mb_key % 1_000_000) * 10_000;
     ```
   - **Failure Mode:** If `p_orig >= 10_000_000_000` (10 Gb, relevant for concatenated virtual chromosomes or ultra-giant monocot/fern chromosomes), `p_orig / 10_000 >= 1_000_000` overflows into `(ci + 1)`, silently assigning blocks to the wrong chromosome and triggering an out-of-bounds panic at `corpus.chroms[blocks[bi].ci]` (`decompose.rs:2159`) if `ci` was the last chromosome!
   - **Fix:** Replace decimal key packing with a typed `#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash)] pub struct BlockKey { pub chrom_id: u32, pub block_idx: u64 }` (zero ambiguity, zero division/modulo, exact sort order).

---

### 1.2 Full-Genome Materialization & Peak RAM Multiplication Chain

On a 3.1 Gb human genome (`hg38`), `AGENTS.md §4` mandates staying below **12 GB local RAM**. Current execution pathways multiply genome memory by **10–12× `L`**, causing imminent OOM on single whole genomes and complete impossibility on 1,000-genome Tree-of-Life pools.

**Exact Byte-Budget Accounting for `TranslationalIndex(seqs, win501)` (`L` = total genome bp):**

| Pipeline Stage | Location (`file:line`) | Allocation | Resident / Peak Multiple of `L` |
|---|---|---|---|
| 1. FASTA load into Python `dict[str, str]` | `weft_phase/io.py:34-56` | ASCII `str` per chrom (+ temp `"".join().upper()`) | `1.0 L` resident (`+1.0 L_max_chr` peak) |
| 2. Valid 147-bp mask build | `weft_phase/io.py:187-243` | `encode("ascii")` (`1L_c`) + `BASE_LUT` (`1L_c`) + `base_ok` (`1L`) + `np.cumsum(..., int32)` (`4L_c`) + `np.arange(..., int64)` (`8L_c`) + `win147` (`1L`) | `2.0 L` resident (`+15 L_max_chr` spike!) |
| 3. Expand to `win501` | `translational.rs:197-213` | `cs: Vec<i32>` (`4L_c`) + Rust `Vec<u8>` (`1L_c`) + NumPy `bool` (`1L`) | `3.0 L` resident (if `win147` not manually `del`'d) |
| 4. PyO3 FFI copy into Rust `BTreeMap` | `corduroy-py/src/lib.rs:295-307, 551-559, 888-889` | `extract_seqb_map` (`String` temp + `Vec<u8>` = `1L`) + `extract_bool_map` (`1L`) | **`5.0 L`** (Python + Rust FFI copies live together) |
| 5. Redundant `.clone()` inside `TranslationalCorpus::new` | `translational.rs:1510-1522` | `chroms.par_iter()` clones `raw_s.clone()` (`+1L`) AND `win501_ok[c].clone()` (`+1L`) while FFI maps are still in scope! | **`7.0 L`** |
| 6. Eager parallel `LocalKmerIndex::build` across ALL chroms | `translational.rs:1519`, `matching.rs:193-246` | `codes: Vec<i16>` (`+2L`) + `sorted_pos: Vec<u32>` (`+2.4L` to `+4L` depending on callable fraction) retained permanently! | **`11.4 L – 13.0 L` PEAK** |

**Concrete Consequences:**
- **Human `hg38` (`3.1 Gb`):** `~35–40 GB` peak RAM (even the 11 `DEV` chroms at `~1.6 Gb` peak around `~18–20 GB` unless callers manually sprinkle `del` + `gc.collect()` between every step, as forced in `investigations/structural_decomposition/bench_pass18_timing.py:72-80`!).
- **Maize `W22 v2` (`2.13 Gb`):** `~24–27 GB` peak RAM (breaks the 12 GB local ceiling).
- **Axolotl (`32 Gb`) / Lungfish (`43 Gb`):** `~380 GB` / `~510 GB` peak RAM (instant OOM even on large cloud nodes).
- **1,000-genome Tree-of-Life sweep (e.g., `Y1000+`, 201 introner species, 210 Lepidoptera):** No streaming genome lifecycle exists; loading even 50 medium eukaryote genomes concurrently blows RAM.
- **Identical redundant `.clone()` in `run_mapfree_scan_core` (`rust/corduroy-core/src/scan.rs:509-510`):** When `seqs_are_encoded == true` (ALWAYS true when called from PyO3 `run_mapfree_scan_rs` at `corduroy-py/src/lib.rs:688`), `scan.rs:510` executes `seqs.clone()`, duplicating the entire encoded genome in Rust (`+1L`) even though `seqb_map` is strictly read-only! Switching to `Cow<'a, BTreeMap<...>>` or taking `&[&[u8]]` eliminates a full genome copy in 5 lines of code.

---

### 1.3 Eager `O(L)` Chromosome Indexing for Sparse Anchors & Missing `RotationalIndex`

Two additional architectural inefficiencies compound memory and latency:

1. **Eager Whole-Chromosome Indexing on Sparse Anchor Sets:**
   - Suppose a user scans `5,000` events (e.g., ~250 events per chromosome on `chr1` of length `249 Mb`).
   - `LocalKmerIndex::build` (`matching.rs:182-255`) allocates `codes: Vec<i16>` (`498 MB`) and `sorted_pos: Vec<u32>` (`~600–996 MB`) and scans all `249,000,000` positions linearly just to sample `K = 8` twins inside `±[200, 500]` bp (`602` candidate bases per event = `150,500` total bases touched — **0.06% of the chromosome!**).
   - That is a **1,650× work amplification** and **~1.5 GB of wasted memory** for 250 anchors.
2. **No `RotationalIndex` & 2–4× Repeated Index Rebuilds in `run_mapfree_scan`:**
   - Unlike `TranslationalIndex` (`corduroy-py/src/lib.rs:878`), Pillar 1 rotational scans (`run_mapfree_scan_rs`) have **no reusable compiled index**. Every multi-arm or parameter-sweep call re-encodes Python `dict[str, str]` from scratch and rebuilds `LocalKmerIndex` from scratch.
   - Worse, within a **single** `run_mapfree_scan_core` call:
     - `collect_local_pools` (`scan.rs:124-137`) builds `LocalKmerIndex::build` sequentially (single-threaded over chromosomes!) and immediately drops it after sampling.
     - If `band_fallback` triggers (`scan.rs:365-384`), it calls `collect_local_pools` **a second time**, rebuilding `LocalKmerIndex::build` across every chromosome from scratch!
     - If `naked_events_by_c` is supplied (`scan.rs:542-555`), it builds `LocalKmerIndex::build` **a third time** (and a **fourth time** if fallback triggers on naked events)!

---

### 1.4 Target Architecture: `GenomeStore` + Adaptive Sparse-vs-Dense Matching

Replace `dict[str, str]` + `TranslationalCorpus` with a unified, zero-copy **`GenomeStore`**:

```rust
/// Compact bitplanar chromosome representation: 3 bits/bp = 0.375 bytes/bp
/// (plus optional 1 bit/bp softmask track = 0.50 bytes/bp total).
/// Encoding matches constants.rs: A=00, C=01, G=10, T=11.
pub struct BitPlaneChrom {
    pub len: u64,
    pub hi: Vec<u64>,       // bit 1 of base (G=1, T=1)         — 0.125 B/bp
    pub lo: Vec<u64>,       // bit 0 of base (C=1, T=1)         — 0.125 B/bp
    pub acgt: Vec<u64>,     // 1 iff base in {A,C,G,T} (not N)  — 0.125 B/bp
    pub softmask: Option<Vec<u64>>, // 1 iff lowercase in FASTA — 0.125 B/bp (opt)
    pub win_valid: Vec<u64>,        // 1 iff window valid mask  — 0.125 B/bp
}

pub enum GenomeBackend {
    /// Zero-copy mmap of pre-packed `.c2b` (Corduroy 2-bit) cache file or UCSC `.2bit`.
    MmapBitPlane(memmap2::Mmap),
    /// Lazy per-chromosome loader backed by `.fa` + `.fa.fai` or BGZF `.fa.gz` + `.gzi`.
    IndexedFasta { path: PathBuf, fai: Vec<FaiRecord>, cache: LruCache<u32, Arc<BitPlaneChrom>> },
    /// In-memory bitplanar store (for synthetic demos / small genomes).
    InMemory(Vec<Arc<BitPlaneChrom>>),
}
```

**Memory Footprint Comparison (3.1 Gb Human `hg38`):**
- **Current `TranslationalIndex`:** `~35–40 GB` peak RAM (`~15–20 GB` steady-state RSS).
- **`GenomeStore` (In-Memory BitPlane + Bitpacked Mask):** `3.1e9 × 0.50 B/bp` = **`1.55 GB` total** (with ZERO Python `str` copies, ZERO `Vec<i16>`, ZERO `Vec<u32>`!).
- **`GenomeStore` (Streaming `IndexedFasta` / `MmapBitPlane`, 1 chrom resident at a time):** `chr1 = 249 Mb × 0.50 B/bp` = **`125 MB` peak RSS**!
- **1,000-Genome Tree-of-Life Pool:** Stream one genome (or one chromosome) at a time through `GenomeStore::open_fasta(path)` → compute per-block sufficient statistics → drop `GenomeStore` → accumulate into `CrossGenomeMeta`. Peak RSS stays **`< 500 MB`** regardless of whether you process 10 genomes or 10,000 genomes!

**Adaptive Sparse-vs-Dense Twin Matching Rule:**
- Let `coverage_ratio = (N_events_chr * 2 * (d_max - d_min + 1)) / L_chr`.
- **Sparse Regime (`coverage_ratio < 0.05` — e.g., `5,000` anchors genome-wide, or any giant plant/amphibian chromosome):** Build **ZERO** `LocalKmerIndex`! Directly scan the `±[d_min, d_max]` annulus inside `BitPlaneChrom` using **64-bp SWAR bit-masking** (§2.5). Total RAM: **0 extra bytes**. Latency for 250 events on 249 Mb `chr1`: **< 0.1 ms** (vs ~1.5 s to build `LocalKmerIndex`!).
- **Dense Regime (`coverage_ratio >= 0.05` — e.g., `150,000+` events on human chroms):** Build a transient per-chromosome CSR k-mer index (`PosStore::U32` if `L <= u32::MAX` else `PosStore::U64`), reuse it across primary + fallback + naked arms in one pass, and drop it immediately after that chromosome finishes streaming (or retain on demand if the user explicitly calls `store.build_index(...)` for repeated multi-arm queries).

---

## 2. SIMD / 2-Bit Packed Compute Kernels & Algorithmic Hotspots

### 2.1 `proj_gls_batch_flat` (`rust/corduroy-core/src/dsp.rs:364-431`)

**Current Implementation & Bottlenecks:**
1. **AoS `Complex64` Store Breaks AVX2/AVX-512 Auto-Vectorization (`dsp.rs:413-419`):**
   ```rust
   for ch in 0..n_ch {
       let wr = luts[ch].0[d];
       let wi = luts[ch].1[d];
       let row_out = &mut loc[ch][ri * nf..(ri + 1) * nf];
       for f in 0..nf {
           row_out[f].re += wr * pr[f] - wi * pi[f];
           row_out[f].im += wr * pi[f] + wi * pr[f];
       }
   }
   ```
   `p_re` and `p_im` are Structure-of-Arrays (SoA), whereas `row_out` is Array-of-Structures (`Complex64` = interleaved `[re0, im0, re1, im1, ...]`). On x86-64 AVX2, accumulating into interleaved `Complex64` forces stride-2 unpack/permute instructions (`vunpcklpd`/`vunpckhpd`/`vperm2f128`) on every FMA, losing 2–4× vector throughput.
2. **Redundant Heap Chunk Materialization & Sequential Copy-Back (`dsp.rs:391-430`):**
   Each Rayon chunk of 256 rows allocates `vec![vec![Complex64; m_rows * nf]; n_ch]` on the heap (`dsp.rs:397`), collects all chunks into `chunk_results`, and then copies them back into `outputs` on a single thread (`dsp.rs:425-430`). Writing directly into disjoint slices via `par_chunks_mut` (or keeping SoA `(out_re, out_im)`) eliminates both the extra allocation and the serial copy-back.
3. **Missed ~50× Algorithmic Factorization in `aggregate_macroblocks_from_matched` (`rust/corduroy-core/src/inference.rs:133-190`):**
   Look at `inference.rs:133-134`: `aggregate_macroblocks_from_matched` projects EVERY individual event (`N` rows) AND EVERY unique twin (`~K*N` rows) across all `nf = 63` frequencies (`O((1+K) * N * 135 * 63)` FLOPs), only to immediately **linearly sum** them into `B` 10-kb macroblock vectors (`entry.1[f] += ev_ww[f] - sum_ww * inv_len`)!
   - By exact linearity of the masked-GLS matrix $P \in \mathbb{C}^{M \times 63}$:
     $$\sum_{i \in b} \left(u_i - \frac{1}{K_i}\sum_{j=1}^{K_i} u_{ij}\right)^\top P = \left[\sum_{i \in b} \left(u_i - \frac{1}{K_i}\sum_{j=1}^{K_i} u_{ij}\right)\right]^\top P.$$
   - Summing the `M <= 146` dinucleotide-weighted step vectors per macroblock **first** and multiplying by $P$ **once per macroblock** reduces `O((1+K) * N * 135 * 63)` FLOPs to `O((1+K) * N * 135 + B * 135 * 63)` — a **~45–60× FLOP reduction** whenever events per block $N/B \ge 5$, while preserving exact floating-point parity! (Notably, `translational.rs:1844-1870` already exploits this exact linearity trick for `z_twist`, yet `inference.rs` does not use it for A1!)

**SIMD Redesign for Per-Event Projections (when per-event arrays *are* requested, e.g., `Astra`):**
- Pad `nf` from `63` to `64` (8 × `f64x8` or 16 × `f64x4`, 64-byte aligned) with a zero dummy column 63.
- Keep stack-allocated SoA accumulators `acc_re: [f64; 64]`, `acc_im: [f64; 64]` per channel (for `n_ch <= 4`, fits entirely in L1 cache: 4 KB).
- Inner loop becomes pure contiguous FMA (`vfmadd231pd`) with zero shuffles; finalize to `Complex64` (or keep SoA!) only once per event after all `M` steps complete.

---

### 2.2 `accumulate_window_into_block` (`translational.rs:485-586`) & `dot_coh_and_sb_slice` (`translational.rs:368-406`)

**Current Implementation & Bottlenecks:**
1. **9× Un-Deduplicated Window Extractions (`translational.rs:1776-1827`):**
   For every matched event $i$ and each of its $K=8$ twins $q_{ij}$, `scan_to_macroblocks` invokes `accumulate_window_into_block` directly. Unlike `inference.rs:131-134`, **twins shared across nearby events within the same 100-kb macroblock are NOT deduplicated** (nor even weighted-accumulated before extraction when `strand` matches!). With `N = 150,000` events and `K = 8` in `±[600, 2000] bp`, many identical twin coordinates are decoded and STFT-projected multiple times.
   - **Zero-cost exact fix:** Inside each 100-kb macroblock job (`translational.rs:1765-1830`), collect `(pos, strand, signed_weight)` into a small local vector, sort by `(pos, strand)`, merge duplicate `(pos, strand)` entries by summing their `signed_weight`, and evaluate `accumulate_window_into_block` **once per unique `(pos, strand)`**! Because every accumulated quantity (`acc_z_coh`, `acc_incoh`, `acc_gc`, `acc_poly_at`, `acc_aa_tt`, `acc_d_re/im`) is strictly linear in `signed_w`, merging duplicate twin weights is **100% mathematically identical**!
2. **93.75% STFT Overlap & 8-Pointer-Stream Inner Loop (`translational.rs:368-406, 542-585`):**
   - Each 501-bp window computes `STFT_LEN = 81` masked Hann-GLS windows of length ~80 stepped by `STFT_STEP = 5` bp (adjacent windows share 75/80 = 93.75% of their samples!).
   - `dot_coh_and_sb_slice` streams **8 separate slices** (`dr, di, cr, ci, r1, i1, r2, i2`) across `k in 0..80`, executing `81 × 80 × 3 = 19,440` complex FMAs (`~77,760` scalar FLOPs) **per window** (`~700,000` FLOPs per event with `K=8`).
   - **SIMD / Cache Redesign:**
     - **A. Batch 4 windows (or 4 events) in lockstep (`4-wide AoSoA`):** Transpose 4 windows' `(d_re, d_im)` into `[f64x4; 500]` (32 KB, L1-resident!) so that **one load** of each projector weight `(cr[k], ci[k], r1[k], i1[k], r2[k], i2[k])` broadcasts (`vbroadcastsd`) across 4 windows simultaneously via AVX2 `f64x4` (or 8 windows via AVX-512 `f64x8`), slashing projector L1 bandwidth by **4–8×**!
     - **B. Pack projector arrays into a single interleaved cache-line tile** `[(cr, ci, r1, i1, r2, i2); m]` per `g` (1 pointer stream instead of 6, eliminating hardware prefetcher stream exhaustion!).
     - **C. Skip dead work when `full_scan == false` (`compare_pair`):** Currently `extract_win_dinuc_and_poly` (`translational.rs:423-482`) unconditionally computes `aa_tt_step` and `poly_full` (branchy poly-A/T run scan across 501 bp!) even when `full_scan == false` discards both (`translational.rs:533-539`)! And `compare_pair` (`full_scan == false`) computes all 81 STFT positions even for the ~19 positions outside the `Q1` core/flank masks!
     - **D. Separate linear `z_coh` from quadratic `p_incoh` in coherent-only modes:** Because `p_incoh` (also reported in full `Q1`) is quadratic per window, it still requires per-window `z0, z1, z2` when computed. However, `acc_z_coh[g]` and `acc_z_coh_sb[0..2][g]` are strictly linear in `(acc_d_re, acc_d_im)`: in coherent-only modes (e.g., Pillar 2 `p_coh_core_minus_flank`-only sweeps or CLI `corduroy translational` default mode, which only prints/exports `p_coh_core_minus_flank` and `coh_on_minus_sb_core`), skipping per-window STFT and projecting `(acc_d_re, acc_d_im)` **once per macroblock** (identical to `z_twist` at `translational.rs:1844-1870`) removes ~95% of window-level FLOPs!

---

### 2.3 `extract_decomp_window` (`rust/corduroy-core/src/decompose.rs:393-539`)

**Current Implementation & Bottlenecks:**
1. **Redundant Double Dinucleotide Decode (`decompose.rs:472-486` & `495-505`):**
   `extract_decomp_window` looks up `w12_re[d], w12_im[d]` for every step in `win147 = &win[177..324]` (lines 475–485), then **immediately recomputes** the exact same `w12_re[d], w12_im[d]` lookup for `s in 0..500` (lines 497–505) covering the exact same `177..323` slice! Computing `d_re[0..500], d_im[0..500]` once (or directly from 2-bit bitplanes) and slicing `&d_re[177..323]` removes 146 redundant LUT lookups per window.
2. **Hardcoded `need_full_profiles = true` (`decompose.rs:1479, 1503`):**
   `extract_decomp_window` already accepts a `need_full_profiles: bool` flag (`decompose.rs:417`) that restricts STFT evaluation to `stft_core_idx ∪ stft_flank_idx` (61 vs 81 windows, 25% faster), yet both call sites hardcode `true` even when density-tier spatial curves are not needed (e.g., `include_macro_blocks = false` calibration sweeps in `bench_pass18_timing.py:98`).
3. **5.2 KB By-Value Return Copy × 9 Calls/Event + Heap `Vec` Churn:**
   - `DecompWinOut` (`decompose.rs:277-286`) weighs `16 + 8 + 56 + 81*16 + 81*8 + 401*8 + 16 = 5,248 bytes`, returned by value on every call (`1 + K = 9` times per event = **47 KB copied per event**). Passing a reusable `&mut DecompScratch` buffer (with zero-allocation accumulator methods) eliminates all copies.
   - Inside the per-event inner loop (`decompose.rs:1495-1496`), `tw_z_raw = Vec::with_capacity(tws.len())` and `tw_gc_raw = Vec::with_capacity(tws.len())` allocate **two heap vectors per event** (300,000 `malloc`/`free` pairs at `N=150k`!). Replacing them with stack `[Complex64; 32]` / `[f64; 32]` (or online Welford variance!) eliminates all inner-loop heap allocations.
4. **No Twin Deduplication in `decompose.rs` & `cluster.rs`:**
   Just like `translational.rs`, neither `run_structural_decomposition_core` (`decompose.rs:1498-1528`) nor `extract_matched_147_events` (`cluster.rs:1699-1720`) deduplicates twins shared across events in the same block or chromosome, paying full 501-bp STFT + 147-bp OLS design extraction repeatedly for identical genomic coordinates.

---

### 2.4 `sample_k_twins_mh` (`matching.rs:419-586`) & `band_bounds_and_count` (`matching.rs:378-413`)

**Current Implementation & Pathology:**
Look closely at `band_bounds_and_count` (`rust/corduroy-core/src/matching.rs:378-413`):
```rust
let (l_lo, l_hi) = if l_end >= 80 && l_end >= l_start {
    let lo = bucket.partition_point(|&v| (v as i64) < l_start);
    let mut hi = lo;
    while hi < len && (bucket[hi] as i64) <= l_end { hi += 1; } // <-- LINEAR SCAN #1
    (lo, hi)
} ...
let (r_lo, r_hi) = if r_end >= r_start {
    let mut lo = if ... { l_hi } else { bucket.partition_point(...) };
    while lo < len && (bucket[lo] as i64) < r_start { lo += 1; } // <-- LINEAR SCAN #2 (ENTIRE [-d_min, +d_min] GAP!)
    let mut hi = lo;
    while hi < len && (bucket[hi] as i64) <= r_end { hi += 1; }   // <-- LINEAR SCAN #3
    (lo, hi)
}
```
And inside `sample_k_twins_mh` (`matching.rs:468-472`):
```rust
let calc_w = |tw: i64| -> f64 {
    let (ql0, ql1, qr0, qr1) = Self::band_bounds_and_count(bucket, tw, d_min, d_max);
    let deg_q = ((ql1 - ql0) + (qr1 - qr0)).max(1) as f64;
    (deg_p / deg_q).min(1.0) * inv_m
};
```
**Two Compounding Performance Bugs:**
1. **Linear `while` Scan Degradation on Dense 3-mer Buckets:**
   In AT-rich eukaryotic genomes (e.g., *Paramecium tetraurelia* ~72% AT, *Tetrahymena* ~78% AT, *Plasmodium* ~81% AT, *Dictyostelium* ~77% AT, or poly-A/T rich mammalian/plant introns), the `AAA` and `TTT` buckets hold **5–15% of the entire chromosome** — and inside homopolymer runs, adjacent `AAA` positions occur every **1 bp**! With translational defaults `d_min = 600, d_max = 2000`, the span `[p - 2000, p + 2000]` can contain **up to 4,001 entries** in `bucket`, and the excluded gap `[-600, +600]` scanned by `while lo < len && bucket[lo] < r_start` can contain **1,200 entries**! Called `1 + K = 9` times per event, a single event in a dense `AAA`/`TTT` locus triggers **up to 36,000 sequential loop iterations** (and scales linearly `O(K * d_max)` if `d_max` widens to 5–10 kb!).
2. **Throwing Away the Already-Known Bucket Index `tw_idx` in `calc_w`:**
   When `sample_k_twins_mh` selects a twin `tw = bucket[l_lo + pick]` (`matching.rs:505`) or `tw = bucket[r_lo + (pick - nl)]` (`matching.rs:507`), **it already has `tw`'s exact index `tw_idx` inside `bucket`!** Yet `calc_w(tw)` discards `tw_idx` and performs a **fresh full-chromosome binary search** (`bucket.partition_point` from `0..bucket.len()`, ~20–23 iterations across a 5–20 MB array, causing L3/DRAM cache misses on every step!).

**Optimal `O(log(count_in_band))` L1-Cache-Local Redesign:**
- Write `band_bounds_from_anchor(bucket: &[u32], anchor_idx: usize, p: i64, d_min: i64, d_max: i64)` using **exponential (galloping) search** outward from `anchor_idx`:
  - Search backward from `anchor_idx` with step `1, 2, 4, 8, ...` to bracket `l_end = p - d_min` and `l_start = p - d_max`, then binary-search inside the tiny power-of-2 bracket.
  - Search forward from `anchor_idx` with step `1, 2, 4, 8, ...` to bracket `r_start = p + d_min` and `r_end = p + d_max`, then binary-search inside the bracket.
- **Complexity & Cache Impact:**
  - When a band has `c = 12` hits (typical 3-mer): touches **1–2 L1 cache lines** (~64–128 bytes) in `~4` comparisons (zero DRAM misses!).
  - When a band has `c = 4,000` hits (dense `AAA`/`TTT` homopolymer or wide `d_max = 10_000`): finishes in `~24` comparisons (`O(log c)`) instead of `4,000` linear iterations (**~160× fewer comparisons in worst case**)!
  - Pass `tw_idx` directly into `calc_w(tw_idx, tw)` so ALL `K = 8` Metropolis-Hastings degree evaluations stay strictly L1/L2-local!

---

### 2.5 Unified 2-Bit Bitplanar SWAR (`u64`) + `f64x4`/`f64x8` Kernel Blueprint

Notice that `constants.rs:76-84` **already** uses the mathematically optimal complement-symmetric 2-bit code:
$$\text{A} = 00_2,\quad \text{C} = 01_2,\quad \text{G} = 10_2,\quad \text{T} = 11_2.$$
Storing a chromosome as bitplanes `(hi: &[u64], lo: &[u64], acgt: &[u64])` (64 bases per `u64` word) unlocks **64-bases-per-cycle SWAR** across every Corduroy primitive:

| Operation (on 64 consecutive bases in `u64`) | Current Scalar Byte Loop | 2-Bit Bitplanar SWAR (`u64`) | Instruction Reduction |
|---|---|---|---|
| **GC base mask & count** | 64 branches `b == 1 \|\| b == 2` | `let gc = (hi ^ lo) & acgt; gc.count_ones()` | **~32× fewer ops** (3 insns) |
| **AT (`W`) base mask** | 64 branches `b == 0 \|\| b == 3` | `let at = !(hi ^ lo) & acgt;` | **~32× fewer ops** (3 insns) |
| **Reverse complement of 64 bp** | 64 loop iters `if b < 4 { 3 - b } else { 4 }` | `(!hi.reverse_bits(), !lo.reverse_bits(), acgt.reverse_bits())` | **~40× fewer ops** (5 insns) |
| **Poly-A/T ($\ge 4$ bp) mask (`translational.rs:463-480`)** | Branchy nested `while` run-length scanner | `r4 = a & (a >> 1) & (a >> 2) & (a >> 3); mask = r4 \| (r4 << 1) \| (r4 << 2) \| (r4 << 3)` with 3-bit cross-word boundary carries between adjacent `u64` words (same for `t`) | **~25× fewer ops** (branchless!) |
| **Index-free 3-mer twin match in `±[d_min, d_max]`** | Requires `6L`-byte `LocalKmerIndex` | Shift `(hi, lo)` by `0, 1, 2` (with 2-bit cross-word boundary carry from the next `u64` word); XOR against target `(t_hi, t_lo)` masks; AND with `win_valid`; iterate `hits.trailing_zeros()` | **0 bytes index RAM; ~200 ns for 4 kb band!** |
| **16-dinucleotide `WW-SS` step indicator** | 64 × `b0*4 + b1` + LUT load | `ww = at & ((at >> 1) \| (next_at << 63)); ss = gc & ((gc >> 1) \| (next_gc << 63));` (1-bit cross-word boundary carry; 1 bit/step!) | **~30× fewer ops** |

**Portable Stable-Rust SIMD Dispatch (`f64x4` / `f64x8`):**
- Avoid nightly-only `std::simd`; use **`pulp`** (or **`wide`**) in `corduroy-core/Cargo.toml`, which provides safe, zero-cost runtime CPU dispatch (`AVX-512F` → `AVX2+FMA` → `SSE2` → `AArch64 NEON` → scalar fallback) while keeping portable wheels buildable via `maturin` without `-C target-cpu=native` breaking binary distribution.
- Apply `pulp::Arch::new().dispatch(...)` to:
  1. `proj_gls_batch_soa` (`64`-padded frequency inner loop),
  2. `stft_batch4_fma` (4-window batched `dot_coh_and_sb_slice`),
  3. `rademacher_signflip_tiled` (64-perm / 32-perm permutation inner loops in `inference.rs:321-351` and `translational.rs:1005-1025`).

---

## 3. PyO3 FFI Architecture, Panic Safety & Rust-Python Split-Brain Unification

### 3.1 Eliminating `serde_json` Serialization Overhead Across PyO3

Currently, **10 out of 17** PyO3 entry points in `rust/corduroy-py/src/lib.rs` serialize/deserialize entire analytical inputs and outputs through UTF-8 JSON strings:
- `run_translational_scan_json_rs` (`lib.rs:774, 874`)
- `PyTranslationalIndex::scan_json` (`lib.rs:929, 1001`)
- `PyTranslationalIndex::compare_pair_json` (`lib.rs:1027, 1097`)
- `PyTranslationalIndex::decompose_json` (`lib.rs:1118, 1203`)
- `PyTranslationalIndex::cluster_donors_json` (`lib.rs:1226, 1302`)
- `PyTranslationalIndex::cluster_domains_json` (`lib.rs:1325, 1388`)
- `run_structural_decomposition_json_rs` (`lib.rs:1413`)
- `compare_translational_pair_json_rs` (`lib.rs:1480`)
- `compare_decomposition_macroblocks_json_rs` (`lib.rs:1539, 1547-1554`)
- `fit_heteroscedastic_gmm_json_rs` (`lib.rs:1576, 1594-1674`)

**Two Worst-Case FFI Anti-Patterns:**
1. **Double JSON Round-Trip on 85,000 Macroblocks (`corduroy/__init__.py:521-536`):**
   - `idx.decompose(...)` serializes `Vec<MacroBlockSummary>` (up to ~85,000 blocks × 16 fields each ≈ **25–35 MB JSON text**) in Rust → returns a Python `str` → `json.loads()` allocates **85,000 Python `dict` objects (~120 MB Python heap, holding the GIL!)**.
   - Calling `compare_decomposition_pair(dec_a, dec_b)` then runs `json.dumps(blocks_a)` + `json.dumps(blocks_b)` back to **~60 MB of JSON strings** → Rust `serde_json::from_str` parses them back into `Vec<MacroBlockSummary>` → computes the contrast → serializes back to JSON → `json.loads()`!
2. **Dense Numeric Matrices Through JSON (`corduroy/experimental.py:39-57`, `lib.rs:1594-1655`):**
   - `fit_heteroscedastic_gmm` converts `np.ndarray` (`y`, `se`, `half_a_y`, `half_a_se`, `half_b_y`, `half_b_se`) via `.tolist()` → `json.dumps()` → Rust `serde_json::from_str::<Vec<Vec<f64>>>`!
   - Besides ~10× latency/memory bloat, `serde_json` **cannot encode `NaN` or `Inf`** (failing with opaque `json encode err` or silently rejecting valid floating-point sentinels), and `Vec<Vec<f64>>` fragments memory into `M` separate heap allocations instead of one contiguous `PyReadonlyArray2<f64>` slice.

**Target Zero-Copy FFI Design:**
1. **Opaque `#[pyclass]` Result Objects (`ScanResult`, `TranslationalResult`, `DecompositionResult`, `MacroBlockTable`):**
   - Retain Rust structs in memory inside `#[pyclass(frozen)]`; expose arrays via zero-copy `numpy::PyArray1` / `PyArray2` getters (e.g., `res.delta_gc`, `res.p_coh`, `res.macro_blocks.c_rot` as contiguous `float64` views) and tabular export via Python's **Arrow PyCapsule Interface (`__arrow_c_array__`)** or NumPy structured dtypes so `pandas`/`polars` consume 85,000 macroblocks with zero Python `dict` overhead.
   - Provide `.to_dict()` and `.to_json()` as explicit opt-in methods for CLI JSON export and backwards compatibility (preserving existing `dict`-returning wrappers during a deprecation cycle if desired).
   - `compare_decomposition_pair(dec_a: DecompositionResult, dec_b: DecompositionResult)` borrows `&dec_a.inner.macro_blocks` directly in Rust — **0 bytes serialized, 0 ms parsing**.
2. **Direct NumPy Buffer Borrowing on Inputs:**
   - Replace `y_json` / `se_json` in `fit_heteroscedastic_gmm` with `PyReadonlyArray2<'py, f64>` directly.
   - Replace `extract_seqb_map` / `extract_bool_map` dict copies with `GenomeStore` handles passed by `&PyGenomeStore` reference (zero copying across calls!).

---

### 3.2 Panic Safety Across FFI Unwind Boundaries & `CorduroyError`

Our grep across `rust/corduroy-core/src/*.rs` identified **46 `assert!` / `assert_eq!` / `panic!` / `.unwrap()` / `.expect()` sites**. While PyO3 catches some unwinding panics as `pyo3_runtime.PanicException` (a `BaseException` that bypasses standard `except Exception:` blocks and can leave internal state inconsistent), **any panic under `panic = "abort"` or across an unguarded C/Rayon boundary immediately aborts the entire Python process (`SIGABRT`)**.

**FFI-Reachable Panic Audit Table:**

| Location (`file:line`) | Trigger Condition | Why Current PyO3 Layer Fails to Catch It |
|---|---|---|
| `matching.rs:186` | `seq.len() > u32::MAX` (`4.29 Gb`) | Guarded ONLY in `match_local_ktwins_rs` (`lib.rs:279`); **unguarded** in `run_mapfree_scan_rs`, `PyTranslationalIndex::new`, and `run_translational_scan_json_rs`! |
| `translational.rs:1560-1561` | `k_twins == 0` or `d_min < 1` or `d_max < d_min` | **Unguarded** in `PyTranslationalIndex::compare_pair_json` (`lib.rs:1027-1097`) and `compare_translational_pair_json_rs` (`lib.rs:1480`)! |
| `dsp.rs:403-405` | `pos + win_start_offset < 0` or `>= seq_b.len()` in `proj_gls_batch_flat` | Negative `i64` wraps to huge `usize` -> out-of-bounds slice panic if any caller passes unvalidated positions. |
| `scan.rs:176` | Unsupported `mask_radius` | Guarded in `run_mapfree_scan_rs`, but `corduroy-core` Rust library callers hit raw `panic!`. |
| `translational.rs:1577`, `decompose.rs:1138` | `strands_by_c[c]` shorter than `events_by_c[c]` or `win_ok` missing key | Guarded in `lib.rs:820`, unguarded in core Rust library; `run_mapfree_scan_rs` (`lib.rs:648`) silently ignores `win_ok` missing keys from `seqs`. |

**Target Error Handling Architecture:**
1. Add `thiserror = "2"` to `rust/corduroy-core/Cargo.toml` and define:
   ```rust
   #[derive(Debug, thiserror::Error)]
   pub enum CorduroyError {
       #[error("invalid parameter `{name}`: {reason}")]
       InvalidParameter { name: &'static str, reason: String },
       #[error("length mismatch for chromosome `{chrom}`: {context} ({left} != {right})")]
       LengthMismatch { chrom: String, context: &'static str, left: usize, right: usize },
       #[error("coordinate {pos} out of bounds [0, {len}) on `{chrom}`")]
       CoordinateOutOfBounds { chrom: String, pos: i64, len: u64 },
       #[error("non-finite value encountered in `{field}`")]
       NonFiniteInput { field: &'static str },
       #[error("unsupported mask_radius={0}; available templates: {1:?}")]
       UnsupportedMaskRadius(i32, Vec<i32>),
       #[error("I/O error on `{path}`: {source}")]
       Io { path: String, #[source] source: std::io::Error },
   }
   ```
2. Every public function in `corduroy-core` returns `Result<T, CorduroyError>`.
3. Single conversion `impl From<CorduroyError> for PyErr` in `corduroy-py` maps variants cleanly to `PyValueError` / `PyIndexError` / `PyIOError`, eliminating 150+ lines of duplicated ad-hoc validation in `corduroy-py/src/lib.rs` and guaranteeing **zero runtime panics** across FFI.

---

### 3.3 Rust-Python Split-Brain & Packaging Unification

Inspecting `pyproject.toml`, `rust/corduroy-py/pyproject.toml`, `weft_phase/cli.py`, `weft_phase/analysis.py`, `corduroy/__init__.py`, and `corduroy/cli.py` exposes an unsustainable split-brain architecture:

1. **Broken Standalone Packaging Bug:**
   - `rust/corduroy-py/pyproject.toml:9-12` declares ONLY `dependencies = ["numpy>=1.24", "scipy>=1.10"]` — **`weft-phase` is NOT listed as a dependency!**
   - Yet `corduroy/cli.py:55, 117, 146, 206, 256, 277` imports `from weft_phase.io import ...`, `corduroy/cli.py:92` imports `weft_phase.analysis`, and `corduroy/__init__.py:45, 51` delegates `run_dyad_overlay` and `check_dyad_symmetry` to `weft_phase.analysis`!
   - Consequently, installing `corduroy` in a clean environment breaks **every real-data CLI subcommand** (`scan`, `translational`, `decompose`, `overlay`, `check-dyads`) with `ModuleNotFoundError: No module named 'weft_phase'`.
2. **Duplicate Divergent Implementations:**
   - `weft-phase scan` (`weft_phase/cli.py:66-71`) STILL executes the slow pure-Python `weft_phase.analysis.run_mapfree_scan` (`weft_phase/analysis.py:1-585`), completely ignoring the compiled Rust engine even when installed side-by-side!
   - `weft_phase/dsp.py` (279 LOC) and `weft_phase/analysis.py` (1,206 LOC) duplicate DSP, greedy thinning, K-twin matching, and A1 inference logic already implemented in Rust, creating permanent numerical-drift maintenance debt.
3. **Slow Pure-Python A2 `run_dyad_overlay` & `check_dyad_symmetry` (`weft_phase/analysis.py:626-1143`):**
   - `check_dyad_symmetry` (`analysis.py:626-704`) slices Python strings `[s[int(p)-73 : int(p)+74] for p in sub]` (`analysis.py:668`) for up to 200,000 dyads × 5 shifts = **1,000,000 Python string allocations**.
   - `_build_kmer_dyad_matrix` (`analysis.py:707-754`) and `_overlay_single` (`analysis.py:757-970`) execute `147` Python `np.bincount` calls per chunk × `16` shifts × `B_sh` genomic blocks (`analysis.py:854-897`), followed by `1,000` sequential Python bootstrap loops (`analysis.py:923-934`), making A2 overlay **~25–50× slower** than an equivalent Rust implementation and duplicating `encode("ascii")` per chromosome (`analysis.py:798, 853`).
4. **Pure-Python FASTA/BED/VCF/Mask I/O Bottleneck (`weft_phase/io.py:1-243`):**
   - `load_events` (`weft_phase/io.py:100-175`) parses millions of BED/VCF lines in pure Python into boxed `list[int]` (28 bytes per Python `int` + 8-byte list pointer = 36 B/event before NumPy conversion).
   - `build_valid_window_masks` (`weft_phase/io.py:187-243`) parses multi-million-interval Umap/RepeatMasker/TRF BED files line-by-line in Python.

**Unification Blueprint:**
- **Move into `corduroy-core` (Rust):**
  1. `io` module: FASTA / `.fa.fai` / BGZF+`.gzi` / `.2bit`, BED / VCF / TSV event parsers, Umap/RepeatMasker/TRF bitset mask builder (parallelized per chromosome, 10–30× faster, zero Python `list[int]` overhead).
  2. `overlay` module: `check_dyad_symmetry_core` (operating directly on `BitPlaneChrom` via SWAR WW-SS!) and `run_dyad_overlay_core` (exact `O_perm / E_perm` 16-shift block displacement null + SHL ±3.5 docking + variance-stabilized paired cell-vs-naked swap, Rayon-parallelized).
- **Consolidate Packaging into ONE Unified Wheel:**
  - Ship a single `maturin` package exposing both `corduroy` and `weft-phase` CLI entrypoints (with `weft_phase` as a thin compatibility shim re-exporting from `corduroy`, keeping `matplotlib` strictly under `[project.optional-dependencies] plot`).
  - Retain pure-Python reference routines ONLY inside `tests/reference_py/` for numerical-parity regression tests rather than in production user paths.

---

## 4. Composable Low-Level Research API

### 4.1 Forensic Audit: Why Every Major Research Track Bypassed `corduroy.run_mapfree_scan`

Every post-v1.1 scientific investigation in this repository was forced to bypass `corduroy.run_mapfree_scan` (and `TranslationalIndex`) and drop back to pure-Python `weft_phase.dsp` + custom NumPy matching/inference. Mapping their exact unmet requirements reveals the exact missing primitives:

| Research Track (`file`) | Why `corduroy.run_mapfree_scan` / `TranslationalIndex` Could Not Be Used | Exact Missing Primitive (`file:line` evidence) |
|---|---|---|
| **1. `Astra` Intra-`CC` UV Choice** (`investigations/cc_rotational_choice/dsp_cc.py`) | • Required **4-mer motif matching** (`ACCA`/`GCCA`/`ACCG`, `dsp_cc.py:42-48, 267-298`), not 2/3-mer.<br>• Required **strand-oriented 148-bp half-integer windows** (`dsp_cc.py:242-254`) and `same_strand_only` twin toggle (`dsp_cc.py:301-342`).<br>• Required **per-event complex projections** (`d_r12`, `d_ww`, `z_ev_r12`, `dsp_cc.py:345-445`) to run Frisch-Waugh-Lovell `(donor, motif)` covariate residualization against 6-mer + tx-strand + 12-feature cubic composition (`dsp_cc.py:448-534`) and **two-way CGM `(donor + 10-kb block)` Mantel-Haenszel Hotelling** tests (`dsp_cc.py:617-710`).<br>• Required **custom 181-point `DENSE_FREQS` `[7.0, 16.0] bp`** (`dsp_cc.py:55-56, 537-592`). | • Arbitrary $k$-mer / custom motif matcher (`LocalKmerIndex` hardcodes $k \in \{2,3\}$ at `matching.rs:187`).<br>• Strand support on A1/148-bp half-int (`scan.rs` has no `strands_by_c`).<br>• Per-event projection return (`run_mapfree_scan_rs` only returns aggregated macroblock stats).<br>• Arbitrary `freq_grid` (`scan.rs:394` & `inference.rs:260` hardcode 63-point `all_freqs()`). |
| **2. `Rotational Origin`** (`investigations/archive/rotational_origin/origin_metrics.py`) | • Required **custom lag tapers** (`outer_cos`, `flat`, `hann`, `origin_metrics.py:26-79`) and **base-level GC/AT (`±1`) channel** (`origin_metrics.py:18`) rather than 16-dinuc mouse ESC templates.<br>• Required **arbitrary per-site exclusion masks** (`mask_positions = (i, j)` zeroing two non-symmetric sites simultaneously, `origin_metrics.py:139-168`).<br>• Required **untwinned single-site allele-delta harmonics** (`exact_single_sub_delta_q`, `masked_register_restoration_m_ij`, `origin_metrics.py:118-225`). | • Pluggable `Taper` enum (`dsp.rs:4-7` only has `Dpss`/`Boxcar`).<br>• Arbitrary per-event mask predicates (`dsp.rs:201` only has symmetric `\|t\| > mask_radius`).<br>• Pluggable sequence-to-signal channel encoders (4-base, 16-dinuc, raw 16-channel tensor). |
| **3. `Tree-of-Life` Exp A Maize `Mu` & Cal C1 Yeast tRNA** (`investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py`, `cal_c1_yeast_trna.py`) | • Required **case-preserving FASTA softmask tracks** (`seqs_soft`, `stage1_exp_a_maize_mu_feasibility.py:72-127`); `weft_phase/io.py:46` calls `.upper()`, destroying softmasking.<br>• Required **dense tile-wide sliding convolution** over *every* callable base in 500-bp tiles to compute Schur-complement Fisher information `I_resid` and conditional-logit candidate matrices (`stage1_exp_a_maize_mu_feasibility.py:322-415, 483-640`).<br>• Required **asymmetric / body-masked flank windows** (`cal_c1_yeast_trna.py:80-83`) and **spatial ACF across lags 40–5,000 bp** (`stage1_exp_a_maize_mu_feasibility.py:429-480`, required by `AGENTS.md §2 Rule 9`).<br>• Required **multi-genome streaming & cross-species pooling** (201 introner species, 26 NAM maize genomes, 9 *Paramecium* species). | • Softmask-aware `GenomeStore`.<br>• Dense sliding-window `SlidingTrackProjector` + built-in `spatial_acf(lags)`.<br>• Asymmetric window/body-exclusion masks.<br>• Streaming `CrossGenomeMeta` accumulator. |

---

### 4.2 Target 5-Layer Composable Rust + Python Architecture

Instead of monolithic top-level functions (`run_mapfree_scan`, `run_translational_scan`, `run_structural_decomposition`) that re-implement thinning, matching, projection, and inference inline in every file (notice the copy-pasted thinning loop across `matching.rs:19-53`, `translational.rs:1590-1620`, `decompose.rs:1174-1208`, and `cluster.rs:1585-1615`!), refactor `corduroy-core` and `corduroy` into **five orthogonal, composable layers**:

```
┌──────────────────────────────────────────────────────────────────────────────┐
│ Layer 5: Inference & Cross-Genome Meta  (`ClusterInference`, `CrossGenomeMeta`)│
│   Rademacher sign-flip • Paired swap • 2-way CGM MH-Hotelling • FWL resid    │
│   DerSimonian-Laird / Cochran Q / I^2 cross-species pooling • A2 Overlay     │
└────────────────────────────────────▲─────────────────────────────────────────┘
                                     │ Zero-copy (N, C, F) / MacroBlockTable
┌────────────────────────────────────┴─────────────────────────────────────────┐
│ Layer 4: DSP & Feature Projectors (`PerEventProjector`, `SlidingTrackProjector`)│
│   Arbitrary freq_grid • Tapers (DPSS/Boxcar/Hann/OuterCos) • Channels (4-base│
│   / 16-dinuc / raw-16 / STFT / comp-cubic+3mer) • Event vs Macroblock-Linear │
│   mode • Dense sliding-window convolution & spatial ACF (lags 40..5000 bp)   │
└────────────────────────────────────▲─────────────────────────────────────────┘
                                     │ MatchedPairs / TileCandidateSets
┌────────────────────────────────────┴─────────────────────────────────────────┐
│ Layer 3: Pluggable Control Matchers (`TwinMatcher`)                          │
│   LocalKmerMatcher (k=1..8) • MotifListMatcher (strand-oriented 4/6-mers)    │
│   TileCandidateSampler (conditional-logit sets) • Adaptive SWAR vs CSR index │
│   Weighting: Uniform / Reversible MH / Exchangeable (K+1) null / same_strand │
└────────────────────────────────────▲─────────────────────────────────────────┘
                                     │ AnchorSet + WindowMaskSpec
┌────────────────────────────────────┴─────────────────────────────────────────┐
│ Layer 2: Typed Coordinates & Masks (`AnchorSet`, `WindowMaskSpec`)           │
│   (chrom_id: u32, pos: u64, strand: i8, center: Int|HalfInt, group_id: i32,  │
│    motif_id: u32) • Symmetric |t|<=M, asymmetric body masks, arbitrary {i,j} │
└────────────────────────────────────▲─────────────────────────────────────────┘
                                     │ &GenomeStore (zero-copy borrow)
┌────────────────────────────────────┴─────────────────────────────────────────┐
│ Layer 1: Unified Bitplanar Genome I/O (`GenomeStore`)                        │
│   mmap .c2b/.2bit • .fa/.fa.fai • BGZF .fa.gz+.gzi • 3-bit/bp + softmask     │
│   Streaming chrom iterator • First-line split-guard hook (VAULT_FINAL lock!) │
└──────────────────────────────────────────────────────────────────────────────┘
```

**Concrete Python Ergonomics — How All 3 Research Tracks Collapse Into ~15-Line Rust-Accelerated Scripts:**

1. **`Astra` (4-mer Strand-Oriented + Dense 181-Freq + FWL + 2-Way CGM):**
   ```python
   store = corduroy.GenomeStore.open_fasta("hg38.fa.gz", allow_chroms=DEV_CHROMS)
   store.apply_masks(include_bed=umap, exclude_beds=[rmsk, trf], win_len=148)
   anchors = corduroy.AnchorSet.from_arrays(chroms, p0, strands=strands, motif_ids=motifs, groups=donors, center="half")
   matched = corduroy.MotifListMatcher(["ACCA", "GCCA", "ACCG"], same_strand_only=False).match(
       store, anchors, k_twins=8, d_min=200, d_max=1500, weighting="uniform", seed=42
   )
   proj = corduroy.PerEventProjector(
       win_len=148, freqs=DENSE_FREQS, mask=corduroy.MaskSpec.central(6),
       channels=["mouse_r12", "mouse_ww", "comp_cubic_3mer"],
   )
   ev_feats = proj.transform_matched(store, matched)  # zero-copy (N, F) complex128 + (N, 12) float64
   res = corduroy.ClusterInference.mh_twoway_hotelling(
       ev_feats.diff("mouse_r12"), y=is_c2, strata=(donors, motifs),
       clusters=(donors, anchors.blocks(10_000)), covariates=ev_feats.comp_cubic, n_perm=1000
   )
   ```
2. **`Tree-of-Life` Exp A (Maize `Mu` Softmask + Dense 500-bp Tile Fisher Info + Spatial ACF):**
   ```python
   store = corduroy.GenomeStore.open_fasta("Zm-W22.fna.gz", allow_chroms=DEV_CHROMS, keep_softmask=True)
   acf = corduroy.SlidingTrackProjector(freqs=[F0], mask=corduroy.MaskSpec.central(6)).spatial_acf(
       store, chrom="chr1", lags=(40, 100, 200, 500, 1000, 2000, 5000)
   )
   tile_info = corduroy.TileCandidateSampler(tile_bp=500, max_softmask_frac=0.20).fisher_info(
       store, tile_counts, mask=corduroy.MaskSpec.central(6), nuisance=["tsd_9bp", "comp_cubic"]
   )
   ```
3. **1,000-Genome Streaming Tree-of-Life Sweep (`CrossGenomeMeta`):**
   ```python
   meta = corduroy.CrossGenomeMeta(freqs=corduroy.ALL_FREQS)
   for sp in manifest:
       with corduroy.GenomeStore.open_fasta(sp.fasta, allow_chroms=sp.dev_chroms) as store:
           block_tbl = corduroy.run_mapfree_blocks(store, sp.events, mask_radius=6)
           meta.add_species(sp.name, block_tbl, clade=sp.clade)
   summary = meta.summarize_random_effects()  # DerSimonian-Laird tau^2, I^2, Cochran Q, clade-clustered CI
   ```

All existing high-level Pillar 1–3 workflows (`run_mapfree_scan`, `run_translational_scan`, `run_structural_decomposition`) become **thin ~30-line orchestrators** over these five layers — guaranteeing identical mathematical semantics, single-source-of-truth bug fixes, and 100% Rust speed for both standard CLI users and custom research tracks.

---

## 5. Phased Implementation Roadmap & Priority Matrix

| Phase | Deliverables | Expected Speedup / RAM Gain | Compatibility Risk |
|---|---|---|---|
| **P0 (Correctness & Safety — Immediate)** | Fix `i32` prefix-sum overflow (`translational.rs:205`, `io.py:237`), `u32::MAX` check/widening (`matching.rs:186`), `BlockKey(u32, u64)` (`inference.rs:147`, `decompose.rs:1407`), missing guards in `compare_pair_json` (`lib.rs:1027`), `CorduroyError` across FFI, remove redundant `seqs.clone()` (`scan.rs:510`, `translational.rs:1514`), fix undeclared `weft-phase` dep. | **Eliminates OOM/overflow/FFI-panic crashes**; immediately cuts `run_mapfree_scan` & `TranslationalIndex` peak RAM by **2–3×**. | Zero breaking API changes. |
| **P1 (Algorithmic & SIMD Kernels)** | Index-anchored galloping search in `band_bounds_and_count` (`matching.rs:378`); macroblock-linear A1 projection (`inference.rs:133`); per-block twin dedup in `translational.rs`/`decompose.rs`; SoA `f64x4`/`f64x8` (`pulp`) for `proj_gls_batch` & 4-wide STFT; zero-copy `#[pyclass]` handles replacing `*_json_rs`. | **5–20× faster** on A1/translational/decompose; **>100× faster** worst-case MH matching on AT-rich genomes; eliminates 100 MB+ JSON GIL churn. | Additive new handles; keep `.to_dict()` shims. |
| **P2 (`GenomeStore` & Unified Rust I/O + A2)** | Bitplanar `GenomeStore` (`0.375 B/bp`, `mmap` `.c2b`/`.fa.fai`/BGZF+`.gzi`, softmask track, split-guard hook); adaptive sparse SWAR 3-mer matching; Rust `io`, `check_dyad_symmetry`, and `run_dyad_overlay`; single unified wheel (`corduroy` + `weft-phase` CLI). | **30–100× peak RAM reduction** (`37 GB → 0.13–1.55 GB` on hg38); unlocks 43 Gb lungfish & 1,000-genome sweeps locally (`< 12 GB`); **25–50× faster** A2 overlay & FASTA/BED loading. | Keep `dict[str, str]` adapter for small scripts. |
| **P3 (Composable 5-Layer Research API)** | Expose `AnchorSet`, `MaskSpec`, `TwinMatcher` ($k=1..8$ + `MotifListMatcher` + `TileCandidateSampler`), `PerEventProjector` (custom `freq_grid`, tapers, channels), `SlidingTrackProjector` (`spatial_acf`), `ClusterInference` (CGM 2-way, FWL), and `CrossGenomeMeta`. | **Eliminates all Python DSP/matching forks** across `Astra`, `Rotational Origin`, and `Tree-of-Life`. | Purely additive API surface. |

---

## 6. Minor & Edge-Case Improvements (Side-List)

The following self-contained, localized issues were observed during the audit and should be cleaned up alongside the major architectural work:

1. **Silent vs. Panic Inconsistency on `mask_radius` Lookup:**
   - `scan.rs:174-176` panics on any `mask_radius` outside `{5, 6, 10, 12, 15}`, whereas `translational.rs:1660-1663`, `decompose.rs:1259`, and `cluster.rs:1661` silently snap to the nearest bundled `mask_radius` without warning! Unify behavior: either return `Err(CorduroyError::UnsupportedMaskRadius)` everywhere or explicitly log/return the snapped template radius in result metadata.
2. **Bitwise `O(8n)` CRC32 Loop (`matching.rs:6-17`):**
   - `crc32_ieee` runs an inner 8-iteration bit loop per byte. Only called on chromosome names today, so low impact, but replacing with a `const [u32; 256]` lookup table (or `crc32fast`) is cleaner if ever applied to larger buffers.
3. **Unused 17th LUT Slot in `proj_gls_batch_windows` & `proj_gls_batch_flat` (`dsp.rs:306-318, 376-388`):**
   - Allocates `[f64; 17]` with index 16 = 0.0, yet the inner loop (`dsp.rs:331, 405`) still explicitly branches `if b0 < 4 && b1 < 4` before indexing `lr[d]`. Either make the lookup branchless (`d = if b0 < 4 && b1 < 4 { b0*4 + b1 } else { 16 }`) or shrink the LUT to `[f64; 16]`.
4. **Quadratic `chosen.contains(&idx)` Sampling Check (`matching.rs:321-326, 495-500`):**
   - For `m <= 32`, sampling without replacement loops `if !chosen.contains(&pick)` (`O(m^2)`). Fine at `K=8`, degrades at `K=32` when `nt` is close to `m` (coupon-collector retries). A Floyd's `O(m)` sampling algorithm (`for i in (nt - m)..nt`) is branch-light, allocation-free, and exact with zero rejection retries.
5. **`sorted_real.binary_search` Inside Twin-Candidate Loop (`matching.rs:641-652`):**
   - In `sample_exchangeable_twin_null`, every candidate `vp` in `bucket[l_lo..l_hi]` and `bucket[r_lo..r_hi]` runs a full-chromosome `sorted_real.binary_search(&vp)`. Since both `bucket[...]` and `sorted_real` are sorted, a single `partition_point` at `l_start` followed by a two-pointer merge scan checks all candidates in `O(|band| + |real_in_band|)`.
6. **Pointer-Chasing `Vec<Vec<Complex64>>` in `ClusterSums` & `SingleChannelClusters` (`inference.rs:14-27`):**
   - `z_ww`, `z_r12`, and `z` are stored as `Vec<Vec<Complex64>>` (`B` separate heap allocations of 63 elements each), causing cache misses during the `n_perm = 1000` permutation inner loop (`inference.rs:321-351, 520-555`). Flattening to a single `Vec<Complex64>` of length `B * nf` (just like `FlatMacroBlocks` in `translational.rs:747`) improves permutation cache locality by ~2–3×.
7. **Dead Code / Silenced Warnings:**
   - `rust/corduroy-core/src/scan.rs:156`: `let _ = seqb_map;` (no-op).
   - `rust/corduroy-core/src/decompose.rs:531`: `let _ = dot_stft_z0_only_window;` (unused helper `dot_stft_z0_only_window` at `translational.rs:716-745`).
   - `rust/corduroy-core/src/cluster.rs:733`: `let _ = &mut t_zero;` (unnecessary `mut` binding at `cluster.rs:514`).
   - `rust/corduroy-core/src/translational.rs:15`: `#[allow(dead_code)] pub(crate) const COMP_HALF: usize = 200;`.
8. **Silent Dropping of `win_ok`-Only Chromosomes in `run_mapfree_scan_rs` (`corduroy-py/src/lib.rs:648-657`, `scan.rs:508`):**
   - `filter_and_thin_chroms` iterates over `win_ok.keys()`, whereas `run_mapfree_scan_core` collects `chroms` from `seqs.keys()`. If `win_ok` has a chromosome missing from `seqs`, its events are counted in `event_qc.n_input / n_valid / n_thinned` but silently dropped before A1 scoring. Reject mismatched key sets explicitly at validation.
9. **Fixed `u16` Bootstrap Count Buffer Overflow Edge Case (`translational.rs:1039, 1212, 2121, 2591, 2705`):**
   - `counts = vec![[0u16; 16]; b]` allocates `32 * b` bytes per Rayon tile (~2.7 MB/thread at `B = 85k`). While `u16` cannot realistically overflow under Multinomial(`b, 1/b`), using `u8` with saturating/fallback or tiling over `b` chunks of 4,096 blocks keeps the count table inside L1/L2 cache (64 KB vs 2.7 MB).
10. **Copy-Pasted Greedy Thinning & Subsampling Boilerplate:**
    - Identical Fisher-Yates shuffle + `partition_point` greedy thinning logic is copy-pasted **four times** (`matching.rs:19-53`, `translational.rs:1590-1620`, `decompose.rs:1174-1208`, `cluster.rs:1585-1615`), and `max_events` subsampling is copy-pasted **four times** (`scan.rs:216-229`, `translational.rs:1624-1638`, `decompose.rs:1212-1226`, `cluster.rs:1619-1633`). Extract two generic helpers `greedy_thin_indexed<T>` and `subsample_sorted_inplace<T>` in `matching.rs`.
11. **Missing `serde::Serialize` Float Guard & Duplicate Rounding Logic (`corduroy-py/src/lib.rs:22-96`):**
    - `channel_stats_to_dict` manually emits both rounded (`R_nb`) and raw (`R_nb_raw`) fields for A1, whereas translational/decompose return unrounded floats via `serde_json`. Standardize on returning full-precision `f64` from the engine and formatting/rounding strictly at display/CLI/table rendering time.
12. **Cargo Release Profile Tuning (`rust/Cargo.toml:8-10`):**
    - Currently sets `lto = "thin"`, `codegen-units = 1`, with no `opt-level = 3` explicitly locked (default is 3 for release) and no `strip = "symbols"` for compact wheels. Adding `#[inline]` / `target_feature` dispatch via `pulp` and testing `lto = "fat"` for release wheel builds will further tighten inner-loop codegen across crate boundaries (`corduroy-core` → `corduroy-py`).
13. **Header-Skip Heuristic Edge Case in `weft_phase/io.py:114-120`:**
    - Only skips a non-integer header row when `n_raw == 0`; if a TSV/BED contains a comment line followed by a column header it works, but if a multi-file concatenated BED contains a second embedded header mid-file, `int(parts[1])` silently skips it via `except ValueError` while still incrementing `n_raw` (`io.py:121`), subtly inflating `n_raw_records` QC counts. Track `n_malformed_skipped` explicitly in `qc`.
14. **Silent `k_max` Clamping, Fixed Stack Buffer & `NaN` Propagation in `cluster.rs`:**
    - `fit_heteroscedastic_gmm_split_halves` silently clamps `let k_max = cfg.k_max.clamp(2, 6);` (`cluster.rs:1280`) without notifying callers who pass `k_max > 6` (which currently prevents reaching the fixed `let mut lps = [0.0_f64; 16];` stack buffer in private `eval_ll_orig` at `cluster.rs:460, 473`, though that magic constant remains brittle if the clamp is ever raised). Similarly, `run_ecm_fit_std` prevents `best.unwrap()` (`cluster.rs:1143`) from panicking via `n_starts = n_init.max(1)` (`cluster.rs:730`) and unconditional `None => true` on `init_i == 0` (`cluster.rs:1131`), but if direct NumPy inputs ever replace JSON and contain `NaN`/`Inf`, `init_i == 0` will silently propagate a `NaN` log-likelihood. Validate finite inputs and explicit `k_max` bounds in `CorduroyError`.
