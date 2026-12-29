# Experiment A (Maize *Mu*) — Pass-40 AWS EC2 Spot Sizing & Execution Spec

> **Scope & Blindness Certification:** All benchmarks below were measured strictly on `DEV` (`chr1, chr4, chr7, chr10`, `E4_gw`, `44,311` active tiles) with **ZERO real `10.3 bp` outcomes computed** (`real_10_3bp_phase_outcomes_computed = false`). Local smoke benchmarks wrote strictly to `/tmp/p40_aws_bench/` (zero canonical `results/tol_exp_a_*.json` files modified).
> **Pricing Qualification:** All AWS USD figures below are **modelled `eu-west-2` (London) Spot estimates** (`~0.35×` published Linux On-Demand base; `~0.70×` conservative `2×` ceiling) consistent with `docs/aws_plan/` conventions. Capture a live timestamped `aws ec2 describe-spot-price-history` quote prior to launching.
> **Governance Gate:** Run **Phase 2 (Order 2 + Order 3)** first on AWS Spot (100% blind — zero real outcomes), confirm all Pass-40 calibration/power/border gates, and ONLY run **Phase 3 (Real Order 4)** after O.J.R. signs the tamper-proof `splits/EXP_A_ORDER4_EXECUTION_LOCK.json`.

---

## 1. Executive Recommendation — AWS EC2 Spot Box (`eu-west-2`)

| Role | Recommended Instance | vCPU / Phys. Cores | RAM | AVX-512 / BLAS | Safe `--workers` (`OMP=1`) | EBS `gp3` | Est. Spot Rate (`eu-west-2`, base / `2×`) | Phase 2 Wall Time (`Order 2 + 3`) | **Phase 2 Total Cost (base / `2×`)** |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| **Primary Recommendation (Fastest / Best Value)** | **`c7a.16xlarge`** *(AMD EPYC 9R14 Genoa, 1:1 physical cores — NO SMT)* | `64` / **`64`** | `128 GiB` | AVX-512 (full 512-bit Zen4) | `48` (Order 2, `~88 GB` peak) / `33` (Order 3, `~50 GB`) | `50 GB` (`DeleteOnTermination=true`) | `$1.15` / `$2.30` /hr | **`~1.6–2.2 h`** (`1.4–2.0 h` O2 + `0.22 h` O3) | **`$1.90–$2.60`** / **`$3.80–$5.20`** |
| **Intel Primary Alternative (Recommended if `c7a` Spot tight)** | **`c7i.16xlarge`** *(Intel Xeon Sapphire Rapids)* | `64` / `32` | `128 GiB` | AVX-512 + AMX | `32` (Order 2, `~60 GB` peak) / `32` (Order 3, `~48 GB`) | `50 GB` | `$1.08` / `$2.16` /hr | **`~2.1–2.9 h`** (`1.9–2.7 h` O2 + `0.22 h` O3) | **`$2.30–$3.20`** / **`$4.60–$6.30`** |
| **Budget / Mid-Size Option** | **`c7i.8xlarge`** | `32` / `16` | `64 GiB` | AVX-512 + AMX | `16` (Order 2, `~32 GB` peak) / `16` (Order 3, `~25 GB`) | `50 GB` | `$0.54` / `$1.08` /hr | `~4.0–5.5 h` (`3.8–5.3 h` O2 + `0.25 h` O3) | `$2.20–$3.00` / `$4.40–$6.00` |
| **Phase 3 Dedicated Box (Post-Lock Real Order 4 ONLY)** | **`c7i.4xlarge`** *(or reuse `c7i.8xlarge`)* | `16` / `8` | `32 GiB` | AVX-512 + AMX | Single-proc `OMP_NUM_THREADS=8` (`~3.5 GB` peak) | `50 GB` | `$0.27` / `$0.54` /hr | **`~1.0–1.5 h`** (Phase 3 ONLY) | **`$0.30–$0.45`** / **`$0.60–$0.85`** |

- **Why `c7a.16xlarge` (or `c7i.16xlarge`) wins for Phase 2:** Order 2 (`7` scenarios × `N=160` across all 4 masks + 3 Oracles + `60` boundary refits) is embarrassingly parallel across draws with **~61–85 CPU-hours** of total work (~15–21 h locally on 4 workers, far above our 1-h workstation cap). Because `c7a.16xlarge` provides **`64` physical Zen4 cores (zero SMT contention)** with `128 GiB` RAM, running `--workers 48 --max-draws-per-worker 4` completes **BOTH Order 2 AND Order 3 in `~1.6–2.2 hours` for `~$2–$3` Spot** (`< $6` even under a `2×` Spot surge!).
- **Why `c7i.16xlarge` is the seamless fallback:** If `c7a.16xlarge` Spot capacity in `eu-west-2` is elevated, `c7i.16xlarge` (`32` physical Sapphire Rapids cores, `128 GiB` RAM, `--workers 32`) completes Phase 2 in `~2.1–2.9 hours` for `~$2.30–$3.20` Spot.
- **Total Data Upload Footprint:** **`658.0 MB` (`627.5 MiB`)** — uploads in `< 1 minute`; `50 GB` `gp3` root EBS (`~$0.006/hr`) is more than enough.

---

## 2. Measured Local 1-Unit Timing & Memory Telemetry

All local timings were measured on **AMD Ryzen 9 7900X (`12` physical cores / `24` threads, `15 GiB` WSL2 RAM)** under `python3 -O` (`0` AST `assert` statements, `0` convergence failures).

### 2.1 Order 2 — `exp_a_blind_null_calibration.py` (20-Col, 4 Masks, Full `44,311` `DEV` Tiles)

Measured command (writing strictly to `/tmp/p40_aws_bench/`):
```bash
python3 -O investigations/tree_of_life/exp_a_blind_null_calibration.py \
  --smoke-test --n-reps 4 --workers 4 --output-dir /tmp/p40_aws_bench
```

| Stage / Benchmark Unit | Measured Wall Time (`4` workers, `OMP=1`) | CPU-sec / Draw | Peak RSS | Verified Quality Metric |
|---|---:|---:|---:|---|
| W22 FASTA stream (`chr1,4,7,10`) + COW `Z_f0_4` cache (`310.9 MB`) | `19.5 s` (`16.6s + 2.9s`) | — | `1.4409 GB` | `19,429,311` `E4_gw` candidates; `6/6` `.npz` SHA256 OK |
| Step 3 Exact 20-col / `choice_lab` / Steer-180 border parity | `3.84 s` | — | `1.4409 GB` | `X_err = 0.0`, `chord_vs_pipe = 8.80e-11`, `chord_vs_cl = 4.04e-11`, `border_err = 6.00e-12` |
| Step A Population Bias Audit (`20-col` vs `18-col`, `44,311` tiles × `4` masks) | `220.74 s` (`3.68 min`) | — | `1.4409 GB` | **`E31 ±10` bias: `1.01126` (18-col) -> `1.00013` (`Ez=+0.05`, 20-col)** |
| Step 5 Pooled 20-col fold nulls + 4-mask ortho | `199.48 s` (`3.32 min`) | — | `1.4409 GB` | All 4 families converged (`gmax <= 3.91e-8`) |
| `Benchmark_Null_S1` (`N=4`, 4 masks, non-border) | `97.79 s` (`24.45 s/draw`) | **`97.8 s/draw`** | `1.4409 GB` | `0/4` Col 1–5; `0` conv fails; `4/4` archived |
| `Benchmark_Mix_1p02_0p03` (`N=4`, 4 masks, Steer-180 border gate) | `337.82 s` (`84.45 s/draw`) | **`337.8 s/draw`** | `1.4409 GB` | Col 1–4 `4/4` (`OR=1.0663`), **Col 5 `0/4`** (`4/4 FAIL_BORDER_ARTEFACT`, `or_corr=1.0187`, `art_share=0.712`) |
| `Benchmark_Noisy_SingleBorder_60pct` (`N=4`, 4 masks, Steer-180 border gate) | `357.21 s` (`89.30 s/draw`) | **`357.2 s/draw`** | `1.4409 GB` | Col 1–4 `4/4` (`OR=1.0467`), **Col 5 `0/4`** (`4/4 FAIL_BORDER_ARTEFACT`, `art_share=1.040`) |
| Steer-185 Exact Seed Replay (2 full-scale draws) | `~14 s` | `~7 s/draw` | `1.4409 GB` | **`max_steer185_replay_diff = 3.9e-08`** (`< 1e-6` verified!) |

- **Production Order-2 Total Work (`N = 160` per scenario, all 4 masks):**
  - `3` non-border nulls (`Null_S1`, `Null_S2`, `Null_E31`): `480` draws × `75–98 CPU-s` (batched `4–5` draws/worker amortizes tile streaming `~25%`) = **`10.0–13.1 CPU-h`**.
  - `4` border-gate scenarios (`Null_Border_Sym`, `Null_Border_Asym`, `Mix_1p02_0p03`, `Noisy_SingleBorder_60pct`): `640` draws × `245–348 CPU-s` = **`43.6–61.9 CPU-h`**.
  - `3` Broken Oracles (`N=100` each) + `60` Steer-185 boundary refits + Step A/5 setup: **`~7.2–9.7 CPU-h`**.
  - **Total Order-2 CPU-hours:** **`~61–85 CPU-h`** (`~1.4–2.0 h` wall-clock on `c7a.16xlarge` `--workers 48`, or `~1.9–2.7 h` on `c7i.16xlarge` `--workers 32`).
- **Memory Scaling:** Parent holds `~1.44 GB` read-only COW-shared cache (`tile_seq_packed`, `Z_f0_4`); each forked worker adds `~1.0–1.5 GB` private RSS at `--max-draws-per-worker 4–5` (conservative budget **`1.8 GB/worker`** -> `48 × 1.8 + 1.5 = ~88 GB < 128 GiB`!).

### 2.2 Order 3 — `exp_a_blind_power_waterfall.py` (20-Col, 3 Tails `{0.0, 0.5, 1.0}`, Full `44,311` `DEV` Tiles)

Measured command (writing strictly to `/tmp/p40_aws_bench/`):
```bash
python3 -O investigations/tree_of_life/exp_a_blind_power_waterfall.py \
  --smoke-test --n-reps 4 --masks 10 --tails 0.0,0.5,1.0 --workers 4 --output-dir /tmp/p40_aws_bench
```

| Stage / Benchmark Unit | Measured Wall Time (`4` workers, `OMP=1`) | Peak RSS | Verified Quality Metric |
|---|---:|---:|---|
| FASTA cache + FFT `z_f0` + 4-mask / 20-col parity | `14.9 s` | `1.459 GB` | `< 1e-13` parity, `mut_err = 0.0`, `6/6` `.npz` SHA256 OK |
| Pooled 20-col baselines (`tail = 0.0`, `0.5`, `1.0` via `pipe.fit_order4_null_batch`) | `124.97 s` / `127.88 s` / `127.72 s` (`~2.1 min` each) | `1.5727 GB` | Converged in `3–4` iters (`grad <= 4.54e-10`) |
| Step 7 (`11` smoke scenario units × `4` cohorts across `4` workers) | **`90.88 s` wall** (`26.7–32.1 s` per unit, `ev = 0.5–0.8 s`) | `1.1045 GB` / worker | **`44/44` archived, `0` conv fails**; `OR=1.05` passes `4/4` Col 1–5 across **ALL 3 tails (`0.0`, `0.5`, `1.0`)**; `arm_S`, `Mix_1p02_0p03`, `Noisy_SB_60pct` blocked `0/4` (`FAIL_BORDER_ARTEFACT`); `Noisy_SB_25pct` passes `4/4`! |
| Step 8 Verbatim 20-col `exp_a_order4_pipeline.py` check (`100` tiles) | `5.78 s` | `1.5727 GB` | `4/4` archetypes verified verbatim |

- **Production Order-3 Total Work (`R = 100`, all `4` masks `{10,7,8,15}`, all `3` tails `{0.0,0.5,1.0}`):**
  - `4` pooled 20-col baselines (`tail=0.0`, `0.5`, `1.0`, plus `jitter_pm2`): `~8.5 min` single-process (`OMP=1` when `--workers > 1`; `~5–6 min` on Sapphire Rapids/Genoa).
  - `33` independent scenario units (`21` at `tail=0.0` incl. all Steer-180 mixtures `1.01+0.02 / 1.02+0.03 / 1.03+0.05` & noisy single-border `25%/60%/75%/sparse` + `6` at `tail=0.5` + `6` at `tail=1.0`): at `R=100`, each unit takes `~70–140 s` on 1 worker (`~1.2–1.5 GB` private RSS per worker).
  - Across `--workers 32` (`c7i.16xlarge`) or `--workers 33` (`c7a.16xlarge`), all `33` units execute in **1–2 parallel waves (`~2.5–4.5 min` wall-clock)** -> **Total Order-3 wall time `~12–14 min` (`~0.22 h`), peak RAM `~48–52 GB < 128 GiB`!**

### 2.3 Phase 3 — Real Order 4 (`exp_a_order4_runner.py`, Measured by `@build-order4-runner` in `#224`)

Measured on `959` concordant tiles (`420,447` cands) / `2,603` union tiles (`1,140,114` cands), `OMP_NUM_THREADS=4`, `n_boot=2000`:
- `cv_m3_1mask = 18.68 s`, `union_border_1mask = 12.26 s`, `gates_2000boot = 0.04 s`, `1_sec_ep = 10.19 s`, `bench_peak_rss = 1.814 GB`.
- **Projected full real `DEV` (`44,311` concordant / `~100k` union tiles):**
  - Local 4 threads: `89.0 min` (4 primary masks) + `91.0 min` (7 secondary endpoints + Steer-183 depth/tissue breakdowns) + `3.1 min` (W22 FASTA load) = **`~183.1 min` (`~3.05 h`, peak RAM `~2.5–3.5 GB`)**.
  - AWS `c7i.4xlarge` / `c7i.8xlarge` (`OMP_NUM_THREADS=8` or `16`, AVX-512 Xeon): **`~1.0–1.5 h` (`~$0.30–$0.85` Spot)**.

---

## 3. Exact Data Upload Footprint

Measured directly on the local workstation (`du -sb`):

| File | Exact Size (Bytes) | Human Size | Transfer Method |
|---|---:|---:|---|
| `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz` | `633,869,526` | `604.5 MiB` | `rsync` to AWS |
| `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt` | `17,095` | `16.7 KiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_border_strata.npz` | `5,772,986` | `5.51 MiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_eligibility_chr1.npz` | `5,393,789` | `5.14 MiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_eligibility_chr4.npz` | `4,657,273` | `4.44 MiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_eligibility_chr7.npz` | `3,211,904` | `3.06 MiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_eligibility_chr10.npz` | `2,707,704` | `2.58 MiB` | `rsync` to AWS |
| `dev_opportunity_v2/dev_events_common_contract.npz` | `2,373,509` | `2.26 MiB` | `rsync` to AWS |
| `results/tol_exp_a_blind_opportunity.json` | `219,106` | `214.0 KiB` | Tracked in Git (`git pull`) |
| **Total External `rsync` Upload Payload** | **`658,003,786`** | **`627.5 MiB` (`0.658 GB`)** | **`< 1 min` upload** |

*(Also `rsync` the untracked frozen compiled Corduroy extension `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` [`~1 MB`, SHA256 `68a1a948...`] if not built in the AWS image so `tol_guard` SHA256 verification passes identically.)*

---

## 4. Reproducible AWS EC2 Spot Execution Runbook (Copy-Paste Ready)

> **Security Rule:** Keep `.pem` keys and instance IPs strictly in local environment variables (`AWS_KEY`, `AWS_HOST`) — NEVER commit them to the repo. Launch one-shot Spot requests (`Type=one-time`, `InstanceInitiatedShutdownBehavior=terminate`, `InstanceInterruptionBehavior=terminate`, root `50 GB` `gp3` `DeleteOnTermination=true`).

### Step 0 — Live Spot Price Quote (Local Workstation)
```bash
aws ec2 describe-spot-price-history \
  --region eu-west-2 \
  --instance-types c7a.16xlarge c7i.16xlarge c7i.8xlarge c7i.4xlarge \
  --product-descriptions "Linux/UNIX" \
  --start-time "$(date -u -d '2 hours ago' +%Y-%m-%dT%H:%M:%SZ)" \
  --query 'SpotPriceHistory[*].[InstanceType,AvailabilityZone,SpotPrice,Timestamp]' \
  --output table
```

### Step 1 — Upload Data & Frozen Extension (`0.66 GB`, Local Workstation)
```bash
export AWS_KEY=~/.ssh/your-aws-key.pem
export AWS_HOST=ubuntu@<EC2_PUBLIC_IP>

# Create identical canonical path layout on EC2 (or symlink /home/oliver/data -> /home/ubuntu/data)
ssh -i "$AWS_KEY" "$AWS_HOST" 'sudo mkdir -p /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2 /home/oliver/code && sudo chown -R $USER:$USER /home/oliver'

# Upload W22 v2 FASTA + assembly report + 6 .npz caches (627.5 MiB total)
rsync -avP -e "ssh -i $AWS_KEY" \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt \
  "$AWS_HOST:/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/"

rsync -avP -e "ssh -i $AWS_KEY" \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/ \
  "$AWS_HOST:/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/"
```

### Step 2 — Clone Repo & Environment Setup (On AWS EC2 Box)
```bash
cd /home/oliver/code
git clone https://github.com/OliverJRimington/weft-phase.git && cd weft-phase
git pull origin main

# Sync the exact frozen Corduroy .so (from local workstation in a second terminal):
# rsync -avP -e "ssh -i $AWS_KEY" \
#   /home/oliver/code/weft-phase/rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so \
#   "$AWS_HOST:/home/oliver/code/weft-phase/rust/corduroy-py/python/corduroy/"

# Install Python 3.12 + scientific stack (Ubuntu 24.04 AMI ships Python 3.12 natively!)
python3 -m venv ~/venv_p40 && source ~/venv_p40/bin/activate
pip install --upgrade pip numpy scipy matplotlib
python3 -O -m unittest tests/test_choice_projector.py tests/test_choice_likelihood.py tests/test_exp_a_order4_pipeline.py
```

### Step 3 — Run Phase 2: Full Production Order 2 + Order 3 (100% Blind, On AWS EC2 Box)

> **CRITICAL BLAS PINNING:** When `--workers > 1`, ALWAYS pin `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1` (also enforced automatically inside both scripts before `import numpy`) to eliminate BLAS oversubscription and `fork()` deadlocks!

```bash
source ~/venv_p40/bin/activate
cd /home/oliver/code/weft-phase
mkdir -p /home/oliver/aws_out_phase2

# Choose workers for your box:
#   c7a.16xlarge (64 phys cores, 128 GiB): CAL_W=48, CAL_BATCH=4, PWR_W=33
#   c7i.16xlarge (32 phys cores, 128 GiB): CAL_W=32, CAL_BATCH=5, PWR_W=32
#   c7i.8xlarge  (16 phys cores,  64 GiB): CAL_W=16, CAL_BATCH=5, PWR_W=16
export CAL_W=48 CAL_BATCH=4 PWR_W=33

# 3a. Full Production Order 2 (20-col, 7 scenarios x N=160, all 4 masks, 3 Oracles N=100, 60 Steer-185 refits)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_blind_null_calibration.py \
    --n-draws 160 \
    --n-oracle-draws 100 \
    --n-refit-target 60 \
    --workers "$CAL_W" \
    --max-draws-per-worker "$CAL_BATCH" \
    --masks 10,7,8,15 \
    --output-dir /home/oliver/aws_out_phase2 \
  2>&1 | tee /home/oliver/aws_out_phase2/order2_calibration.log

# 3b. Full Production Order 3 (20-col, R=100, 3 tails 0.0/0.5/1.0, all 4 masks, all Steer-180 mixtures & noisy SB)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_blind_power_waterfall.py \
    --n-reps 100 \
    --n-boot-spec 200 \
    --workers "$PWR_W" \
    --masks 10,7,8,15 \
    --tails 0.0,0.5,1.0 \
    --output-dir /home/oliver/aws_out_phase2 \
  2>&1 | tee /home/oliver/aws_out_phase2/order3_power_waterfall.log
```

### Step 4 — Optional Phase 3: Real Order 4 (ONLY After O.J.R. Signs `splits/EXP_A_ORDER4_EXECUTION_LOCK.json`)
```bash
# DO NOT RUN until Phase 2 clears Fable Pass 41 and O.J.R. commits splits/EXP_A_ORDER4_EXECUTION_LOCK.json!
# Single-process BLAS-parallelized run (~1.0-1.5 h on c7i.4xlarge/c7i.8xlarge, peak RAM ~2.5-3.5 GB):
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_order4_runner.py \
  2>&1 | tee /home/oliver/aws_out_phase2/order4_real_dev.log
```

### Step 5 — Pull Artifacts Back & Verify Clean Termination (Local Workstation)
```bash
# Download Phase 2 artifacts to local results/ and docs/
rsync -avP -e "ssh -i $AWS_KEY" \
  "$AWS_HOST:/home/oliver/aws_out_phase2/tol_exp_a_null_calibration.json" \
  "$AWS_HOST:/home/oliver/aws_out_phase2/fig_tol_exp_a_blind_null_calibration.png" \
  "$AWS_HOST:/home/oliver/aws_out_phase2/tol_exp_a_power_waterfall.json" \
  "$AWS_HOST:/home/oliver/aws_out_phase2/fig_tol_exp_a_power_waterfall.png" \
  /home/oliver/code/weft-phase/results/

rsync -avP -e "ssh -i $AWS_KEY" \
  "$AWS_HOST:/home/oliver/aws_out_phase2/tol_exp_a_power_waterfall.md" \
  /home/oliver/code/weft-phase/docs/

# Terminate instance & verify ZERO lingering instances or orphaned EBS volumes
aws ec2 terminate-instances --region eu-west-2 --instance-ids "$INSTANCE_ID"
aws ec2 describe-instances --region eu-west-2 --instance-ids "$INSTANCE_ID" --query 'Reservations[*].Instances[*].[InstanceId,State.Name]' --output table
aws ec2 describe-volumes --region eu-west-2 --filters Name=status,Values=available --query 'Volumes[*].[VolumeId,Size,State]' --output table
```
