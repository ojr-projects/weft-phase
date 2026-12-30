# Experiment A (Maize *Mu*) — AWS EC2 Sizing & Execution Spec (Pass-41 Steer-193/199/201 Revision)

> **SUPERSEDED BY COMPLETED ORDER-4 RESULT (`9469830` / Claude Opus 5.6 Pass 43 `8d77581`, 2026-12-30):** Phase 3 (single-shot real `DEV` Order 4) is **NO LONGER UNRUN** — it was executed locally overnight inside `tmux` (`12` threads, wall `9:56:02`, `EXIT_CODE = 0`, archived log [`results/logs/tol_exp_a_order4_real_dev_run_20261230.log`](../results/logs/tol_exp_a_order4_real_dev_run_20261230.log)) and confirmed by Claude Opus 5.6 Pass 43 (`8d77581`) as **`FAIL` (`FAIL_NO_OOF_GAIN`) — Experiment A (`DEV`) CLOSED as a verified negative finding** (`VAL_DEV` & `VAULT_FINAL` remain sealed; repeat runs permanently blocked by [`results/tol_exp_a_order4_run_receipt.json`](../results/tol_exp_a_order4_run_receipt.json)). Retained below as the historical execution/sizing record. See [`docs/tol_exp_a_order4_real_dev_report.md`](tol_exp_a_order4_real_dev_report.md).
> **Historical Scope & Blindness Certification (Pre-Run):** All sizing benchmarks below were measured strictly on `DEV` (`chr1, chr4, chr7, chr10`, `E4_gw`, `44,311` primary active tiles; `105,405` full-union tiles across concordant $\cup$ left-only $\cup$ right-only $\cup$ secondary endpoints) prior to Order 4 execution.
> **Pricing Qualification:** All AWS USD figures below are **modelled `eu-west-2` (London) estimates** (Spot `~0.35×` published Linux On-Demand base / `~0.70×` conservative `2×` ceiling for blind Phase 2; **strictly 100% On-Demand pricing for single-shot Phase 3 Order 4**). Capture live pricing via `aws ec2 describe-spot-price-history` (Phase 2) or AWS On-Demand pricing before launching.
> **Governance Gate (Steer 193 [BLOCKING]):**
> - **Phase 2 (Order 2 + Order 3, 100% blind — COMPLETED at commit `aa91bbe`):** Spot instances were safe because blind calibration/power sweeps are repeatable.
> - **Phase 3 (Single-Shot Real Order 4 — COMPLETED LOCALLY at commit `9469830` / Pass 43 `8d77581`):** **NEVER use one-time Spot instances** and **NEVER use `DeleteOnTermination=true`**! Executed via Option B (local workstation in persistent `tmux`, `12` threads, `9:56:02`, peak RSS `3.025 GB`) after O.J.R. signed `splits/EXP_A_ORDER4_EXECUTION_LOCK.json` (`bf994f1`).

---

## 1. Executive Recommendation — Phase 2 (Spot, Complete) vs. Phase 3 (On-Demand / Local ONLY)

| Role | Recommended Instance & Purchasing Model | vCPU / Phys. Cores | RAM | AVX-512 / BLAS | Safe Concurrency | EBS `gp3` | Est. Rate (`eu-west-2`) | Wall Time Budget | **Total Est. Cost** |
|---|---|---:|---:|---|---|---|---:|---:|---:|
| **Phase 2 Primary (Blind O2+O3, Complete)** | **`c7a.16xlarge` Spot** *(AMD EPYC 9R14 Genoa, 1:1 phys cores)* | `64` / **`64`** | `128 GiB` | AVX-512 (Zen4) | `--workers 48` (O2) / `33` (O3), `OMP=1` | `50 GB` (`DeleteOnTermination=true`) | `$1.15` / `$2.30` /hr Spot | `~1.6–2.2 h` | `$1.90–$2.60` (`$3.80–$5.20` `2×`) |
| **Phase 2 Intel Fallback (Used at `aa91bbe`)** | **`c7i.16xlarge` Spot** *(Intel Xeon Sapphire Rapids)* | `64` / `32` | `128 GiB` | AVX-512 + AMX | `--workers 32`, `OMP=1` | `50 GB` (`DeleteOnTermination=true`) | `$1.08` / `$2.16` /hr Spot | `~4.05 h` measured (`216.7m` O2 + `26.5m` O3) | `~$4.40` Spot |
| **Phase 3 Single-Shot Order 4 — Option A (AWS On-Demand, Recommended)** | **`c7i.8xlarge` On-Demand** *(or **`c7i.4xlarge` On-Demand** — **NEVER Spot!**)* | `32` / `16` *(or `16` / `8`)* | `64 GiB` *(or `32 GiB`)* | AVX-512 + AMX | Single-proc `OMP_NUM_THREADS=8` (`~2.0–3.5 GB` peak RSS) | **`50 GB` Persistent (`DeleteOnTermination=false`)** | `~$1.61/hr` (`c7i.8xl`) / `~$0.80/hr` (`c7i.4xl`) **On-Demand** | **`~5–10 h` honest budget** *(see §2.3)* | **`~$8–$16`** (`c7i.8xl`) / **`~$4–$8`** (`c7i.4xl`) |
| **Phase 3 Single-Shot Order 4 — Option B (Local Workstation)** | Local WSL2 Ryzen 9 7900X *(zero cloud risk, zero transfer)* | `12` phys / `24` thr | `15 GiB` WSL2 | AVX-512 (Zen4) | Single-proc `OMP_NUM_THREADS=4` (`~2.0–3.5 GB` peak RSS) | Local NVMe (persistent) | `$0.00` | **`~5–10 h` honest budget** *(local 1-unit est. `3.05 h`, Opus Part D extrap. `5–10 h`)* | **`$0.00`** |

- **Why Phase 3 MUST NEVER use Spot (Steer 193 [BLOCKING]):** Real Order 4 is a **single-shot, receipt-locked confirmatory run**. A one-time Spot interruption with `DeleteOnTermination=true` would simultaneously destroy the partial results, the `.npz` evidence archive, the checkpoints, and the `"started"` receipt. Using **On-Demand** (`c7i.4xlarge` or `c7i.8xlarge`) with a **persistent EBS volume (`DeleteOnTermination=false`)** and continuous background `rsync` eliminates single-shot data loss for `$4–$16` total (or `$0` locally).
- **Exact Outer-Tile Note (Steer 201):** On real `DEV`, **`52%` of single-border tiles (`52.22%` left-only, `52.27%` right-only) holding `17%` of their events (`16.98%` left-only, `16.95%` right-only)** lie outside the `44,311` primary concordant tiles (total full union = `105,405` tiles, `44.91 M` `E4_gw` candidates). Blinded Orders 2 and 3 simulated strictly on the `44,311` primary tiles and did **not** simulate these outer tiles; `exp_a_order4_runner.py` explicitly constructs and fits the full `105,405`-tile union universe for primary Col-5 border gates (`0` unexplained drops) and co-reports the `44,311`-tile concordant-restricted sensitivity.
- **Exact Software Pinning (Steer 199):** The Order-4 execution lock pins and verifies the exact `numpy` and `scipy` versions (`numpy==2.5.5`, `scipy==1.18.1` matching the local Python `3.12.16` `chimera`/`analysis` environment; plus `matplotlib==3.11.2` for Stipulation-S1 rendering). Any version mismatch is **hard-refused** at startup in real mode (`Order4LockTamperError`).
- **Total Data Upload Footprint:** **`658.0 MB` (`627.5 MiB`)** — uploads in `< 1 minute`; `50 GB` `gp3` persistent EBS (`~$0.006/hr`) holds the genome, caches, checkpoints, and all Steer-192 `.npz` evidence files with wide headroom.

---

## 2. Measured Local 1-Unit Timing & Memory Telemetry

All local timings were measured on **AMD Ryzen 9 7900X (`12` physical cores / `24` threads, `15 GiB` WSL2 RAM)** under `python3 -O` (`0` AST `assert` statements, `0` convergence failures).

### 2.1 Order 2 — `exp_a_blind_null_calibration.py` (20-Col, 4 Masks, Full `44,311` `DEV` Tiles — Phase 2 Complete)

Measured local smoke command (writing strictly to `/tmp/p40_aws_bench/`):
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

- **Actual AWS Production Run (`c7i.16xlarge`, `--workers 32`, commit `aa91bbe`):** Completed in `216.68 min` (`3.61 h`), `4,480` archived records, `0` convergence failures.

### 2.2 Order 3 — `exp_a_blind_power_waterfall.py` (20-Col, 3 Tails `{0.0, 0.5, 1.0}`, Full `44,311` `DEV` Tiles — Phase 2 Complete)

Measured local smoke command (writing strictly to `/tmp/p40_aws_bench/`):
```bash
python3 -O investigations/tree_of_life/exp_a_blind_power_waterfall.py \
  --smoke-test --n-reps 4 --masks 10 --tails 0.0,0.5,1.0 --workers 4 --output-dir /tmp/p40_aws_bench
```

- **Actual AWS Production Run (`c7i.16xlarge`, `--workers 32`, commit `aa91bbe`):** Completed in `26.51 min` (`0.44 h`), `8,700` `by_mask` archived records (`+900` sensitivity), `0` convergence failures.

### 2.3 Phase 3 — Real Order 4 (`exp_a_order4_runner.py`, Honest **`~5–10 h`** Runtime Budget — Steer 193 [BLOCKING])

Two independent blind benchmarks inform the Phase-3 runtime budget (peak RSS `~1.6–3.5 GB` in both — well below local `15 GiB` and `c7i.4xlarge` `32 GiB` / `c7i.8xlarge` `64 GiB`):
1. **Builder 1-unit synthetic benchmark (`tests/test_exp_a_order4_runner.py --benchmark`):** Measured on `959` concordant tiles (`420,447` cands) / `2,603` union tiles (`1,140,114` cands), `OMP_NUM_THREADS=4`, `n_boot=2000`: `cv_m3_1mask = 18.68 s`, `union_border_1mask = 12.26 s`, `gates_2000boot = 0.04 s`, `1_sec_ep = 10.19 s`, `peak_rss = 1.814 GB`. Naive linear scaling to `44,311` concordant / `105,405` union tiles projected **`~3.05 h` (`183.1 min`)** locally.
2. **Claude Opus 5.6 Pass-41 Part D 1/10-real-tile benchmark (binding conservative envelope):** Measured on `1/10` of the real `DEV` tiles with synthetic events and 4 threads: one full border check took `136 s` (`~22 min` scaled to full union) and one mask's 5-fold cross-validation took `127 s` (`~21 min` scaled). Across the complete Order-4 suite (**`11` full CVs** = `4` primary masks `±10, ±7, ±8, ±15` + `7` mandatory secondary endpoints, plus **`~16` border fits** = `4` primary union border gates + `1` concordant-restricted sensitivity + `3` read-depth bins + `4` tissues + `5` secondary endpoint border gates, where smaller depth/tissue subsets cost less than full union), Opus extrapolated **`~5–10 h`** (with uncertainty because it scales from `1/10` tiles on a shared host).
3. **Budgeted Wall Time (Replaces Stale `1.0–1.5 h` Estimate):** Budget **`~5–10 hours`** for the complete single-shot Phase-3 Order-4 run (both on AWS On-Demand `c7i.4xlarge` / `c7i.8xlarge` and on the local workstation). Full real input loading & validation (`--validate-only`) takes only **`~25–30 s`** (`peak RSS ~1.6 GB`).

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

## 4. Exact Lock-Creation CLI Command (O.J.R. Sign-Off — Steer 199)

> **DO NOT RUN THIS COMMAND** until Claude Opus 5.6 clears Pass 42 and O.J.R. explicitly authorizes single-shot real `DEV` Order-4 execution!
> There are **NO default values** for `--signer` or `--allow-real-order4-execution` — both MUST be passed explicitly. The lock binds exact SHA256 digests of all 11 locked code files (including `weft_phase/dsp.py`, `weft_phase/analysis.py`, `weft_phase/__init__.py`), all 9 input data files, the frozen Corduroy `.so`, AND the exact installed `numpy` and `scipy` versions (`numpy==2.5.5`, `scipy==1.18.1` in the canonical local Python `3.12` env).

```bash
# Run locally in the exact Python 3.12 environment (e.g. /home/oliver/micromamba/envs/chimera/bin/python3)
# ONLY after Opus Pass-42 clearance and explicit O.J.R. approval:
cd /home/oliver/code/weft-phase
PY=/home/oliver/micromamba/envs/chimera/bin/python3

# Verify exact local NumPy/SciPy versions first (must match AWS venv pin in §5.2!)
"$PY" -c "import numpy, scipy; print('numpy==' + numpy.__version__, 'scipy==' + scipy.__version__)"

# Create tamper-proof lock at splits/EXP_A_ORDER4_EXECUTION_LOCK.json (NO defaults for signer or permission!)
"$PY" -O investigations/tree_of_life/exp_a_order4_runner.py \
  --create-lock \
  --signer "O.J.R." \
  --allow-real-order4-execution true \
  --pre-registration-pass "PASS42_OJR_CLEARED"

# Commit & push the signed lock BEFORE launching Order 4 so local & AWS share the identical git HEAD
git add -- splits/EXP_A_ORDER4_EXECUTION_LOCK.json
git commit -m "O.J.R. sign-off: create tamper-proof Order-4 real DEV execution lock"
git push origin main
```

---

## 5. Phase-3 Single-Shot Real Order-4 Execution Runbook (Steer 193 [BLOCKING] & Steer 198/199)

> **Security Rule:** Keep `.pem` keys and instance IPs strictly in local environment variables (`AWS_KEY`, `AWS_HOST`, `INSTANCE_ID`, `VOL_ID`) — NEVER commit them to the repo.
> **Two Approved Execution Paths for Single-Shot Order 4:**
> - **Option A (AWS On-Demand `c7i.4xlarge` or `c7i.8xlarge`, Persistent EBS `DeleteOnTermination=false`):** Follow Steps 5.1–5.7 below. **NEVER use Spot (`--instance-market-options`) for Phase 3!**
> - **Option B (Local Workstation — AUTHORIZED BY O.J.R. `2026-12-29 23:15Z`, `$0.00`, zero network transfer):** Skip Steps 5.1–5.2 and run Steps 5.3 (`--validate-only`, after lock is signed), 5.5 (`exp_a_order4_runner.py` inside **`tmux`** — mandatory locally too! — with `OMP_NUM_THREADS=12` / `OPENBLAS_NUM_THREADS=12` / `MKL_NUM_THREADS=12` / `NUMEXPR_NUM_THREADS=12` as authorized by O.J.R.), and 5.7 (commit & push receipt + outputs) directly on local disk!
>
> **Pass-42 Runbook & Evidence Notes (`Steer 215`, Commit `8bb2ae6`):**
> 1. **Use `tmux` locally too (mandatory):** A closed terminal or hard kill after the receipt is created leaves only a `"started"` receipt (permanently blocking re-execution), so always run `exp_a_order4_runner.py` inside `tmux` on the local workstation just as on AWS.
> 2. **`--validate-only` requires the signed lock:** `exp_a_order4_runner.py --validate-only` verifies all hashes against `splits/EXP_A_ORDER4_EXECUTION_LOCK.json` and therefore requires the signed lock to exist before running (it exits with ZERO receipt written).
> 3. **Run log is git-ignored (`*.log` in `.gitignore`):** `results/tol_exp_a_order4_checkpoints/order4_real_dev.log` is matched by `*.log` in `.gitignore` while Step 5.5's `find` includes it in `results/tol_exp_a_order4_manifest.sha256`; as a result, a fresh git clone checking `tol_exp_a_order4_manifest.sha256` will report one missing file unless the log is force-staged (`git add -f`) or excluded from the committed manifest.
> 4. **Checkpoint & evidence archival timing/scope:** Cross-validation scores for each mask are saved to `.npz` evidence only **after** that mask's border check completes; and the detection fit is saved as a **summary** only (not full per-candidate arrays).

### Step 5.1 — Launch **On-Demand** Instance with Persistent EBS (`DeleteOnTermination=false`) (Local Workstation)
```bash
# Replace AMI_ID, KEY_NAME, SG_ID, SUBNET_ID with your eu-west-2 Ubuntu 24.04 LTS defaults.
# CRITICAL: NO Spot market options! Root volume uses DeleteOnTermination=false so NO crash
# or accidental termination can ever erase results, .npz evidence, checkpoints, or the receipt!
export AWS_REGION=eu-west-2
export INSTANCE_TYPE=c7i.8xlarge   # or c7i.4xlarge (On-Demand ONLY — NEVER Spot!)

INSTANCE_ID=$(aws ec2 run-instances \
  --region "$AWS_REGION" \
  --image-id "$AMI_ID" \
  --instance-type "$INSTANCE_TYPE" \
  --key-name "$KEY_NAME" \
  --security-group-ids "$SG_ID" \
  --subnet-id "$SUBNET_ID" \
  --instance-initiated-shutdown-behavior stop \
  --block-device-mappings '[{"DeviceName":"/dev/sda1","Ebs":{"VolumeSize":50,"VolumeType":"gp3","DeleteOnTermination":false}}]' \
  --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=weft-phase-order4-ondemand}]' 'ResourceType=volume,Tags=[{Key=Name,Value=weft-phase-order4-persistent-ebs}]' \
  --query 'Instances[0].InstanceId' --output text)

aws ec2 wait instance-running --region "$AWS_REGION" --instance-ids "$INSTANCE_ID"
VOL_ID=$(aws ec2 describe-instances --region "$AWS_REGION" --instance-ids "$INSTANCE_ID" \
  --query 'Reservations[0].Instances[0].BlockDeviceMappings[0].Ebs.VolumeId' --output text)
EC2_IP=$(aws ec2 describe-instances --region "$AWS_REGION" --instance-ids "$INSTANCE_ID" \
  --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
echo "INSTANCE_ID=$INSTANCE_ID  VOL_ID=$VOL_ID  EC2_IP=$EC2_IP"

export AWS_KEY=~/.ssh/your-aws-key.pem
export AWS_HOST="ubuntu@${EC2_IP}"

# Create canonical path layout and upload data (627.5 MiB) + frozen Corduroy .so
ssh -i "$AWS_KEY" "$AWS_HOST" 'sudo mkdir -p /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2 /home/oliver/code && sudo chown -R $USER:$USER /home/oliver'

rsync -avP -e "ssh -i $AWS_KEY" \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt \
  "$AWS_HOST:/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/"

rsync -avP -e "ssh -i $AWS_KEY" \
  /home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/ \
  "$AWS_HOST:/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/"
```

### Step 5.2 — Clone Repo & Pin **Exact** `numpy` / `scipy` Versions Matching the Lock (On AWS EC2 Box)
```bash
cd /home/oliver/code
git clone https://github.com/OliverJRimington/weft-phase.git && cd weft-phase
git pull origin main

# From local workstation (second terminal), upload the exact frozen Corduroy .so:
# rsync -avP -e "ssh -i $AWS_KEY" \
#   /home/oliver/code/weft-phase/rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so \
#   "$AWS_HOST:/home/oliver/code/weft-phase/rust/corduroy-py/python/corduroy/"

# Create Python 3.12 venv and PIN exact versions matching splits/EXP_A_ORDER4_EXECUTION_LOCK.json!
python3 -m venv ~/venv_order4 && source ~/venv_order4/bin/activate
pip install --upgrade pip
pip install "numpy==2.5.5" "scipy==1.18.1" "matplotlib==3.11.2"

# Confirm pinned versions & unit tests pass cleanly under python3 -O
python3 -c "import numpy, scipy, matplotlib; print('numpy:', numpy.__version__, 'scipy:', scipy.__version__, 'matplotlib:', matplotlib.__version__)"
python3 -O -m unittest tests/test_choice_projector.py tests/test_choice_likelihood.py tests/test_exp_a_order4_pipeline.py tests/test_exp_a_order4_runner.py tests/test_plot_exp_a_order4_stipulation_s1.py
```

### Step 5.3 — Pre-Flight `--validate-only` Check (Requires Signed Lock; Zero Receipt Consumed, Zero Outcomes — Steers 198, 215)
```bash
# Run on AWS (inside venv_order4) OR locally AFTER signing splits/EXP_A_ORDER4_EXECUTION_LOCK.json
# and BEFORE launching the single-shot run (`--validate-only` requires the signed lock).
# Verifies: lock signature, all 11 code hashes, all 9 input hashes, exact NumPy/SciPy versions,
# zero unexplained drops, exact counts, 17 plants, 200-kb CV separation, and writes ZERO receipt!
cd /home/oliver/code/weft-phase
python3 -O investigations/tree_of_life/exp_a_order4_runner.py --validate-only
```

### Step 5.4 — Start Continuous Background `rsync` Backup Loop (Local Workstation — Steer 193)
```bash
# Run in a dedicated local terminal BEFORE starting Step 5.5!
# Continuously mirrors the single-shot receipt, atomic checkpoints, Steer-192 .npz evidence
# files, logs, and final JSONs to local disk every 60 seconds as they are written.
export LOCAL_BACKUP_DIR=/home/oliver/code/weft-phase/results/order4_aws_mirror
mkdir -p "$LOCAL_BACKUP_DIR"

while true; do
  date -u +"%Y-%m-%dT%H:%M:%SZ [rsync mirror]"
  rsync -avz --partial -e "ssh -i $AWS_KEY" \
    --include='tol_exp_a_order4*' \
    --include='tol_exp_a_order4_checkpoints/***' \
    --include='order4_evidence/***' \
    --exclude='*' \
    "$AWS_HOST:/home/oliver/code/weft-phase/results/" \
    "$LOCAL_BACKUP_DIR/" || true
  sleep 60
done
```

### Step 5.5 — Execute Single-Shot Real Order 4 Inside `tmux` (Honest Budget: `~5–10 h`, On AWS EC2 Box)
```bash
# Start a detached-safe tmux session so SSH drops CANNOT kill the run (SIGTERM/SIGINT also
# cleanly writes results/tol_exp_a_order4_checkpoints/crash_log.json before exiting).
tmux new -s order4_real

source ~/venv_order4/bin/activate
cd /home/oliver/code/weft-phase
mkdir -p results/tol_exp_a_order4_checkpoints results/order4_evidence

# Single-process BLAS-parallelized run (~5-10 h full suite across 11 CVs + 16 border fits,
# peak RAM ~2.0-3.5 GB). Atomic O_CREAT|O_EXCL receipt is written strictly AFTER full input
# loading & validation succeed and immediately BEFORE the first statistical fit.
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_order4_runner.py \
  2>&1 | tee results/tol_exp_a_order4_checkpoints/order4_real_dev.log

# Render the O.J.R. Stipulation-S1 diagnostic PNG immediately on completion:
python3 -O investigations/tree_of_life/plot_exp_a_order4_stipulation_s1.py \
  --order4-json results/tol_exp_a_order4_real_dev.json \
  --out-png results/fig_tol_exp_a_order4_real_dev.png

# Generate complete remote SHA256 manifest of EVERY Order-4 output, receipt, checkpoint, & .npz evidence file:
(cd /home/oliver/code/weft-phase && \
  find results/tol_exp_a_order4_real_dev.json \
       results/tol_exp_a_order4_stipulation_s1_spec.json \
       results/tol_exp_a_order4_run_receipt.json \
       results/fig_tol_exp_a_order4_real_dev.png \
       results/tol_exp_a_order4_checkpoints \
       results/order4_evidence \
       -type f | sort | xargs sha256sum) > results/tol_exp_a_order4_manifest.sha256
cat results/tol_exp_a_order4_manifest.sha256
```

### Step 5.6 — Hash-Verified Local Copy BEFORE Instance Termination & Volume Cleanup (Local Workstation — Steer 193)
```bash
# 1. Stop the Step 5.4 background rsync loop once Step 5.5 finishes.
# 2. Perform final authoritative rsync of ALL Order-4 outputs, receipt, checkpoints,
#    Steer-192 .npz evidence files, PNG, and SHA256 manifest into local results/:
rsync -avP -e "ssh -i $AWS_KEY" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/tol_exp_a_order4_real_dev.json" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/tol_exp_a_order4_stipulation_s1_spec.json" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/tol_exp_a_order4_run_receipt.json" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/fig_tol_exp_a_order4_real_dev.png" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/tol_exp_a_order4_manifest.sha256" \
  /home/oliver/code/weft-phase/results/

rsync -avP -e "ssh -i $AWS_KEY" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/tol_exp_a_order4_checkpoints/" \
  /home/oliver/code/weft-phase/results/tol_exp_a_order4_checkpoints/

rsync -avP -e "ssh -i $AWS_KEY" \
  "$AWS_HOST:/home/oliver/code/weft-phase/results/order4_evidence/" \
  /home/oliver/code/weft-phase/results/order4_evidence/

# 3. MANDATORY SHA256 VERIFICATION BEFORE TERMINATING ANYTHING!
#    Every single file must report ": OK" (exit status 0). DO NOT terminate if ANY file fails!
cd /home/oliver/code/weft-phase
sha256sum -c results/tol_exp_a_order4_manifest.sha256

# 4. ONLY AFTER sha256sum -c exits 0 (100% OK), terminate the On-Demand instance AND delete the
#    now-detached persistent EBS volume so no orphaned volume charges accrue:
aws ec2 terminate-instances --region "$AWS_REGION" --instance-ids "$INSTANCE_ID"
aws ec2 wait instance-terminated --region "$AWS_REGION" --instance-ids "$INSTANCE_ID"
aws ec2 delete-volume --region "$AWS_REGION" --volume-id "$VOL_ID"

# Verify ZERO lingering instances or orphaned EBS volumes:
aws ec2 describe-instances --region "$AWS_REGION" --instance-ids "$INSTANCE_ID" \
  --query 'Reservations[*].Instances[*].[InstanceId,State.Name]' --output table
aws ec2 describe-volumes --region "$AWS_REGION" --filters Name=status,Values=available \
  --query 'Volumes[*].[VolumeId,Size,State]' --output table
```

### Step 5.7 — Commit & Push the Single-Shot Receipt & Outputs Immediately (Local Workstation — Steer 193)
```bash
# CRITICAL (Steer 193): Commit and push the single-shot receipt IMMEDIATELY so a fresh git
# clone CANNOT re-run Order 4! Verify no staged blob exceeds 50 MB before pushing.
cd /home/oliver/code/weft-phase
find results/tol_exp_a_order4* results/order4_evidence results/fig_tol_exp_a_order4_real_dev.png \
  -type f -size +50M -ls

git add -- \
  results/tol_exp_a_order4_run_receipt.json \
  results/tol_exp_a_order4_real_dev.json \
  results/tol_exp_a_order4_stipulation_s1_spec.json \
  results/tol_exp_a_order4_manifest.sha256 \
  results/fig_tol_exp_a_order4_real_dev.png \
  results/tol_exp_a_order4_checkpoints \
  results/order4_evidence
git commit -m "Order 4 real DEV single-shot execution receipt, results, & hashed .npz evidence archive"
git push origin main
```

---

## 6. Historical Phase-2 Blind Calibration & Power Runbook (Completed at `aa91bbe` — Reference Only)

> **Reference Only:** Phase 2 (`Order 2` + `Order 3`, 100% blind) was already completed on `c7i.16xlarge` Spot and committed at `aa91bbe` (`results/tol_exp_a_null_calibration.json` `2abfd7b6...`, `results/tol_exp_a_power_waterfall.json` `ebfed388...`). Opus Pass 41 confirmed the 3.6 h calibration stands and does NOT need repeating unless Ruling B (Steer 195) detects an outer tail requiring additional band columns.

```bash
# Historical Phase 2 commands (Spot acceptable ONLY for blind repeatable sweeps, OMP=1 pinned):
#   c7a.16xlarge (64 phys cores, 128 GiB): CAL_W=48, CAL_BATCH=4, PWR_W=33
#   c7i.16xlarge (32 phys cores, 128 GiB): CAL_W=32, CAL_BATCH=5, PWR_W=32
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_blind_null_calibration.py \
    --n-draws 160 --n-oracle-draws 100 --n-refit-target 60 \
    --workers 32 --max-draws-per-worker 5 --masks 10,7,8,15 \
    --output-dir /home/oliver/aws_out_phase2

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /usr/bin/time -v python3 -O investigations/tree_of_life/exp_a_blind_power_waterfall.py \
    --n-reps 100 --n-boot-spec 200 \
    --workers 32 --masks 10,7,8,15 --tails 0.0,0.5,1.0 \
    --output-dir /home/oliver/aws_out_phase2
```
