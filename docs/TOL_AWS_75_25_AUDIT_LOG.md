# Tree of Life AWS 75/25 pre-launch audit log

**28 December 2026 · Codex independent review · [BLOCKING] HOLD**

**O.J.R. should withhold authorisation for any paid EC2 Spot launch, including a benchmark instance.** The proposed confirmation rule can control false positives under explicit conditions. The current plan does not establish those conditions, preserve every prior seal or demonstrate a deployable budget.

This entry records the read-only review of the [master plan](TOL_AWS_75_25_MASTER_PLAN.md), its three engineering blueprints and their six sizing artefacts. The Git baseline was `d20f9d6`. All ten files were untracked at review time. The [snapshot register](#snapshot-register) identifies the versions reviewed. This entry is separate from the formal audit ledger and confers no external audit clearance, unseal permission or spending authority. B1–B13 and W1–W2 are local to this review.

| Area | Finding | Open items |
|---|---|---|
| Standing Rule 2 | Winner’s-curse derivation passes. Error control depends on conditional validity. | B1, W1 |
| #1 Rice MiRiQ | Cohort exclusion and tissue caveat pass. Prior seals and callable denominators remain unresolved. | B2, B3 |
| #2 *Paramecium* Exp B | File deduplication checks pass. The WGD split is simulated. | B4, W2 |
| #3a Sorghum | Sequenced material is pooled M3 tissue. | B5, B6 |
| #3b *C. elegans* | Prior exposure disclosed. Treatment assignments, control groups and centre masks need verification. | B6, B7 |
| #4 *Plasmodium* | Historical Pf reference correction confirmed. Pk assemblies differ. | B8 |
| #5 W22 | Exp A lock unchanged. Leaf and shoot scope is appropriate. | Shared engineering gates |
| Engineering and provenance | Instance catalogue, cost margin, scratch, benchmark and audit trail require correction. | B9–B13 |

## 1. Standing Rule 2

### Winner’s-curse derivation passes

[Master plan §2.2, lines 49–65](TOL_AWS_75_25_MASTER_PLAN.md#L49). With independent standard-normal null scores and exactly 75/25 information weights,

$$
Z_{\rm pool}=\frac{\sqrt{3}}{2}Z_{\rm dev}+\frac12Z_v,
\qquad
P_0(Z_{\rm pool}>Z_{\rm dev}\mid Z_{\rm dev}=z_0)
=\bar\Phi((2-\sqrt3)z_0).
$$

The pointwise probabilities and the integrals over the truncated DEV distribution reproduce the plan’s table.

| DEV threshold | Conditional on equality | Conditional on exceeding threshold |
|---:|---:|---:|
| 1.96 | 29.9729% | 26.6409% |
| 2.24 | 27.4184% | 24.4871% |
| 2.50 | 25.1469% | 22.5455% |
| 3.00 | 21.0743% | 19.0116% |

Keep both pooled-score improvement and pooled significance prohibited as confirmation gates.

### B1 [BLOCKING] Establish conditional validity

[Master plan lines 67–90](TOL_AWS_75_25_MASTER_PLAN.md#L67). Separate chromosomes prevent locus overlap. Shared plants, strains, libraries, batch effects and nuisance estimates can still couple the scores. A bivariate standard-normal null with correlation 0.2 illustrates the problem. Conditional on a DEV score of 3, the chance of a positive vault score exceeding the one-sided critical value is approximately **8.26%**.

Let $A$ be any DEV-measurable promotion event with positive probability, $p_v$ the vault p-value for the frozen signed test and $C$ the event that all confirmation gates pass. The sufficient condition is

$$
P_0(p_v\le u\mid\mathcal F_{\rm dev})\le u.
$$

Because $C$ requires $p_v\le0.025$, the tower property gives

$$
P_0(C\mid A)\le0.025,\qquad
P_0(A\cap C)\le0.025P_0(A)\le0.025.
$$

The predictive-gain and specificity gates can only reduce the rejection probability. Equality for the significance test requires a conditionally uniform p-value. Discrete tests can be conservative.

**Closure evidence.** State the assumption explicitly and justify it for each proposed clustered test and selection process. Demonstrate calibration on DEV with informative plants and blocks under [Steers 145–146](audit/AUDIT_LOG.md#L3603). Restrict claims to the observed panel where required. Specify whether 0.025 applies per frozen claim or across the portfolio and define the promoted family. Keep the one-shot test, frozen sign and no-rescue rule.

### W1 [WORDING] Qualify the power comparison

[Master plan lines 92–113](TOL_AWS_75_25_MASTER_PLAN.md#L92). The one-sided 80% power target is $\mu_v=1.959964+0.841621=2.801585$. At the stated information allocation this implies $\mu_{\rm dev}=4.852488$. The 91- and 182-test sample-size multipliers reproduce at 2.557 and 2.760.

| Full-genome non-centrality | 75/25 joint power | Three-way joint power |
|---:|---:|---:|
| 5.0000 | 49.2% | 12.0% |
| 5.6032 | 68.1% | 22.8% |
| 6.0000 | 78.0% | 31.7% |
| 7.0000 | 92.7% | 56.9% |

Label these as idealised correct-target powers. They omit wrong-target or sign selection, additional gates and unequal information density. The 2.25× event yield and 1.50× sensitivity gain require proportional information. Revisit the weights using eligible opportunities and effective independent units. Report selection bias as a limitation of the gated pooled estimate.

## 2. Public metadata and partition checks

ENA inventories, NCBI chromosome and scaffold reports, relevant BioSample and GEO records, and Zenodo metadata were checked without downloading sequencing files. The chromosome sums below are base-pair balances. Effective information balance remains open.

| Reference | Nuclear or MAC bp | Proposed vault chromosomes | Vault share |
|---|---:|---|---:|
| [Rice IRGSP-1.0](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/) | 373,245,519 | 3, 5, 12 | 25.1588% |
| [Sorghum BTx623](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000003195.3/) | 683,645,045 | 6, 9, 10 | 26.6113% |
| [Worm WBcel235](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002985.6/) | 100,272,607 | I, III | 28.7778% |
| [Pf 3D7](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002765.6/) | 23,292,622 | 2, 3, 9, 12 | 25.0221% |
| [PkA1H1 v1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900162085.1/) | 24,270,815 | 3, 4, 7, 11 | 24.9884% |
| [Paramecium MAC](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000165425.1/) | 72,094,543 | Actual components outstanding | Unverified |
| [Maize W22 v2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001644905.2/) | 2,121,413,640 | Existing three-way partition | Preserved |

### #1 Rice MiRiQ

The [ENA inventory](https://www.ebi.ac.uk/ena/browser/view/PRJDB13293) reproduces the [proposed partition](aws_plan/BLUEPRINT_TIER1_RICE_MIRIQ.md#L48). The recommended rice vault has the smallest GC difference among eligible three-chromosome sets within 0.25 percentage points of 25%.

| Scope | Runs | FASTQ GB |
|---|---:|---:|
| Phase 1 | 266 | 803.027 |
| Phase 2 increment | 215 | 1,149.244 |
| Combined eligible | 481 | 1,952.271 |
| Excluded NIM497–1383 | 887 | 4,893.768 |
| Total | 1,368 | 6,846.039 |

The [MiRiQ Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10799713/) identify NIM497–750 as bulked M2 despite the M1 titles. Keep later releases excluded, including the 17 M1-labelled records in DRA018099. Describe the entire excluded group as pooled M2 **or** later uncertified material. [GSM4698303](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4698303) and [GSM1280538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1280538) support the vegetative tissue caveat. They cannot validate egg-specific positioning.

#### B2 [BLOCKING] Resolve prior seals

The [proposed chromosome table](aws_plan/BLUEPRINT_TIER1_RICE_MIRIQ.md#L115) moves previously sealed vault chromosomes 6 and 9 and validation chromosomes 2, 8 and 11 into DEV. The [existing feasibility record](tol_rice_miriq_feasibility.md#L116) still declares those partitions sealed. Avoiding overlap with prior DEV does not resolve that conflict.

**Closure evidence.** Retain `STOP_AT_INVENTORY` pending an explicit written O.J.R. ruling on registration scope, a superseding lock and a chromosome exposure ledger.

#### B3 [BLOCKING] Enforce the seal before producing outcomes

The [rice workflow](aws_plan/BLUEPRINT_TIER1_RICE_MIRIQ.md#L158) produces and uploads genome-wide candidate calls and depth intervals before filtering chromosomes at merge. A later parser guard cannot protect already materialised vault outcomes.

**Closure evidence.** Demonstrate DEV-only handling before outcome generation, retention and upload. Test that callable eligibility agrees with the calling model for overlapping mates, quality filters and missing genotypes. Separate the one-plant resource benchmark from the multi-plant recurrence check.

### #2 Paramecium Exp B

The [2022](https://www.ebi.ac.uk/ena/browser/view/PRJEB21344) and [2025](https://www.ebi.ac.uk/ena/browser/view/PRJEB64685) projects reproduce 22 DNA runs and 256.377 GB including two submitted-file fallbacks. The [Zenodo record](https://zenodo.org/records/4836464) reports 221,513,697 bytes. Three submitted-MD5 pairs match the [earlier deposit](https://www.ebi.ac.uk/ena/browser/view/PRJEB12406).

| Earlier accession | Retained accession |
|---|---|
| ERR1212639 | ERR2010817 |
| ERR1212640 | ERR2010820 |
| ERR1212638 | ERR2010818 |

#### B4 [BLOCKING] Construct the actual WGD partition

The [sizing script](../investigations/tree_of_life/aws_plan_paramecium_sizing.py#L377) groups 697 length-ranked scaffolds into artificial pairs, quartets and octets. This tests partition granularity. It cannot bound the largest actual connected component or establish the independent-unit floor. The projected 33,698 DEV IESs are raw loci. The [B0 read-sharing proposal](aws_plan/BLUEPRINT_TIER1_PARAMECIUM_EXPB.md#L105) also makes partition construction depend on processing before the partition is locked.

**Closure evidence.** Supply the genuine component graph, giant-component policy, hashed membership manifest, cross-partition leakage check and effective independent-unit count. Resolve the B0 dependency before processing. Keep developing-MAC PGM co-depletion density controls separate from WGS retention.

#### W2 [WORDING] Distinguish file duplication from biological reuse

No matching submitted or FASTQ MD5s appeared between the 2022 and 2025 deposits. Different hashes cannot establish independent biology. [Singh 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11789628/) explicitly reused [Singh 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9670198/) ISWI1-KD data as a positive control. Preserve the two-replicate primary and single-replicate ICOP limitations.

The [reuse counter](../investigations/tree_of_life/aws_plan_paramecium_sizing.py#L262) uses submitted MD5s only and prints a fixed verdict. Derive the verdict from both hash inventories and flag missing evidence.

### #3a Sorghum

#### B5 [BLOCKING] Correct the biological sampling unit

The [blueprint](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L66) describes homozygous M4 individuals. The DNA Sample Preparation section of [Jiao et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4981137/) identifies pooled leaf tissue from **20 M3 plants per family**. The M4 label describes the resource.

[PRJNA295938](https://www.ebi.ac.uk/ena/browser/view/PRJNA295938) has 256 runs and 1,733.372 GB. [PRJNA297450](https://www.ebi.ac.uk/ena/browser/view/PRJNA297450) has 600 runs from 586 BioSamples. All eight [MNase BioSamples](https://www.ebi.ac.uk/ena/browser/view/PRJNA952350) identify BTx623, with four controls and four PEG treatments.

**Closure evidence.** Revise the ascertainment model, allele fractions, callable denominators, independent units and benchmark acceptance criteria for pooled sampling. Reconcile runs to biological samples in the optional cohort.

#### B6 [BLOCKING] Remove blanket recurrence censoring in Sorghum and worm

The [Sorghum](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L72) and [worm](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L108) plans exclude every variant observed in at least two lines. That recreates the singleton restriction Standing Rule 1 seeks to remove.

**Closure evidence.** Define how the analysis distinguishes shared ancestry and mapping artefacts from genuine recurrence. Demonstrate retention of genuine repeated events and consistent opportunity accounting.

### #3b C. elegans

The [Track-5 exposure disclosure](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L89) and frozen PATC thresholds agree with the [earlier implementation](../pilot/track5_stage_and_qc.py#L259). The strain prefixes in [PRJNA176266](https://www.ebi.ac.uk/ena/browser/view/PRJNA176266) yield 732 and 260 strains, 3,251 runs and 1,478.404 GB.

#### B7 [BLOCKING] Verify treatments, controls and centre masks

- [Thompson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3787271/) report 737 EMS strains and approximately 90% GC→AT substitutions. Reconcile the five-strain difference against strain-level treatment records and justify or revise the proposed purity gate above 95%.
- [GSE20136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20136) includes naked DNA, germlineless adults, germline-containing adults, embryos and XO larvae. Keep controls and developmental stages separate.
- Freeze explicit chromosome-centre intervals independently of the PATC thresholds. Document the eligible opportunity balance after applying both masks. Preserve the prior UV exposure disclosure and the prespecified PATC-rich arm control.

### #4 Plasmodium

The [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1616486) confirms PlasmoDB 6.1. The [reference assembly history](https://pmc.ncbi.nlm.nih.gov/articles/PMC6484455/) documents the chromosome 7/8 correction in version 3. The [Pf-only physical-anchor restriction](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L125) is appropriate. No remapping or alignment validation was performed. Public metadata reproduce the [Pf](https://www.ncbi.nlm.nih.gov/bioproject/276079) and [Pk](https://www.ebi.ac.uk/ena/browser/view/PRJNA1116591) inventory totals of 118.347 and 175.573 GB.

#### B8 [BLOCKING] Separate the Pk reference identities

The [proposed Pk split](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L145) uses PkA1H1 v1. [Zenodo 13845107](https://zenodo.org/records/13845107) describes PkA1HT as a separate, larger assembly with 18 sequences, including two unordered contigs. The 24.9884% calculation applies only to the named NCBI assembly. The [umbrella deposit](https://www.ebi.ac.uk/ena/browser/view/PRJEB31716) includes multiple strains, and the longitudinal inventory contains technical repeats.

**Closure evidence.** Resolve reference identity and study provenance before certifying the partition or independent replicate counts. This assessment covers public metadata and statistical validity only.

### #5 W22 bridge and Exp A

The [W22 scope](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L155) passes. [PRJNA407954](https://www.ebi.ac.uk/ena/browser/view/PRJNA407954) contains four shoot DNS libraries totalling 56.768 GB. [PRJNA709664](https://www.ebi.ac.uk/ena/browser/view/PRJNA709664) contains two eligible W22 leaf ATAC libraries totalling 16.854 GB. Keep the aggregate leaf and shoot restriction. No single-site dyad inference for pollen, root or endosperm. Keep optional B73 deferred and limited to the specified Q1 comparison.

The [Exp A lock](../investigations/tree_of_life/TOL_STAGE0_LOCK.json#L9) matched Git HEAD byte for byte. Its SHA256 was `e31a54e296e971d7a0b4b087e7ef7a0471776a8086b510a770649d80ff44d48d`.

| Existing partition | W22 chromosomes |
|---|---|
| DEV | 1, 4, 7, 10 |
| VAL_DEV | 2, 5, 8 |
| VAULT_FINAL | 3, 6, 9 |

Retain the existing three-way allocation. The nominal 33/33/33 shorthand corresponds to 42.2392% of assembled nuclear chromosome bp in DEV.

## 3. AWS engineering and budget

### B9 [BLOCKING] Replace unavailable instance types

The [AWS instance catalogue](https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/instance-types.html) does not list the C7id family used in all three blueprints. The proposed `c7id.4xlarge`, `c7id.8xlarge` and `c7id.16xlarge` configurations cannot be priced or launched as specified. AWS lists 1,900 GB local storage for [c6id.8xlarge](https://docs.aws.amazon.com/ec2/latest/instancetypes/co.html) and 3,800 GB for [g5.12xlarge](https://docs.aws.amazon.com/ec2/latest/instancetypes/ac.html).

**Closure evidence.** Identify available configurations in each proposed region. Update CPU, RAM, disk and network assumptions and record timestamped price evidence before requesting spending authority.

### Cost reconciliation

The review recalculated 226 arithmetic relationships across the [rice matrix](aws_plan/BLUEPRINT_TIER1_RICE_MIRIQ.md#L207), [Paramecium scenarios](aws_plan/BLUEPRINT_TIER1_PARAMECIUM_EXPB.md#L147) and [combined CPU tables](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L10). They reproduce under the scripts’ assumptions. The following are modelled USD scenarios. No live Spot quotes were obtained.

| Scope | Base or expected | Published 2× or high | Qualification |
|---|---:|---:|---|
| Rice 266, London c6id | 42.78 | 84.20 | 2× compute rate |
| Rice 481, London c6id | 97.15 | 191.55 | 2× compute rate |
| Rice 481, London c7i | 80.57 | 155.18 | Scratch unproven |
| Paramecium B0, c6id | 0.93 | 1.85 | Scope conflict |
| Paramecium B2 full, c6id | 8.81 | 17.58 | Concurrent disk use unproven |
| Sorghum core | 32.51 | 43.16 | C7id and insufficient margin |
| Optional Sorghum cohort | 37.65 | 49.98 | C7id and insufficient margin |
| Worm core | 27.75 | 36.88 | C7id and insufficient margin |
| Plasmodium core | 3.39 | 4.50 | Insufficient margin |
| Optional combined raw fallback | 12.32 | 16.36 | C7id and insufficient margin |
| W22 core | 2.21 | 2.92 | Insufficient margin |
| Optional B73 | 96.60 | 195.50 | GPU throughput unbenchmarked |
| Combined #3–5 core | 65.86 | 87.46 | Fails 2× requirement |

### B10 [BLOCKING] Correct the margin and fleet model

The [combined cost model](../investigations/tree_of_life/aws_plan_tier1_others_sizing.py#L430) uses high CPU hourly rates about 1.33× expected. Doubling the expected EC2 rates while retaining modelled storage gives approximately **$130.64** for the #3–5 core bundle before replacing unavailable instances. The expanded $212.43 total is an expected-cost sum. Neither figure is a spending ceiling.

Both fleet models divide setup overhead by node count. Separate shared setup from per-node work and model aggregate ingress limits. For example, 803.03 GB over 12.5 hours of parallel CPU time requires about 17.85 MB/s aggregate ingress. The rice table claims 16 MB/s suffices. The [rice stress calculation](../investigations/tree_of_life/aws_plan_rice_miriq_sizing.py#L885) also retains base-duration EBS costs.

**Closure evidence.** Recalculate wall time, node-hours, storage duration, retries, measured transfer limits and a genuine 2× Spot-rate scenario. Show expected and conservative totals for each optional expansion separately.

### B11 [BLOCKING] Establish benchmark and scratch bounds

- **Rice.** The [2.65× model](../investigations/tree_of_life/aws_plan_rice_miriq_sizing.py#L920) covers compressed FASTQ, BAM and spill. It omits the SRA conversion path described in [NCBI’s storage guidance](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump). Eight simultaneous alignment pipelines also exceed the nominal thread budget when the concurrent sorting and duplicate-marking stages are counted.
- **Paramecium.** A 71 GB single-library estimate cannot establish the [80 GB ceiling](../investigations/tree_of_life/aws_plan_paramecium_sizing.py#L638) at two-library concurrency. B0’s fourth gate requires a second pair outside the stated B0 budget. Separate the resource test from replicate concordance.
- **Combined blueprint.** The scratch check compares supplied estimates with capacity. It does not measure peak disk use. The proposed Sorghum and worm benchmarks bundle three libraries and twelve units respectively. W22’s ATAC test does not establish a bound for the largest DNS library. The optional GPU scope remains unbenchmarked.

**Closure evidence.** Specify one separately authorised first unit per distinct workload. Measure ingress, stage CPU and elapsed time, whole-process peak memory, scratch high-water mark and retained output size. Verify the concurrency limit and reprice before any scale-up. Maintain the local limits in [AGENTS.md §4](../AGENTS.md).

### B12 [BLOCKING] Complete provenance and termination controls

The plans specify secret isolation, but the proposed manifests do not consistently include raw-input SHA256s. ENA MD5s and output hashes alone are insufficient. The [combined shutdown policy](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md#L167) conflates Spot interruption behaviour and guest-initiated shutdown. A shutdown trap alone cannot certify termination. See the [AWS Spot request lifecycle](https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/spot-instances-request-status-lifecycle.html).

**Closure evidence.** Require immutable input, reference, partition and output SHA256 manifests, versioned tools, sanitised logs, verified checkpoints and explicit termination and residual-storage checks. Keep credentials, private cloud identifiers and endpoints outside Git.

## 4. Read-only integrity and disposition

### B13 [BLOCKING] Freeze the reviewed artefacts and bound historical claims

The scoped Git status at the beginning and end of the review showed the same 14 modified tracked files, including Exp A scripts, and an untracked Order 4 pipeline. All ten planning artefacts were also untracked. Their presence does not establish execution. The snapshot cannot certify that earlier work left every tracked file untouched.

The [Paramecium](../investigations/tree_of_life/aws_plan_paramecium_sizing.py#L889), [rice](../investigations/tree_of_life/aws_plan_rice_miriq_sizing.py#L1044) and [combined](../investigations/tree_of_life/aws_plan_tier1_others_sizing.py#L1495) scripts record fixed safety declarations. They do not provide independent execution histories.

| Check | Evidence and scope |
|---|---|
| Paid compute, sequencing downloads, sealed biological data, 10.3 bp outcomes | None during this review |
| Tier-X cohorts | No reopening identified in the three sizing scripts |
| Existing files | No edits during the review. This separate log was requested afterwards. |
| Optimisation safety | All three sources compiled in memory with optimisation enabled and contained zero AST assertions. Runtime guards were not exercised. |
| Secret hygiene | No recognisable credentials or private endpoints found in the ten files. No tracked filenames ending in `.pem`, `.key` or `.env` were found. |
| Biological alignment | No verdict issued. No new Stipulation-S1 plot was required for this metadata review. |

**Closure evidence.** Freeze corrected artefacts in a reviewable commit, isolate unrelated edits, supply provenance for historical assertions and regenerate the tables from the versioned scripts. Preserve Exp A and Tier-X closures. Resolve shared and applicable cohort blockers before seeking written O.J.R. authorisation for a bounded benchmark. Seek separate authorisation for scale-up after measurement.

## Snapshot register

SHA256 digests identify the local planning files at log preparation. The original review used the untracked working tree. Git baseline `d20f9d6` alone cannot reconstruct it.

| Reviewed file | SHA256 |
|---|---|
| [TOL_AWS_75_25_MASTER_PLAN.md](TOL_AWS_75_25_MASTER_PLAN.md) | `75179225680572a4b9b23e33c9a135b4934981e74e061dbea049dc031ccd199e` |
| [BLUEPRINT_TIER1_PARAMECIUM_EXPB.md](aws_plan/BLUEPRINT_TIER1_PARAMECIUM_EXPB.md) | `cd08d4e47d1c79e426450588dc2c1a2a70d0dc5a674502d0a30f46ddfd287819` |
| [BLUEPRINT_TIER1_RICE_MIRIQ.md](aws_plan/BLUEPRINT_TIER1_RICE_MIRIQ.md) | `44c6008452ac214dc693fe33b2adc5367715aeb0efe8979d9b60a8658620741e` |
| [BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md](aws_plan/BLUEPRINT_TIER1_SORGHUM_WORM_PLASMODIUM_W22.md) | `bc9b27eb7ebf2dc08dbd93cab074f6f202154e6d76158f42d6865ecdee930829` |
| [aws_plan_paramecium_sizing.py](../investigations/tree_of_life/aws_plan_paramecium_sizing.py) | `22d3f40e6ba48844b8cc65a29da3554f2bf098723c76c815426020c765d5b177` |
| [aws_plan_rice_miriq_sizing.py](../investigations/tree_of_life/aws_plan_rice_miriq_sizing.py) | `15aa7ccafff6ec00ee2b97d3ba27807351523ba142c96f1b7ca4225928c9d11f` |
| [aws_plan_tier1_others_sizing.py](../investigations/tree_of_life/aws_plan_tier1_others_sizing.py) | `652ae8ec8ec694b33585c641d3625c5622938b38ca4435afb63839e6897096cd` |
| [aws_plan_paramecium_sizing.json](../results/aws_plan_paramecium_sizing.json) | `79f5dc4e0baf1b4cab386319dcfbe93c94aba468c290f5d609ee634729cbc68f` |
| [aws_plan_rice_miriq_sizing.json](../results/aws_plan_rice_miriq_sizing.json) | `832cbd7742bb7899a9d562d894a56b7ee99750ed351fcc5abbae7d32e9d10fd9` |
| [aws_plan_tier1_others_sizing.json](../results/aws_plan_tier1_others_sizing.json) | `d3ef1f3e455a0e743428e4450deb7bd3fcda06d00e07de6a7dac85f9fd1bd081` |
