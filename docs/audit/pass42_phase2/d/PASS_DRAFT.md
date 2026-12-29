# Pass 42, Order 4 runner and pipeline (scope cut to three questions)

**Verdict: no blocking finding in the runner or pipeline.**

1. **Old versus new code: same numbers.** aa91bbe and HEAD, each with its own clustered_cv.py, were run through the full runner on six synthetic data sets (positive, negative, null, border artefact, two mixtures; one seed each; masks +-10 and +-15, all four on the positive). About 2,000 shared values per run. Every gate number is identical. Differences: Ruling A turning a border pass into AMBIGUOUS, what follows from it, added fields, changed wording and one reason code, and "meets 1.05" now judged on the corrected OR (Steer 197). An AST comparison shows the fitting code is unchanged.
2. **Documented sequence: works.** In a scratch clone in real mode (data path, expected counts and opportunity JSON swapped for synthetic ones), create-lock, commit, validate-only, run and plot all succeeded. Committing the lock, pre-made output folders and the log file did not cause a refusal. A second run, and a run from a fresh clone holding the committed receipt, were refused.
3. **Saved evidence: complete enough.** My own code recomputed the gates from the .npz files for every mask and endpoint of four runs: 0 mismatches in 558 checks. File hashes match the result and the receipt.

Also done: the real inputs load and validate with the new code (exact counts, no fit, no lock made). SIGTERM and SIGINT leave a crash log; SIGKILL and SIGHUP leave only the "started" receipt.

## New steers (all [WORDING], none needs fixing before the run)
- N1: the P(concordant | detected) logistic fit is saved only as slope, SE and p, so that part of the border gate can be re-read but not re-derived without refitting the locked inputs. Say so.
- N2: the cross-validation scores are saved only after the border check, so a crash during that check loses that mask's scores. They are deterministic, but a rerun needs re-authorisation.
- N3: a thinned-set numerical failure is listed as "gating: False ... do not alter verdict", though the code (exp_a_order4_pipeline.py, compute_order4_verdict) turns a PASS into AMBIGUOUS for it. From reading, not run. The verdict itself is right.
- N4: *.log is git-ignored but is in the runbook's SHA256 manifest, so checking a fresh clone reports one missing file.
- N5: --validate-only needs the signed lock, so it cannot be used before signing.

## Not checked
Mutation tests (written, not run), timing at full size, the -O runner suite (stopped after 8 of 10 passed; the non -O run passed 10/10), a wording review, AWS itself, a forced failure in the verdict step.
Pipeline 26, plotter 5 and outer-band 11 tests pass with and without -O.
Scripts: run.sh, cmp.py, recompute.py, crash.py, realval.py, trace.py; outputs in syn/, crash/, realsim/.
