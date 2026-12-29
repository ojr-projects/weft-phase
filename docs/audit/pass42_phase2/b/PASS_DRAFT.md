# Pass 42, part B: Rulings A and B (scope cut mid-way by the director)
**Verdict: nothing blocking in this part.** Steer 195 KEEP_20COL holds for the shapes tested. Steer 194 code is correct. Two results O.J.R. should see before signing (N1, N2).

## Item 4: tails matching the four observed band values (builder's Order 3 code, real tiles, R=60, +-10 mask, flat within band)
| tail | true 1.05, five gates | plus Ruling A | null: Col 1 | null: all gates |
|---|---|---|---|---|
| observed values | 60/60 | 60/60 | 55/60 | 0/60 |
| far corner A (GC16 hi, WW16 lo, GC26 lo, WW26 hi) | 59/60 | 59/60 | 50/60 | 0/60 |
| far corner B (GC16 lo, WW16 hi, GC26 lo, WW26 hi) | 59/60 | 59/60 | 57/60 | 0/60 |
| corner C (GC16, WW16, GC26, WW26 all hi) | 60/60 | 60/60 | 60/60 | 4/60 |
Corner C is not realistic: GC and WW-SS are about -0.98 correlated within a band (random sequence), so both cannot be 2 SE high together.
Mean null OR 1.009-1.011 (A, B, observed), 1.040 (C). Tails solved on 4,000 tiles by expectation; the same calculation gives the builder's eight sweep shifts within about 8% for the main bands.

## Item 5: Ruling A
- Slope formulas and qL(qC): match exact derivatives to 1e-10 on 2,000 random recovery mixtures. Multiplier rises with qC, so only qC 0.55 ever decides.
- 20,000 random fits through the real classifier: only change is PASS -> AMBIGUOUS (2,800); none otherwise. Sign flip: 0 mismatches. NaN or near-zero concordant slope does not pass. q_hat above qC clamps correctly.
- Limit at real q_hat 0.254: single-border slope may be at most 11.5% below the concordant slope.

## Joint pass rate, true 1.05, no false calls, all five gates + Ruling A
- Archived Order 3 cohorts (L/C 2.07): 97/99/99 of 100.
- Real size with L/C 2.94 (lower recovery, no false calls; own run): **48/60 = 80%** (95% CI 68-88%), 11 AMBIGUOUS, 1 FAIL. Single-border slope deficit 4.7% mean, SD 7.5%, limit 11.5%: predicts 82%.
- Archived 25% false calls: 87 -> 0 of 100.

## Steers
N1 [WORDING] The 94-98% is for the border gate alone in an idealised simulation. State the real-size figure (about 80%, 18% AMBIGUOUS) in the border doc and decision brief; O.J.R.'s trigger is "fewer than 80%", so it is on the line. power_waterfall.md still quotes 0.87 at 25% false calls; under Ruling A it is 0.
N2 [WORDING] Outer tail of the observed size gives a Col 1 "signal" at a true null in 50-57 of 60 and shifts OR by about +0.01. Later gates stop it. Do not read Col 1 or its p alone; after a PASS, repeat the fit with outer-band columns as a labelled sensitivity.
N3 [WORDING] "Tests prove single offsets cannot be emitted" is too strong: mutants printing or saving extra values fail only the file-hash test. The script that ran has no such output.
N4 [WORDING] The commit check covers four files; exp_a_order4_pipeline.py was modified and uncommitted at the real run. Functions the check uses are the same in both commits.

## Also found
- Margins and script hashes match d39ff29; run started 86 s after that commit; one receipt. Earlier runs cannot be excluded from files alone.
- Joint left/right read-count fits give qC 0.44-0.52 (doc quotes 0.433); 0.55 covers them. Pure artefact passes about half the time at true qC 0.59, 18/60 at 0.58, 45/60 at 0.60 (border gate alone).
- Steers 201, 203: wording present and Col 1 counts match the JSON; 52%/17% not recounted. 204: code added; frozen JSONs lack the fields.

## Not checked
Sloped within-band tails (solved, not run); interval coverage and planted-shift recovery of the outer-band script; replay of margin sweeps; margin corners; 5-30% false calls at real size with 2.94 (idealised simulation: 56/60 pass at 5%, 42/60 at 8%, 33/60 at 10%); Steers 196/197 beyond reading; tests under the repo suite except the outer-band file (11/11).
Read: outer-band script, its tests, margins, result, receipt, border doc and simulation, parts of pipeline, waterfall script, decision brief, handoff. Not read: runner in full, AWS spec, Hermes files, figures.
Scripts: ctx.py, solve.py, sweep.py, rulea.py, alg.py, brs.py, n.py in this folder.
