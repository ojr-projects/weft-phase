# PARKED: two-halves period test for the average nucleosome wave

**Status:** parked by O.J.R. on 2026-12-26. Exploratory, run by the auditor (Claude Opus 5.6) after Pass 29, on `DEV` maps only.
**It does not change the Stage 1 gate**, which stays `false` (Steer 109), and it closes no steer. The method was chosen after trying several on these same maps, so it is a hypothesis for new data.

## Question
The Stage 1 score fits one rigid 10.3 bp cosine through the whole nucleosome. Did it fail because the wave drifts, and would a flexible alignment have passed?

## Findings
1. **Little drift in most maps.** At centres 26–56 bp from the dyad, the average wave stays within about 0.5 bp of a strict 10.3 bp cosine in mouse, human and *S. cerevisiae*. *S. pombe* differs by 1.6–2.5 bp, mostly a phase jump across the dyad.
2. **Warping single sequences fits noise.** A free shift or stretch of up to 5 bp raises the fitted score almost as much in controls as in nucleosomes, and lowers the held-out score in every map.
3. **Central spikes are the leading suspect for the rigid score's failure, unproven.** Sharp features near ±7 bp lie outside the ±5 bp mask. A ±10 bp mask raises the ratio above 2 in every chemical map except *S. pombe*, but that is post hoc. Cleavage bias and real sequence preference are not distinguished.
4. **No alternative gets all four H4S47C maps to a power ratio of 2.** Values at the ±5 bp mask, phases learned and scored on different chromosomes:

| Method | Perfect 10.3 bp wave | Mouse | Human | *S. cerevisiae* | *S. pombe* |
|---|---|---|---|---|---|
| Rigid cosine | 24.8 | 1.47 | 1.84 | 1.30 | 2.29 |
| Shared curve, smooth drift | 21.0 | 1.24 | 1.69 | 1.17 | 2.35 |
| Shared curve, drift plus dyad jump | 2.1 | 1.04 | 1.14 | 1.11 | 2.15 |
| 35 bp segments | 1.2 | 1.15 | 1.16 | 1.12 | 1.20 |
| Two halves, separate phases | 1.9 | 2.64 | 1.78 | 1.80 | 1.67 |

   A ratio of 2 is above what a perfect wave reaches with segments or halves, so it is the wrong pass mark for them.

5. **Two halves find the right period.** Scanning 7.5–13.5 bp without gaps, the strongest period falls within 10.0–10.6 bp in all 10 map sets (7 chemical, 3 MNase) at both masks. Controls land there 4–9% of the time. The rigid cosine at ±5 bp misses in *S. pombe* (9.7 bp) and all three MNase maps (11.8–12.7 bp).
6. **Stricter rule, whole 95% interval inside 10.0–10.6 bp.** At ±5 bp, all 7 chemical sets and human MNase pass; fly MNase (10.38–10.66) and mouse MNase (10.12–13.50) do not. At ±10 bp, only *S. pombe* misses (9.98–10.18).

## Limits
- Intervals resample single sequences, not chromosome blocks, so they are probably too narrow.
- A pass would show a reproducible wave near 10.3 bp in the **average** nucleosome. It would not validate `Q_f`, `D_i` or scoring of single sequences, and would not resolve Steers 110–113.

## If this is reopened
Register before looking at new data: two halves with separate phases, ±5 bp mask, phases learned on one chromosome set and scored on another, 95% interval from a chromosome-block bootstrap entirely inside 10.0–10.6 bp, and controls landing there no more often than chance. Test on chemical maps from a new species or laboratory. **No search for such maps has been done.** `VAL_DEV` and `VAULT_FINAL` stay sealed.

## Rerun
`period_test.py` gives findings 4–6 and `warp_test.py` gives findings 1–2; usage is in each file. Finding 3 comes from `docs/audit/pass29_origin_stage1_check.py calib:<map>`. Use the `chimera` environment.
