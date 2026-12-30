# Pass 47 check scripts (`pos_lab`, commit `3c2778e`)

Run from the repository root with the project Python. Nothing here writes to pipeline files or results.

| Script | What it checks |
|---|---|
| `side47.py` | One-sided smooth shapes the Steer-241 gate was not tuned on, and power on other true arrays (`s47_*`) |
| `bias47.py` | Bias and interval coverage of +1, −1 and NFR width when a smooth feature is added |
| `rival47.py` | The builder's per-side rival against plain least squares on the same points |
| `parity47.py` | Real maps: `f45aa0f` code against new code, and rebuilt results against the committed JSON, in memory |
| `mut47.py <new scratch dir>` | Whether the tests notice each safeguard being removed |

The `m46_*` outputs come from `../pass46_pos_lab/side46.py`. In those, read the `RESOLVED` counts. The "gate B" counts there use all points, but the builder leaves out the promoter gap (−35 to +10 bp), so the two can differ slightly.
