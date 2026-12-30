# Pass 46 check scripts (`pos_lab`, commit `27c5d7e`)

Run from the repository root with the project Python. Nothing here writes to pipeline files or results.

| Script | What it checks |
|---|---|
| `shape46.py` | TSS and Q2 statuses on smooth shapes. First seed 2000 repeats the Pass 45 draws; 7000 and 9000 are new |
| `side46.py` | A real array on one side with a smooth hump on the other, and two candidate gates |
| `parity46.py` | Real maps: old code against new code, and rebuilt results against the committed JSON, in memory |
| `mut46.py <new scratch dir>` | Whether the committed tests notice each new safeguard being removed |

The `proj_*` outputs come from `../pass45_pos_lab/proj45.py`. In `side46.py`, use gate B; gate A alone does not solve the problem.
