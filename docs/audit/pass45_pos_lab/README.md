# Pass 45 check scripts (`pos_lab`, commit `0853252`)

Run from the repository root with the project Python, for example `python3 docs/audit/pass45_pos_lab/shape45.py hump 100 qgc 0.3`. Nothing here writes to pipeline files or results. `mutants.py` takes a scratch folder as its argument. `real45.py` uses the builder's guarded loaders.

| Script | What it checks |
|---|---|
| `tss45.py`, `shape45.py`, `proj45.py` | TSS statuses on planted arrays, on smooth shapes with no nucleosomes, and with the opposite-side correction removed |
| `array45.py` | Array fit without blocks, under the null, across true NRLs, and on smooth shapes |
| `misc45.py`, `infer_adv.py` | FASTA split guard, twin-matcher blocks, TOST, Fieller, frequency scan |
| `real45.py` | Real nulls, assembly gaps, reverse complement, 12 other `mr = 20` seeds |
| `mutants.py` | 42 deliberate breaks plus 4 unmutated controls |

`output/` holds every result.
