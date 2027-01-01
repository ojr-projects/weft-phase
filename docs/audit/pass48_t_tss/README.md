# Pass 48 check scripts (EXP T-TSS Stage 0 + 1, commit `f78125d`, frozen code `3574f31`)

Run from the repository root with the project Python. They import the builder's modules unchanged and write nothing to pipeline files or results. They need the staged `DEV` archives.

| Script | What it checks |
|---|---|
| `leaks48.py` | Sealed chromosomes and excluded loci in the staged files, using my own hard-coded split lists |
| `obj1_48.py` | Objective 1: promoters whose whole feature window is non-coding, a finer period grid, *S. pombe* without the cut shift, naked DNA with its own fit |
| `path48.py` | `self`/`naked`: the fit path against the zero-shot path. `dir`: transfer of phase only, with one free amplitude |
| `reach48.py` | Objective 2 with and without the extra zero-shot blur |
| `null48.py`, `null48_noblur.py` | The gain the frozen model would give if it were exactly right, against the floors |
| `mut48.sh` | Whether the tests notice a safeguard being removed (arguments: name, file, old text, new text, scratch folder, Python) |

Do not read the `xfer_*` outputs as transfer results: they go through the zero-shot path that Steer 245 is about. Use the `dir_*` outputs instead.
