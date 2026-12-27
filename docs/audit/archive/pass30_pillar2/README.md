# Pass 30 auditor checks (Pillar 2 blinded design)
Read-only and exploratory in style. **No `esal` base is compared with anything.** `match.py` uses `esal` only for gene order and minimap2 coordinates, through the builder's own functions. Everything else reads *A. thaliana*, *A. lyrata* and *B. oleracea* only.

Run from the repository root with the `chimera` environment. `$S` is any scratch folder. `$C` is `rotational_origin_dev/brassicaceae_dev/_tmp_p2_cds`.

```
for s in atha alyr bole; do python -B docs/audit/pass30_pillar2/meth.py $s $S/m_$s.npz; done      # independent gene and CpG methylation counts
for s in atha alyr bole; do python -B docs/audit/pass30_pillar2/phase.py $s $S; done              # methylation versus Re(A), all periods; atha adds the Chodavarapu check
python -B docs/audit/pass30_pillar2/match.py $S                                                  # orthologues, expression lookup, matching, overlap weights
for s in alyr bole; do minimap2 -k11 -w4 -N5 -p0.5 -c --cs=long $C/atha_cds.fa $C/${s}_cds.fa > $S/$s.paf; done
python -B docs/audit/pass30_pillar2/rates.py $S                                                  # conserved CpGs, CG->TG/CA rate and overdispersion on the bole side
python -B docs/audit/pass30_pillar2/mde.py $S                                                    # minimum detectable effect with those measured inputs
```
