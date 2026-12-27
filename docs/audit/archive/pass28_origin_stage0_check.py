"""Pass 28 (AUDIT 0) auditor check. DEV only, read-only, prints to stdout.

Usage: python -B docs/audit/pass28_origin_stage0_check.py {pillar1|liftover|build:<atha|esal|brap|alyr|crub>|compartments}
No scer base is compared with any ancestor/relative call and no esal substitution is computed.
"""
import collections, gzip, re, subprocess, sys, tarfile, tempfile
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "investigations/rotational_origin")]
import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S

HW, SP = 73, ("spar", "smik", "sjur", "skud", "suva")
Y, B = S.EXT_DIR / "saccharomyces", S.EXT_DIR / "brassicaceae_dev"
REF = Y / "sacCer3_dev.fa.gz"


def whole(a):
    o = np.zeros(a.size, bool)
    k = np.concatenate([[0], np.cumsum(a, dtype=np.int64)])
    p = np.arange(HW, a.size - HW)
    o[p] = (k[p + HW + 1] - k[p - HW]) == 147
    return o


def pillar1():
    raw = S._load_fasta_gz(REF, chrom_filter=og.norm_yeast_chrom)
    rs = {c: om.encode_ascii_seq(raw[c]) for c in og.YEAST_DEV_CHROMS}
    cds, prom, d4 = S._parse_yeast_cds_and_4d(Y / "scer_R64.genomic.gff.gz", rs)
    aln, ins, off = {}, {}, {}
    for s in SP:
        q = Y / f"{s}.genomic.fna.gz"
        aln[s] = S._align_species_to_dev_ref(REF, q, rs)
        # same command as the builder; recover insertions and source contigs that the builder's parser discards
        sam = subprocess.Popen([S.MINIMAP2, "-a", "--eqx", "--secondary=no", "-Y", "-t", "8", "-k", "11", "-w", "4",
                                "-A", "2", "-B", "4", "-O", "4,24", "-E", "2,1", "-s", "60", "-m", "40", "-z", "600,200",
                                str(REF), str(q)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        ins[s] = {c: np.zeros(rs[c].size, bool) for c in rs}
        off[s] = {c: np.zeros(rs[c].size, bool) for c in rs}
        blocks, per = [], collections.Counter()
        for l in sam.stdout:
            f = l.split("\t", 11)
            if l[0] == "@" or int(f[1]) & 0x104 or int(f[4]) < 20:
                continue
            r = st = int(f[3]) - 1
            for n, o in S._CIGAR_RE.findall(f[5]):
                n = int(n)
                if o in "=XM":
                    r += n; per[f[0]] += n
                elif o in "DN":
                    r += n
                elif o == "I":
                    ins[s][f[2]][min(r, rs[f[2]].size - 1)] = True
            blocks.append((f[0], f[2], st, r))
        sam.wait()
        for a, c, st, e in blocks:
            if per[a] < 60000:
                off[s][c][st:e] = True
        small = sum(v for v in per.values() if v < 60000)
        print(f"{s}: aligned {sum(per.values())}, from contigs with <60 kb total DEV alignment {small}")
    C = collections.Counter()
    for c in rs:
        w = whole(np.all([aln[s][c] < 4 for s in SP], 0)); nc = ~cds[c]
        C["win147"] += w.sum(); C["4D"] += (w & d4[c]).sum()
        C["focal intergenic"] += (w & nc & ~prom[c]).sum(); C["focal promoter"] += (w & nc & prom[c]).sum()
        C["WHOLE-window intergenic"] += (w & whole(nc & ~prom[c])).sum(); C["WHOLE-window non-CDS"] += (w & whole(nc)).sum()
        C["windows with hidden insertion"] += (w & ~whole(~np.any([ins[s][c] for s in SP], 0))).sum()
    print({k: int(v) for k, v in C.items()})

    X, sym = om.BASE_X_GC, om.build_symmetric_window_kernel()
    offs = np.arange(-HW, HW + 1); wt = np.sin(np.pi * (offs + HW) / (2 * HW)) ** 2
    print("|k_f|^2 share at lags 6-13:", round(float((sym[HW + 6:HW + 14] ** 2).sum() / (sym[HW:] ** 2).sum()), 5))
    for only4 in (False, True):
        for nmin in (120, 100, 0):
            n, sets = collections.Counter(), []
            for c in rs:
                A = [aln[s][c] for s in SP]
                ok = np.all([a < 4 for a in A], 0)
                un = ok & (A[1] == A[2]) & (A[1] == A[3]) & (A[1] == A[4])
                anc = np.where(un, A[1], 4).astype(np.uint8); w = whole(ok)
                oc = ~whole(~np.any([off[s][c] for s in SP], 0)); last = -9999
                for i in np.nonzero(w & un & (A[0] != anc))[0]:
                    if i - last < 200 or (only4 and not d4[c][i]):
                        continue
                    dx = X[A[0][i]] - X[anc[i]]; win = anc[i - HW:i + HW + 1]
                    if dx == 0 or dx * np.dot(X[win], sym) >= 0 or (win < 4).sum() - 1 < nmin:
                        continue
                    last = i; n["kept"] += 1; n["4D"] += int(d4[c][i]); n["non-CDS"] += int(not cds[c][i]); n["off-block"] += int(oc[i])
                    if d4[c][i]:
                        sets.append((dx, win, A[0][i - HW:i + HW + 1], d4[c][i - HW:i + HW + 1]))
            sz, both, st, tot, same = [], 0, 0, 0, 0
            for dx, win, sp, dd in sets:
                k = np.nonzero((np.abs(offs) >= 6) & (win < 4) & dd)[0]
                d = -2 * X[win[k]]; sz.append(k.size); both += bool((d > 0).any() and (d < 0).any())
                st += int((sp[k] != win[k]).sum()); tot += k.size
            print("4D-only thinning" if only4 else "all-site thinning", f"n_ok>={nmin}", dict(n),
                  f"| 4D sets {len(sz)}, median 4D sites {np.median(sz)}, both GC directions {both}, sites with spar!=anc {st/tot:.3f}")
    r = {om.harmonic_restoration_r_ij(-2, 2, 10, 1., .95, a_bg_00=a)["r_ij_ancestral_target"] for a in (0j, .5 + .1j, -3j)}
    print("R_ij under three different ancestral backgrounds:", r)


def liftover():
    s3 = S._load_fasta_gz(REF, chrom_filter=og.norm_yeast_chrom); s2 = {}
    dy = collections.defaultdict(list)
    with gzip.open(S.YEAST_H4S47C_DEV, "rt") as fh:
        fh.readline()
        for l in fh:
            c = og.extract_yeast_dev_chrom(l, 0)
            if c:
                dy[c].append(int(l.split("\t", 2)[1]))
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "sc2.fa"
        with tarfile.open(ROOT / "data/ref/sacCer2_chromFa.tar.gz") as t, fa.open("w") as o:
            for m in t:
                if m.name[:-3] in og.YEAST_DEV_CHROMS:
                    x = t.extractfile(m).read().decode(); o.write(x); s2[m.name[:-3]] = "".join(x.split("\n")[1:]).upper()
        paf = subprocess.run([S.MINIMAP2, "-x", "asm5", "-c", "--eqx", "--secondary=no", "-t", "4", str(REF), str(fa)],
                             capture_output=True, text=True).stdout.splitlines()
    N = collections.Counter()
    for c in og.YEAST_DEV_CHROMS:
        o = np.full(len(s2[c]), 10 ** 6)
        for l in paf:
            f = l.split("\t")
            if f[0] != c or f[5] != c or f[4] != "+" or int(f[10]) < 20000:
                continue
            q, r = int(f[2]), int(f[7])
            for n, op in re.findall(r"(\d+)([=XIDM])", next(x for x in f if x.startswith("cg:Z:"))[5:]):
                n = int(n)
                if op in "=XM":
                    o[q:q + n] = r - q; q += n; r += n
                elif op == "I":
                    q += n
                else:
                    r += n
        v = o[np.array(dy[c])]; g = v < 10 ** 6
        N["dyads"] += v.size; N["moved"] += int((v[g] != 0).sum()); N["moved>=2bp"] += int((abs(v[g]) >= 2).sum()); N["unmapped"] += int((~g).sum())
        print(c, "length delta", len(s3[c]) - len(s2[c]), "dyad offsets", collections.Counter(v[g].tolist()).most_common(5))
    print(dict(N))


def build(sp):
    path = next((B / "gse75071").glob({"atha": "*A_thaliana_allc*", "esal": "*salsugineum*allc*", "brap": "*rapa_allc*",
                                       "alyr": "*lyrata_allc*", "crub": "*rubella_allc*"}[sp]))
    fa = S._load_fasta_gz(B / f"{sp}.genomic.fna.gz"); al = S._load_assembly_report_aliases(B / f"{sp}.assembly_report.txt")
    if sp == "atha":
        al.update(zip("12345", ("NC_003070.9", "NC_003071.7", "NC_003074.8", "NC_003075.7", "NC_003076.8")))
    n, ok = collections.Counter(), collections.Counter()
    sam = subprocess.Popen(f"zcat '{path}' | awk -F'\\t' 'NR>1 && NR%400==0{{print $1\"\\t\"$2\"\\t\"$3}}'", shell=True, stdout=subprocess.PIPE, text=True)
    for l in sam.stdout:
        a, p, st = l.split(); c = a if a in fa else al.get(a)
        if c in fa:
            n[a] += 1; ok[a] += fa[c][int(p) - 1:int(p)] == ("C" if st == "+" else "G")
    print(sp, f"genome-wide C/G match {sum(ok.values())/sum(n.values()):.4f} on {sum(n.values())} sampled cytosines;",
          {a: round(ok[a] / n[a], 3) for a, _ in n.most_common(8)})


def compartments():
    fa = S._load_fasta_gz(B / "atha.genomic.fna.gz"); g = S._parse_gff_genes_with_compartments(B / "atha.genomic.gff.gz")
    m2g, ex = {}, collections.defaultdict(list)
    for l in gzip.open(B / "atha.genomic.gff.gz", "rt"):
        f = l.rstrip().split("\t")
        if len(f) < 9:
            continue
        i, p = re.search(r"ID=([^;\s]+)", f[8]), re.search(r"Parent=([^;\s]+)", f[8])
        if f[2] == "exon" and p:
            ex[p[1]].append((int(f[3]) - 1, int(f[4])))
        elif i and p:
            m2g[i[1]] = p[1]
    gx = collections.defaultdict(list)
    for t, v in ex.items():
        gx[m2g.get(t, t)] += v
    n = collections.Counter()
    for k, d in g.items():
        if d["chrom"] not in fa or not d["cds_intervals"]:
            continue
        a = om.encode_ascii_seq(fa[d["chrom"]][d["start"]:d["end"]]); cg = np.r_[(a[:-1] == 1) & (a[1:] == 2), False]
        C, E = np.zeros(a.size, bool), np.zeros(a.size, bool)
        for m, iv in ((C, d["cds_intervals"]), (E, gx[k])):
            for u, v in iv:
                m[max(0, u - d["start"]):v - d["start"]] = True
        n["builder 'intron' CpG"] += int((cg & ~C).sum()); n["of which exonic UTR"] += int((cg & ~C & E).sum()); n["true intron"] += int((cg & ~E).sum())
    print("A. thaliana coding genes:", dict(n))


if __name__ == "__main__":
    og.enforce_origin_dev_lock()
    a = sys.argv[1]
    build(a.split(":")[1]) if a.startswith("build:") else {"pillar1": pillar1, "liftover": liftover, "compartments": compartments}[a]()
