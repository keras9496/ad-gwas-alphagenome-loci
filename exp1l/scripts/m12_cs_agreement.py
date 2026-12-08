"""Fraction of pairs of credible sets of one locus whose highest-PIP variants have the same predicted class,
against classes permuted across loci and against random SNVs of the same locus; for all credible sets and
for the analysed signals.
Reads:  exp1e/scripts/e08_entropy.py and its inputs; <data>/exp1l/out_P0_83/
Writes: results/part2/m12_cs_agreement.txt, m12_numbers.json
Run:    python m12_cs_agreement.py
"""
import sys, io, json, contextlib
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}; P2 = RES/"part2"; E1 = ROOT/"exp1e"
OLD = '[W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"]'; NEW = '[Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2"), Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2_rep25")]'
src0 = (E1/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); src0 = src0[:src0.index('P("\\n=== G1')]
def agree(lab, loc):
    a = []
    for l in np.unique(loc):
        x = lab[loc == l]; iu = np.triu_indices(len(x), 1); a += list(x[iu[0]] == x[iu[1]])
    return float(np.mean(a)), len(a)
for basis in ["s95", "s83"]:
    src = src0 if basis == "s95" else subst(src0, OLD, NEW); g = {"__file__": str(E1/"scripts"/"e08_entropy.py")}
    with contextlib.redirect_stdout(io.StringIO()): exec(src, g)
    D, PIP = g["D"], g["PIP"]
    lead = PIP.sort_values("pip").groupby(["locus", "cs"]).tail(1).merge(D[["atlas_variant", "lab"]], on="atlas_variant"); multi = lead.groupby("locus").filter(lambda x: len(x) >= 2)
    lab, loc = multi.lab.to_numpy(), multi.locus.to_numpy(); ob, npair = agree(lab, loc)
    r1 = np.random.default_rng(20261118); n1 = np.array([agree(r1.permutation(lab), loc)[0] for _ in range(1000)])
    pool = {l: D.loc[D.locus == l, "lab"].to_numpy() for l in np.unique(loc)}; r2 = np.random.default_rng(20261119); n2 = np.empty(10000)
    for i in range(10000):
        x = np.array([pool[l][r2.integers(len(pool[l]))] for l in loc]); n2[i] = agree(x, loc)[0]
    o = dict(n_loci=int(len(np.unique(loc))), n_cs=int(len(multi)), n_pairs=int(npair), observed=ob, null_across_loci=float(n1.mean()), p_across_loci=float((1 + (n1 >= ob).sum()) / (len(n1) + 1)),
             null_same_locus=float(n2.mean()), p_same_locus=float((1 + (n2 >= ob).sum()) / (len(n2) + 1)))
    J[basis] = o
    P(f"[{basis}] 신뢰 집합이 둘 이상인 좌위 {o['n_loci']}개, 신뢰 집합 {o['n_cs']}개, 쌍 {o['n_pairs']}개: 대표 변이의 부류 일치율 {ob:.3f} | 좌위 사이에서 섞은 귀무 {o['null_across_loci']:.3f} (P {o['p_across_loci']:.3f}) | 같은 좌위의 무작위 SNV {o['null_same_locus']:.3f} (P {o['p_same_locus']:.3f})")
P("값은 m12_numbers.json에 있다")
P.save(P2/"m12_cs_agreement.txt"); (P2/"m12_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
