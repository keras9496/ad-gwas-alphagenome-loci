"""Recounts n_gene_gt_class in l03_numbers.json with a tolerance of 1e-9.
Reads:  results/h01_pipcheck/, h01_alpha/
Writes: results/l03_numbers.json
Run:    python l03b_patch_ties.py
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
for mode, d in [("pip", "h01_pipcheck"), ("alpha", "h01_alpha")]:
    SG = pd.read_csv(RES/d/"h01_signals.csv"); LT = pd.read_csv(RES/d/"h01_loci.csv"); J = json.loads((RES/d/"l03_numbers.json").read_text(encoding="utf-8")); ncs = SG.groupby("locus").size()
    for tag, S in [("s83", SG[~SG.locus.isin(TWO)]), ("s95", SG)]:
        S2 = S[S.neff >= 2]
        for key, sub in [("all", S2), ("single_cs_loci", S2[S2.locus.map(ncs) == 1]), ("multi_cs_loci", S2[S2.locus.map(ncs) > 1]), ("primary", S2[S2.signal.isin(LT.primary_signal.dropna())])]:
            old = J[tag][key]["n_gene_gt_class"]; new = int((sub.pred_gene_share - sub.m > 1e-9).sum()); J[tag][key]["n_gene_gt_class"] = new
            if old != new: print(f"{mode} {tag} {key}: {old} -> {new}")
    (RES/d/"l03_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
print("고침 끝")
