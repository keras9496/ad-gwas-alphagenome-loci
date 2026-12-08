"""Shared by the scripts of exp1l: paths, the two regions in which fine-mapping did not converge, reading of
alpha, and replacement of lines in the text of another script.
"""
import sys, glob
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT/"exp1l"; RES = HERE/"results"; RES.mkdir(exist_ok=True)
H1 = ROOT/"exp1h"/"results"; I1 = ROOT/"exp1i"/"results"
J1 = ROOT/"exp1j"/"results"; K1 = ROOT/"exp1k"/"results"
DL = Path("D:/AD_GWAS_Atlas_data/exp1l/susie_P0")
TWO = ("L006_chr11_60254k", "L028_chr16_30010k")

def load_alpha():
    fs = sorted(glob.glob(str(DL/"*_cs_alpha.csv")))
    A = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
    assert not A.duplicated(["locus", "cs", "atlas_variant"]).any()
    return A

def subst(src, old, new, count=1):
    n = src.count(old)
    if n != count: raise SystemExit(f"바꿀 줄이 {n}번 나옴(기대 {count}): {old[:80]}")
    return src.replace(old, new)

class Tee:
    def __init__(self): self.lines = []
    def __call__(self, *x):
        s = " ".join(str(i) for i in x); print(s, flush=True); self.lines.append(s)
    def save(self, path): Path(path).write_text("\n".join(self.lines), encoding="utf-8")
