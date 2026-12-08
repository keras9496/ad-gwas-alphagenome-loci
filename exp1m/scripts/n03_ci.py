"""Resampling intervals for the rows of m09_rho_ci.csv over the loci at which the correlation is defined
(rows that lose no locus keep the stored values).
Reads:  results/n01_locus_rho_raw.csv, n01_kind.csv; exp1l/results/part2/m09_rho_ci.csv
Writes: results/n03_rho_ci.csv, n03_ci.json, n03_ci.txt
Run:    python n03_ci.py
"""
import csv, io, sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); NB = 10000
RAW = pd.read_csv(RES/"n01_locus_rho_raw.csv", index_col=0); KD = pd.read_csv(RES/"n01_kind.csv", index_col=0).fillna("")
txt = (L2/"m09_rho_ci.csv").read_text(encoding="utf-8-sig"); rows = list(csv.DictReader(io.StringIO(txt))); assert len(rows) == 49
PRE = {"discovery GWAS, 75 regions": "a", "larger GWAS, 75 regions": "b", "discovery GWAS, 76 independent regions": "A"}; ADJ = {"base covariates": "BASE", "with genic position": "CONF6"}; KO = {v: k for k, v in EN.items()}
def values(r):
    key = f"{PRE[r['data']]}|{ADJ[r['adjustment']]}|{KO[r['feature_class']]}"; x = RAW[key].dropna(); k = KD[key].reindex(x.index)
    is50 = x.index.str.startswith("L")
    m = np.ones(len(x), bool) if r["subset"] == "all" else (is50 if r["subset"] == "50 genome-wide significant loci" else ~is50)
    assert r["subset"] in ("all", "50 genome-wide significant loci", "25 additional regions")
    return key, x[m], k[m]
rng = np.random.default_rng(20261118); worst = 0.0
for r in rows:
    key, x, k = values(r); v = x.to_numpy(float); n = len(v); assert n == int(r["n_loci"]), (key, n, r["n_loci"])
    bs = v[rng.integers(0, n, (NB, n))].mean(1); lo, hi = np.quantile(bs, [.025, .975])
    worst = max(worst, abs(v.mean() - float(r["rho_bar"])), abs(lo - float(r["ci_lo"])), abs(hi - float(r["ci_hi"])))
P(f"저장된 m09_rho_ci.csv 49줄의 재현(같은 씨앗·같은 순서, 잡음값 포함): 평균과 구간의 최대 차이 {worst:.1e}"); assert worst < 1e-12
out = []; nchg = 0
for i, r in enumerate(rows):
    key, x, k = values(r); d = x[k == ""].to_numpy(float); n_def = len(d); o = dict(r); o["n_loci_defined"] = n_def
    if n_def == len(x):
        o.update(changed=False, rho_bar_new=float(r["rho_bar"]), ci_lo_new=float(r["ci_lo"]), ci_hi_new=float(r["ci_hi"]), excluded="")
    else:
        g = np.random.default_rng([20261120, i]); bs = d[g.integers(0, n_def, (NB, n_def))].mean(1); lo, hi = np.quantile(bs, [.025, .975]); nchg += 1
        o.update(changed=True, rho_bar_new=float(d.mean()), ci_lo_new=float(lo), ci_hi_new=float(hi), excluded=";".join(x.index[k != ""]))
        P(f"  줄 {i:2d} {r['data']} | {r['subset']} | {r['adjustment']} | {r['feature_class']}: 좌위 {len(x)} → {n_def}; ρ̄ {float(r['rho_bar']):+.4f} ({float(r['ci_lo']):+.4f} ~ {float(r['ci_hi']):+.4f}) → {d.mean():+.4f} ({lo:+.4f} ~ {hi:+.4f})")
    o["ci_excludes_zero_new"] = bool(o["ci_lo_new"] > 0 or o["ci_hi_new"] < 0); o["row"] = i; o["key"] = key; out.append(o)
T = pd.DataFrame(out); T.to_csv(RES/"n03_rho_ci.csv", index=False, encoding="utf-8-sig")
P(f"바뀐 줄 {nchg}개, 그대로인 줄 {len(rows) - nchg}개(저장된 값을 그대로 둠)")
jdump(dict(reproduced_max_abs_diff=worst, n_rows=len(rows), n_changed=nchg, rows=out, seed_rule="[20261120, 줄 번호(0부터)]", nb=NB), RES/"n03_ci.json"); P.save(RES/"n03_ci.txt")
