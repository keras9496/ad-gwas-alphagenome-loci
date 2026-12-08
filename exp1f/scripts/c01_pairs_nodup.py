"""Pairwise agreement among top-associated SNVs (predicted class and tracks for RNA-seq and splicing; largest
attribution class) against shifted sets with and without repeated SNVs. Runs the preparation parts of e07
and e02.
Reads:  exp1e/scripts/e07_celltype_tests.py, e02_tests.py and their inputs
Writes: results/c01_numbers.json, c01_*.txt
Run:    python c01_pairs_nodup.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"
E1E = Path(__file__).resolve().parents[2]/"exp1e"
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def map_orig(pos, newp):
    n = len(pos); s2 = np.searchsorted(pos, newp).clip(0, n - 1)
    return np.where(np.abs(pos[s2] - newp) <= np.abs(pos[(s2 - 1).clip(0)] - newp), s2, (s2 - 1).clip(0))
def map_nodup(pos, newp):
    n = len(pos); used = np.zeros(n, bool); out = np.empty(len(newp), int); m = len(newp) + 2
    for j in np.argsort(newp, kind="stable"):
        x = newp[j]; i = np.searchsorted(pos, x); lo, hi = max(0, i - m), min(n, i + m)
        cand = np.arange(lo, hi); cand = cand[np.argsort(np.abs(pos[cand] - x), kind="stable")]; k = cand[~used[cand]][0]; used[k] = True; out[j] = k
    return out
LABS = [("class_all", 0), ("class_low", 1), ("class_high", 2), ("biosample_all", 3), ("rank_all", 4), ("rank_low", 5)]
src = (E1E/"scripts"/"e07_celltype_tests.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e07_celltype_tests.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== F1')], g)
TS, C, ld_r2 = g["TS"], g["C"], g["ld_r2"]
def run_pairs(Dd, RK, mode, R, frac=.01, nperm=1000, extra_hi=False):
    CLn = g["CL"]; ob, nls, dupp = [], [], []
    for lc, gg in Dd.groupby("locus", sort=False):
        idx = gg.index.to_numpy(); pos = gg.pos.to_numpy(); n = len(idx); k = max(5, int(round(frac * n)))
        top = np.sort(np.argsort(-gg.chi2.to_numpy())[:k]); iu = np.triu_indices(k, 1); r2 = ld_r2(lc, gg.atlas_variant.to_numpy()[top]); lo, hi = r2[iu] < .1, r2[iu] >= .5
        ci, bs = gg.ci.to_numpy(), gg.bios.to_numpy()
        def st(sel):
            a, b = ci[sel][iu[0]], ci[sel][iu[1]]; same = a == b; sb = bs[sel][iu[0]] == bs[sel][iu[1]]; R_ = RK[idx[sel]]; cc = (R_ @ R_.T / R_.shape[1])[iu]
            f = lambda v, m: v[m].mean() if m.any() else np.nan
            return np.array([same.mean(), f(same, lo), f(same, hi), sb.mean(), cc.mean(), f(cc, lo), f(sb, lo), f(sb, hi), f(cc, hi)])
        o = st(top); span = pos[-1] - pos[0] + 1; rel = pos[top] - pos[top[0]]; nul = []; dp = []
        for _ in range(nperm):
            off = R.integers(1, span); newp = pos[0] + (pos[top[0]] - pos[0] + off + rel) % span
            sel = map_orig(pos, newp) if mode == "orig" else map_nodup(pos, newp)
            dp.append(np.mean(sel[iu[0]] == sel[iu[1]])); nul.append(st(sel))
        ob.append(o); nls.append(np.array(nul)); dupp.append(np.mean(dp))
    ob, nls = np.array(ob), np.array(nls); out = {}
    for lab, j in LABS + [("biosample_low", 6), ("biosample_high", 7), ("rank_high", 8)]:
        m = ~np.isnan(ob[:, j]); o_ = ob[m, j].mean(); Nn = np.nanmean(nls[m, :, j], 0); p = (1 + (Nn >= o_).sum()) / (len(Nn) + 1)
        out[lab] = dict(obs=float(o_), null=float(np.nanmean(Nn)), p=float(p), loci=int(m.sum()))
    out["dup_pairs"] = float(np.mean(dupp)); return out
def show(tag, r):
    P(f"  [{tag}] 중복 짝 비율(귀무) {r['dup_pairs']:.2%}")
    for lab, _ in LABS + [("biosample_low", 6), ("biosample_high", 7), ("rank_high", 8)]:
        v = r[lab]; P(f"    {lab:16s} 관측 {v['obs']:.3f} vs 귀무 {v['null']:.3f} | 단측 P {v['p']:.3f} ({v['loci']} 좌위)")
P("=== F1: 짝 일치, RNA-seq 371트랙 (상위 1 %) ===")
J["F1_rna"] = {}
J["F1_rna"]["orig"] = run_pairs(g["D"], g["RK"], "orig", g["rng"]); show("원래 귀무(재현, 시드 20260928)", J["F1_rna"]["orig"])
rng = np.random.default_rng(20261107)
J["F1_rna"]["nodup"] = run_pairs(g["D"], g["RK"], "nodup", rng); show("중복 없는 귀무", J["F1_rna"]["nodup"])
P("\n=== F1: 짝 일치, 스플라이싱 367트랙 (스플라이싱 값 보유 SNV) ===")
S = pd.concat([pd.read_parquet(f) for f in sorted(C.glob("spl_*.parquet")) if f.stat().st_size > 0 and len(pd.read_parquet(f))]).drop_duplicates("atlas_variant")
cols = [c for c in S.columns if c not in ("atlas_variant", "gene")]; Sv = S[cols].astype(float).to_numpy(); S["tr"] = np.nanargmax(np.nan_to_num(Sv, nan=-1), 1)
from scipy import stats
D0 = g["D"]; Sfull = S.set_index("atlas_variant")
DSp = D0.drop(columns=["tr", "gene", "bios", "cls", "ci"]).merge(S[["atlas_variant", "tr", "gene"]], on="atlas_variant").sort_values(["locus", "pos"]).reset_index(drop=True)
DSp["bios"] = TS.biosample_name.to_numpy()[DSp.tr]; DSp["cls"] = TS.cls.to_numpy()[DSp.tr]; DSp["ci"] = DSp.cls.map({c: i for i, c in enumerate(g["CL"])}).fillna(-1).astype(int)
Rs = stats.rankdata(np.nan_to_num(Sfull.loc[DSp.atlas_variant, cols].astype(float).to_numpy(), nan=0), axis=1).astype(np.float32); Rs = (Rs - Rs.mean(1, keepdims=True)) / (Rs.std(1, keepdims=True) + 1e-9)
J["F1_spl"] = {}
J["F1_spl"]["orig"] = run_pairs(DSp, Rs, "orig", rng); show("원래 귀무(새 시드)", J["F1_spl"]["orig"])
J["F1_spl"]["nodup"] = run_pairs(DSp, Rs, "nodup", rng); show("중복 없는 귀무", J["F1_spl"]["nodup"])
P("\n=== E2: 기여도 우세 종류 일치 (상위 1 %) ===")
src2 = (E1E/"scripts"/"e02_tests.py").read_text(encoding="utf-8"); g2 = {"__file__": str(E1E/"scripts"/"e02_tests.py")}
cut = src2.index("# ---------- E1 ----------"); s2 = src2[:cut] + "\n" + src2[src2.index("# ---------- E2 / E3 ----------"):src2.index('P("\\n=== E2')]
with contextlib.redirect_stdout(io.StringIO()): exec(s2, g2)
Dq, DOM, SH, ld2 = g2["D"], g2["DOM"], g2["SH"], g2["ld_r2"]
def run_e2(mode, R, frac=.01, nperm=1000):
    ob, nls, dupp = [], [], []
    for lc, gg in Dq.groupby("locus", sort=False):
        idx = gg.index.to_numpy(); pos = gg.pos.to_numpy(); n = len(idx); k = max(5, int(round(frac * n)))
        top = np.sort(np.argsort(-gg.chi2.to_numpy())[:k]); iu = np.triu_indices(k, 1); r2 = ld2(lc, gg.atlas_variant.to_numpy()[top])[iu]; lo, hi = r2 < .1, r2 >= .5
        def st(sel):
            ii = idx[sel]; d = DOM[ii]; a, b = d[iu[0]], d[iu[1]]; has = (a >= 0) & (b >= 0); same = (a == b) & has
            f = lambda m: same[m & has].mean() if (m & has).any() else np.nan
            return np.array([f(np.ones_like(has)), f(lo), f(hi)])
        o = st(top); span = pos[-1] - pos[0] + 1; rel = pos[top] - pos[top[0]]; nul = []; dp = []
        for _ in range(nperm):
            off = R.integers(1, span); newp = pos[0] + (pos[top[0]] - pos[0] + off + rel) % span
            sel = map_orig(pos, newp) if mode == "orig" else map_nodup(pos, newp); dp.append(np.mean(sel[iu[0]] == sel[iu[1]])); nul.append(st(sel))
        ob.append(o); nls.append(np.array(nul)); dupp.append(np.mean(dp))
    ob, nls = np.array(ob), np.array(nls); out = {}
    for lab, j in [("all", 0), ("low", 1), ("high", 2)]:
        m = ~np.isnan(ob[:, j]); o_ = ob[m, j].mean(); Nn = np.nanmean(nls[m, :, j], 0); out[lab] = dict(obs=float(o_), null=float(np.nanmean(Nn)), p=float((1 + (Nn >= o_).sum()) / (len(Nn) + 1)), loci=int(m.sum()))
    out["dup_pairs"] = float(np.mean(dupp)); return out
J["E2"] = {m: run_e2(m, rng) for m in ["orig", "nodup"]}
for m in ["orig", "nodup"]:
    r = J["E2"][m]; P(f"  [{m}] 중복 짝 {r['dup_pairs']:.2%} | " + " | ".join(f"{k} 관측 {r[k]['obs']:.3f} vs 귀무 {r[k]['null']:.3f} (P {r[k]['p']:.3f})" for k in ["all", "low", "high"]))
(OUT/"c01_pairs_nodup.txt").write_text("\n".join(log), encoding="utf-8")
(OUT/"c01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
print("완료")
