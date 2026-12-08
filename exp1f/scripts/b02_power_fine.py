"""Power of the locus-level entropy test on a finer grid of the simulated fraction (0.02 to 0.20), and the
distribution of the mean over the two kinds of shifted sets. Same seed as b01.
Reads:  exp1e/scripts/e08_entropy.py, exp1f/scripts/b01_entropy_lead.py and their inputs
Writes: results/b02_power_fine.json, b02_null_means.npz
Run:    python b02_power_fine.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"
E1E = Path(__file__).resolve().parents[2]/"exp1e"
src = (E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e08_entropy.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== G1')], g)
D, PIP, CL, NC, entropy = g["D"], g["PIP"], g["CL"], g["NC"], g["entropy"]; rng0 = g["rng"]
b01 = (HERE/"scripts"/"b01_entropy_lead.py").read_text(encoding="utf-8")
ns = {"np": np, "pd": pd, "D": D, "PIP": PIP, "NC": NC, "entropy": entropy, "top3": g["top3"]}
exec(b01[b01.index("def map_orig"):b01.index("L0 = loci()")], ns)
exec(b01[b01.index("def Hfun"):b01.index("def summ")], ns)
L0 = ns["loci"](); run_G = ns["run_G"]
r_orig = run_G(L0, "orig", rng0); r_nod = run_G(L0, "nodup", np.random.default_rng(20261107))
print(f"재현 확인: 원래 {r_orig['mo']:.3f} vs {r_orig['mn'].mean():.3f}; 중복 없음 {r_nod['mo']:.3f} vs {r_nod['mn'].mean():.3f} (b01: 1.632 vs 1.534; 1.632 vs 1.616)")
np.savez(OUT/"b02_null_means.npz", orig=r_orig["mn"], nodup=r_nod["mn"], obs=r_nod["ob"], nl_nodup_mean=r_nod["nl"].mean(1), nl_orig_mean=r_orig["nl"].mean(1),
         loci=np.array([x["lc"] for x in L0]))
rng = np.random.default_rng(20261108)
labs = [D.loc[x["gi"], "lab"].to_numpy().astype(int)[x["sel"]] for x in L0]; modal = [int(np.bincount(l, weights=x["w"], minlength=NC).argmax()) for l, x in zip(labs, L0)]
J = {}
for f in [0.02, 0.05, 0.10, 0.15, 0.20]:
    hit, mH = [], []
    for _ in range(1000):
        Hs = []
        for l, x, m in zip(labs, L0, modal):
            ls = l.copy(); ls[rng.random(len(ls)) < f] = m; Hs.append(entropy(ls, x["w"], NC))
        mh = np.mean(Hs); mH.append(mh); hit.append((1 + (r_nod["mn"] <= mh).sum()) / (len(r_nod["mn"]) + 1) < .05)
    J[str(f)] = dict(power=float(np.mean(hit)), mean_H=float(np.mean(mH))); print(f"f = {f:.2f}: 평균 엔트로피 {np.mean(mH):.3f} | 검출력 {np.mean(hit):.2f}")
base = np.mean([x["w"][l == m].sum() for l, x, m in zip(labs, L0, modal)]); J["observed_modal_share"] = float(base)
print(f"관측: PIP 가중 최빈 이름표 몫 평균 {base:.2f}")
(OUT/"b02_power_fine.json").write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding="utf-8")
