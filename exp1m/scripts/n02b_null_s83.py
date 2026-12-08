"""Position-adjusted correlation over the loci at which it is defined, with the random stream of m10 s83.
Reads:  the inputs of e05; exp1e/results/e05_cs.csv; exp1l/results/part2/a01_s83/a01_numbers.json
Writes: results/n02b_s83.json, n02b_s83.txt
Run:    python n02b_null_s83.py
"""
import sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); t0 = time.time(); D, CONF6 = load_75(); S83 = jload(L2/"a01_s83"/"a01_numbers.json")
def call(X, conf, col, rng):
    names, obs, kinds, nul = [], [], [], []
    for lc, g in X.groupby("locus", sort=False):
        Z, y, U = locus_prep(g, conf); s = g[col].to_numpy(float); rho, kind = observe(s, Z, y); sh = draw_shifts(rng, len(s))
        nl = null_fast(stats.rankdata(s), U, y, sh) if kind == "" else (np.full(len(sh), rho) if kind == "a" else null_slow(s, Z, y, sh))
        names.append(lc); obs.append(rho); kinds.append(kind); nul.append(nl)
    return np.array(names), np.array(obs), np.array(kinds), np.array(nul)
def summ(names, obs, kinds, nul):
    d = kinds == ""; B_ = nul.shape[1]; o_all = obs.mean(); nb_all = nul.mean(0); o = obs[d].mean(); nb = nul[d].mean(0)
    return dict(n_loci_total=int(len(names)), n_loci=int(d.sum()), undefined_a=[str(x) for x in names[kinds == "a"]], undefined_b=[str(x) for x in names[kinds == "b"]], rho=float(o), p=float((1 + (nb >= o).sum()) / (B_ + 1)),
                null95=float(np.quantile(nb, .95)), as_stored=dict(rho=float(o_all), p=float((1 + (nb_all >= o_all).sum()) / (B_ + 1)), null95=float(np.quantile(nb_all, .95))))
rng = np.random.default_rng(20260927); R = {"e5a": {}, "e6": {}}; w = 0.0
for c in CN:
    r = summ(*call(D, BASE, f"S_{c}", rng)); st = S83["e5a"][c]; w = max(w, *(abs(r["as_stored"][k] - st[k]) for k in ("rho", "p", "null95"))); r["stored"] = st; R["e5a"][c] = r
CS = pd.read_csv(E1E/"results"/"e05_cs.csv"); CS = CS[~CS.locus.isin(list(TWO))].reset_index(drop=True); we = 0.0
for c in CN:
    d = CS[f"d_{c}"].to_numpy(); o = d.mean(); nl = np.array([(d * rng.choice([-1, 1], len(d))).mean() for _ in range(10000)]); we = max(we, abs(float((1 + (nl >= o).sum()) / (len(nl) + 1)) - S83["e5b"][c]["p"]))
P(f"E5a 다섯의 재현: 최대 차이 {w:.1e}; E5b의 P 다섯(신뢰 집합 {len(CS)}개)의 재현: 최대 차이 {we:.1e}"); assert w < 1e-9 and we < 1e-12
w6 = 0.0
for c in CN:
    r = summ(*call(D, CONF6, f"S_{c}", rng)); st = S83["e6"][c]; w6 = max(w6, *(abs(r["as_stored"][k] - st[k]) for k in ("rho", "p", "null95"))); r["stored"] = st; R["e6"][c] = r
    P(f"  E6 {c:6s} 저장 {st['rho']:+.4f} (P {st['p']:.4f}, 95% {st['null95']:+.4f}) → 정의된 {r['n_loci']}곳 {r['rho']:+.4f} (P {r['p']:.4f}, 95% {r['null95']:+.4f})")
P(f"E6 다섯의 재현(part2/a01_s83/a01_numbers.json): 최대 차이 {w6:.1e}   [{time.time() - t0:.0f}s]"); assert w6 < 1e-9
jdump(dict(R, verify=dict(e5a=w, e5b_p=we, e6=w6)), RES/"n02b_s83.json"); P.save(RES/"n02b_s83.txt")
