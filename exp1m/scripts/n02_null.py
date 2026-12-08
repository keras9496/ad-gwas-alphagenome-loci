"""Null distributions from the same circular shifts as k01, j06, a01 and f04, and the mean correlation, null
mean, null 95th percentile and P over the loci at which the correlation is defined.
Writes: results/cache/null_*.npz, results/n02_numbers.json, n02_null.txt
Run:    python n02_null.py
"""
import re, sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); J = {}; t0 = time.time()
D, CONF6 = load_75(); NEW, OLD = load_common(D); A, CONF6_A, B, PO, D0 = load_e8()
CHK = dict(fast_vs_slow=0.0, n_fast_checked=0, const_null_equal=True, n_const_checked=0)

def call(X, conf, col, rng, tag):
    f = CACHE/f"null_{tag}.npz"
    names, obs, kinds, nul = [], [], [], []
    for lc, g in X.groupby("locus", sort=False):
        Z, y, U = locus_prep(g, conf); s = g[col].to_numpy(float); rho, kind = observe(s, Z, y); sh = draw_shifts(rng, len(s))
        if kind == "":
            nl = null_fast(stats.rankdata(s), U, y, sh); slow = null_slow(s, Z, y, sh[:3]); d = float(np.abs(slow - nl[:3]).max())
            CHK["fast_vs_slow"] = max(CHK["fast_vs_slow"], d); CHK["n_fast_checked"] += 1; assert d < 1e-8, (tag, lc, d)
        elif kind == "a":
            slow = null_slow(s, Z, y, sh[:3]); CHK["const_null_equal"] &= bool((slow == rho).all()); CHK["n_const_checked"] += 1; nl = np.full(len(sh), rho)
        else:
            nl = null_slow(s, Z, y, sh)
        names.append(lc); obs.append(rho); kinds.append(kind); nul.append(nl)
    names, obs, kinds, nul = np.array(names), np.array(obs), np.array(kinds), np.array(nul)
    np.savez_compressed(f, names=names, obs=obs, kinds=kinds, nul=nul)
    return names, obs, kinds, nul

def summ(names, obs, kinds, nul, m=None):
    m = np.ones(len(names), bool) if m is None else m; d = m & (kinds == ""); B_ = nul.shape[1]
    o_all = obs[m].mean(); nb_all = nul[m].mean(0); o = obs[d].mean(); nb = nul[d].mean(0)
    return dict(n_loci_total=int(m.sum()), n_loci=int(d.sum()), undefined_a=[str(x) for x in names[m & (kinds == "a")]], undefined_b=[str(x) for x in names[m & (kinds == "b")]],
                rho=float(o), p=float((1 + (nb >= o).sum()) / (B_ + 1)), null_mean=float(nb.mean()), null95=float(np.quantile(nb, .95)), frac_pos=float(np.mean(obs[d] > 0)),
                as_stored=dict(rho=float(o_all), p=float((1 + (nb_all >= o_all).sum()) / (B_ + 1)), null_mean=float(nb_all.mean()), null95=float(np.quantile(nb_all, .95)), frac_pos=float(np.mean(obs[m] > 0)), n_loci=int(m.sum())),
                noise_sum=float(obs[m & (kinds != "")].sum()))

P("=== 묶음 K: exp1k k01의 이동(seed 20261115, 호출마다 새 흐름) ===")
TAG = {"a": "a_Bellenguez_전체", "b": "b_대리제외GWAS_공통", "c": "c_Bellenguez_공통"}; DATA = {"a": D, "b": NEW, "c": OLD}
K1N = jload(K1/"k01_numbers.json")["rho"]; J6N = jload(J1/"j06_numbers.json")["rho"]; JT = {"b": "대리 제외 GWAS", "c": "Bellenguez(같은 집합)"}
RK = {}; STORE = {}; worst = dict(rho=0.0, p=0.0, null_mean=0.0, null95=0.0, frac_pos=0.0); nchk = 0
for ds in "abc":
    for adj, conf, classes in (("BASE", BASE, CN), ("CONF6", CONF6, ["발현", "스플라이싱"])):
        for c in classes:
            names, obs, kinds, nul = call(DATA[ds], conf, f"S_{c}", np.random.default_rng(20261115), f"K_{ds}_{adj}_{EN[c]}"); STORE[(ds, adj, c)] = (names, obs, kinds, nul)
            gws = np.array([x.startswith("L") for x in names]); flag = np.isin(names, list(TWO))
            for sn, m in (("ALL75", np.ones(len(names), bool)), ("G50", gws), ("A25", ~gws), ("G48_표시제외", gws & ~flag), ("N73_두영역제외", ~flag)):
                r = summ(names, obs, kinds, nul, m); key = f"{TAG[ds]}|{adj}|{c}|{sn}"
                if sn != "N73_두영역제외":
                    st = K1N[key]; r["stored"] = {k: st[k] for k in ("rho", "p", "null_mean", "null95", "frac_pos", "n_loci")}
                    for k in worst: worst[k] = max(worst[k], abs(r["as_stored"][k] - st[k]))
                    assert r["as_stored"]["n_loci"] == st["n_loci"]; nchk += 1
                RK[key] = r
            a = RK[f"{TAG[ds]}|{adj}|{c}|ALL75"]
            P(f"  {ds} {adj:5s} {c:6s} | 75곳 저장 {a['as_stored']['rho']:+.4f} (P {a['as_stored']['p']:.4f}, 95% {a['as_stored']['null95']:+.4f}) → 정의된 {a['n_loci']}곳 {a['rho']:+.4f} (P {a['p']:.4f}, 95% {a['null95']:+.4f})   [{time.time() - t0:.0f}s]")
P(f"  저장값의 재현(k01_numbers.json, {nchk}개 조합): 최대 차이 " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
assert all(v < 1e-9 for v in worst.values()), worst
J["K"] = RK; J["verify_K"] = dict(n=nchk, max_abs_diff=worst)
wj = 0.0
for ds, jt in JT.items():
    for adj, classes in (("BASE", CN), ("CONF6", ["발현", "스플라이싱"])):
        for c in classes:
            a = RK[f"{TAG[ds]}|{adj}|{c}|ALL75"]["as_stored"]; st = J6N[f"{jt}|{adj}|{c}"]; wj = max(wj, abs(a["rho"] - st["rho"]), abs(a["p"] - st["p"]), abs(a["null95"] - st["null95"]), abs(a["frac_pos"] - st["frac_pos"]))
P(f"  j06_numbers.json의 75개 좌위 값(28개)도 같다: 최대 차이 {wj:.1e}"); assert wj < 1e-9
P("\n=== 묶음 J: exp1j j06의 73개 좌위 호출 ===")
RJ = {}; wj73 = 0.0
for ds, jt in (("b", "대리 제외 GWAS(73)"), ("c", "Bellenguez(73)")):
    X = DATA[ds]; X = X[~X.locus.isin(TWO)]
    for c in ["발현", "스플라이싱"]:
        names, obs, kinds, nul = call(X, BASE, f"S_{c}", np.random.default_rng(20261115), f"J73_{ds}_BASE_{EN[c]}"); r = summ(names, obs, kinds, nul); st = J6N[f"{jt}|BASE|{c}"]; r["stored"] = st
        wj73 = max(wj73, abs(r["as_stored"]["rho"] - st["rho"]), abs(r["as_stored"]["p"] - st["p"]), abs(r["as_stored"]["null95"] - st["null95"]), abs(r["as_stored"]["frac_pos"] - st["frac_pos"])); RJ[f"{jt}|BASE|{c}"] = r
        P(f"  {jt} {c}: 저장 {st['rho']:+.4f} (P {st['p']:.4f}) → 정의된 {r['n_loci']}곳 {r['rho']:+.4f} (P {r['p']:.4f})")
P(f"  저장값의 재현: 최대 차이 {wj73:.1e}"); assert wj73 < 1e-9
J["J73"] = RJ

P("\n=== 묶음 A: exp1f a01의 이동(seed 20260927; E5a → E5b의 난수 → E6) ===")
A01 = jload(F1F/"results"/"a01_numbers.json"); rng = np.random.default_rng(20260927); RA = {"e5a": {}, "e6": {}}; wa = dict(rho=0.0, p=0.0, null95=0.0); SA = {}
for c in CN:
    names, obs, kinds, nul = call(D, BASE, f"S_{c}", rng, f"A_e5a_{EN[c]}"); SA[("e5a", c)] = (names, obs, kinds, nul); r = summ(names, obs, kinds, nul); st = A01["e5a"][c]; r["stored"] = st
    for k in wa: wa[k] = max(wa[k], abs(r["as_stored"][k] - st[k]))
    flag = np.isin(names, list(TWO)); r["N73_두영역제외"] = summ(names, obs, kinds, nul, ~flag); RA["e5a"][c] = r
    P(f"  E5a {c:6s} 저장 {st['rho']:+.4f} (P {st['p']:.4f}, 95% {st['null95']:+.4f}) → 정의된 {r['n_loci']}곳 {r['rho']:+.4f} (P {r['p']:.4f}, 95% {r['null95']:+.4f})   [{time.time() - t0:.0f}s]")
CS = pd.read_csv(E1E/"results"/"e05_cs.csv"); e5b_p = {}
for c in CN:
    d = CS[f"d_{c}"].to_numpy(); o = d.mean(); nl = np.array([(d * rng.choice([-1, 1], len(d))).mean() for _ in range(10000)]); e5b_p[c] = float((1 + (nl >= o).sum()) / (len(nl) + 1))
we5b = max(abs(e5b_p[c] - A01["e5b"][c]["p"]) for c in CN); P(f"  E5b의 P 다섯이 저장값과 같다(흐름이 맞는지의 확인): 최대 차이 {we5b:.1e}; 신뢰 집합 {len(CS)}개"); assert we5b < 1e-12
for c in CN:
    names, obs, kinds, nul = call(D, CONF6, f"S_{c}", rng, f"A_e6_{EN[c]}"); SA[("e6", c)] = (names, obs, kinds, nul); r = summ(names, obs, kinds, nul); st = A01["e6"][c]; r["stored"] = st
    for k in wa: wa[k] = max(wa[k], abs(r["as_stored"][k] - st[k]))
    RA["e6"][c] = r
    P(f"  E6  {c:6s} 저장 {st['rho']:+.4f} (P {st['p']:.4f}, 95% {st['null95']:+.4f}) → 정의된 {r['n_loci']}곳 {r['rho']:+.4f} (P {r['p']:.4f}, 95% {r['null95']:+.4f})" + (f"  (나) {', '.join(x.split('_')[0] for x in r['undefined_b'])}" if r["undefined_b"] else "") + f"   [{time.time() - t0:.0f}s]")
P(f"  저장값의 재현(a01_numbers.json의 e5a·e6 열 개): 최대 차이 " + ", ".join(f"{k} {v:.1e}" for k, v in wa.items())); assert all(v < 1e-9 for v in wa.values()), wa
J["A"] = RA; J["verify_A"] = dict(max_abs_diff=wa, e5b_p_max_abs_diff=we5b)

P("\n=== 묶음 E: exp1e f04의 이동(seed 20261006; A 기본 → A 위치 보정 → 151개 → B) ===")
E8T = (E1E/"results"/"e8"/"e8_tests.txt").read_text(encoding="utf-8")
def e8(block, cls):
    m = re.search(cls + r"\s+\S+ ([+-][\d.]+)(?: \(귀무 95 % ([+-][\d.]+)\))? 단측 p ([\d.]+)(?: \| 양의 좌위 (\d+)%)?", block); return dict(rho=float(m.group(1)), null95=(float(m.group(2)) if m.group(2) else None), p=float(m.group(3)), frac_pos_pct=(int(m.group(4)) if m.group(4) else None))
E8B = dict(main=E8T[E8T.index("=== E8 주 검정"):E8T.index("=== E8-S1")], adj=E8T[E8T.index("=== E8-S1"):E8T.index("=== 기술: 집합 A")], p151=E8T[E8T.index("=== 기술: 원래 75 + A"):E8T.index("=== 기술: 집합 B")], B=E8T[E8T.index("=== 기술: 집합 B"):])
rng = np.random.default_rng(20261006); RE = {"main": {}, "adj": {}, "p151": {}, "B": {}}; ok_txt = True; ntxt = 0
def cmp_text(r, st):
    global ok_txt, ntxt
    a = r["as_stored"]; ok = f"{a['rho']:+.4f}" == f"{st['rho']:+.4f}" and f"{a['p']:.4f}" == f"{st['p']:.4f}"
    if st["null95"] is not None: ok &= f"{a['null95']:+.4f}" == f"{st['null95']:+.4f}"
    if st["frac_pos_pct"] is not None: ok &= f"{a['frac_pos']:.0%}" == f"{st['frac_pos_pct']}%"
    ok_txt &= ok; ntxt += 1; return ok
for blk, X, conf, classes in (("main", A, BASE, CN), ("adj", A, CONF6_A, ["발현", "스플라이싱"]), ("p151", PO, BASE, ["발현", "스플라이싱"]), ("B", B, BASE, CN)):
    for c in classes:
        names, obs, kinds, nul = call(X, conf, f"S_{c}", rng, f"E_{blk}_{EN[c]}"); r = summ(names, obs, kinds, nul); st = e8(E8B[blk], c); r["stored_text"] = st; ok = cmp_text(r, st); RE[blk][c] = r
        P(f"  {blk:5s} {c:6s} 저장 {st['rho']:+.4f} (P {st['p']:.4f}) [재현 {'같음' if ok else '다름: ' + format(r['as_stored']['rho'], '+.4f') + ' P ' + format(r['as_stored']['p'], '.4f')}] → 정의된 {r['n_loci']}/{r['n_loci_total']}곳 {r['rho']:+.4f} (P {r['p']:.4f}, 95% {r['null95']:+.4f})   [{time.time() - t0:.0f}s]")
P(f"  저장값의 재현(e8_tests.txt의 {ntxt}줄, 적힌 자리까지): {'모두 같음' if ok_txt else '다른 줄 있음'}"); assert ok_txt
J["E"] = RE

P(f"\n빠른 식 대 원래 식(정의된 좌위마다 이동 셋, {CHK['n_fast_checked']:,}번): 최대 차이 {CHK['fast_vs_slow']:.1e}")
P(f"값이 모두 같은 좌위에서 원래 식의 귀무값이 관측값과 똑같다({CHK['n_const_checked']:,}번, 이동 셋씩): {CHK['const_null_equal']}"); assert CHK["const_null_equal"]
same_p = True; aff = 0.0; changed_p = []
def walk(d, path=""):
    global same_p, aff
    if isinstance(d, dict) and "as_stored" in d:
        if d["n_loci"] < d["n_loci_total"]:
            if not d["undefined_b"]:
                same_p &= (d["p"] == d["as_stored"]["p"]); L = d["n_loci_total"]; aff = max(aff, abs(d["null95"] - (L * d["as_stored"]["null95"] - d["noise_sum"]) / d["n_loci"]), abs(d["rho"] - (L * d["as_stored"]["rho"] - d["noise_sum"]) / d["n_loci"]))
            elif d["p"] != d["as_stored"]["p"]: changed_p.append((path, d["as_stored"]["p"], d["p"]))
        for k, v in d.items():
            if isinstance(v, dict) and k not in ("as_stored", "stored", "stored_text"): walk(v, path + "/" + k)
    elif isinstance(d, dict):
        for k, v in d.items(): walk(v, path + "/" + k)
walk(J)
P(f"(가)만 있는 분석에서 P가 그대로다: {same_p}; 환산식((L × 저장된 값 − 잡음의 합) / 정의된 좌위 수)과의 최대 차이 {aff:.1e}"); assert same_p and aff < 1e-12
P("(나)가 있는 분석에서 P가 바뀐 곳: " + ("; ".join(f"{p} {a:.4f} → {b:.4f}" for p, a, b in changed_p) or "없음"))
J["verify"] = dict(CHK, p_unchanged_when_only_a=same_p, affine_max_abs_diff=aff, p_changed_with_b=[dict(path=p, stored=a, new=b) for p, a, b in changed_p], e8_text_reproduced=ok_txt, n_e8_text=ntxt)
jdump(J, RES/"n02_numbers.json"); P.save(RES/"n02_null.txt"); P(f"끝 [{time.time() - t0:.0f}s]")
