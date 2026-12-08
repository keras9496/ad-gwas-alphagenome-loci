"""Observed within-locus correlation for each analysis and locus, and the loci at which the correlation is
undefined because the class score does not vary within the locus.
Reads:  the inputs of e05 and f04; <data>/exp1j/noproxy_analysis_snvs.parquet; stored per-locus values of exp1e,
        exp1f, exp1j, exp1k and exp1l
Writes: results/n01_locus_rho_raw.csv, n01_locus_rho.csv, n01_kind.csv, n01_observed.json, n01_observed.txt
Run:    python n01_observed.py
"""
import re, sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); J = {}
D, CONF6 = load_75(); NEW, OLD = load_common(D); A, CONF6_A, B, PO, D0 = load_e8()
P(f"자료: 발견 GWAS 75개 영역 SNV {len(D):,}; 공통 집합 {len(NEW):,}; 독립 영역 A {A.locus.nunique()}개 SNV {len(A):,}; B {B.locus.nunique()}개 SNV {len(B):,}; 151개 SNV {len(PO):,}")
P(f"위치 보정 변수: 75개 영역 {len(CONF6)}개, 독립 영역 {len(CONF6_A)}개")
CFG = []
CFG += [("a|BASE", D, BASE, CN), ("a|CONF6", D, CONF6, CN), ("b|BASE", NEW, BASE, CN), ("b|CONF6", NEW, CONF6, ["발현", "스플라이싱"]), ("c|BASE", OLD, BASE, CN), ("c|CONF6", OLD, CONF6, ["발현", "스플라이싱"]),
        ("A|BASE", A, BASE, CN), ("A|CONF6", A, CONF6_A, ["발현", "스플라이싱"]), ("PO|BASE", PO, BASE, ["발현", "스플라이싱"]), ("B|BASE", B, BASE, CN)]
RAW, KIND = {}, {}
for name, X, conf, classes in CFG:
    rows = {c: {} for c in classes}; kinds = {c: {} for c in classes}
    for lc, g in X.groupby("locus", sort=False):
        Z, y, U = locus_prep(g, conf)
        for c in classes:
            rho, kind = observe(g[f"S_{c}"].to_numpy(float), Z, y); rows[c][lc] = rho; kinds[c][lc] = kind
    for c in classes: RAW[f"{name}|{c}"] = pd.Series(rows[c]); KIND[f"{name}|{c}"] = pd.Series(kinds[c])
    P(f"  {name}: 좌위 {X.locus.nunique()}; " + "; ".join(f"{c} 정의 안 됨 (가){int((KIND[f'{name}|{c}'] == 'a').sum())}·(나){int((KIND[f'{name}|{c}'] == 'b').sum())}" for c in classes))
RAWD = pd.DataFrame(RAW); KD = pd.DataFrame(KIND).reindex(RAWD.index); DEF = RAWD.where(KD.fillna("") == "")
RAWD.rename_axis("locus").to_csv(RES/"n01_locus_rho_raw.csv", encoding="utf-8-sig"); DEF.rename_axis("locus").to_csv(RES/"n01_locus_rho.csv", encoding="utf-8-sig"); KD.rename_axis("locus").to_csv(RES/"n01_kind.csv", encoding="utf-8-sig")

P("\n=== 검증 1: 다시 계산한 좌위별 ρ 대 저장된 좌위별 값 ===")
K1L = pd.read_csv(K1/"k01_locus_rho.csv", index_col=0); J6L = pd.read_csv(J1/"j06_locus_rho.csv", index_col=0)
E8L = pd.read_csv(E1E/"results"/"e8"/"e8_locus_rho.csv", index_col=0); E8L6 = pd.read_csv(L2/"e8"/"e8_locus_rho_conf6.csv", index_col=0)
TAG = {"a": "a_Bellenguez_전체", "b": "b_대리제외GWAS_공통", "c": "c_Bellenguez_공통"}; JT = {"b": "대리 제외 GWAS", "c": "Bellenguez(같은 집합)"}
V1 = {}
def cmp_locus(key, stored, src):
    mine = RAWD[key].dropna(); st = stored.reindex(mine.index); assert st.notna().all(), (key, src)
    k = KD[key].reindex(mine.index).fillna(""); d = (mine - st).abs(); dd = float(d[k == ""].max()); du = float(d[k != ""].max()) if (k != "").any() else 0.0
    V1[f"{key} vs {src}"] = dict(max_abs_diff_defined=dd, max_abs_diff_undefined=du, n=int(len(mine))); return dd, du
worst_d = worst_u = 0.0
for ds in "abc":
    for adj, classes in (("BASE", CN), ("CONF6", ["발현", "스플라이싱"])):
        for c in classes:
            dd, du = cmp_locus(f"{ds}|{adj}|{c}", K1L[f"{TAG[ds]}|{adj}|{c}"], "k01_locus_rho.csv"); worst_d = max(worst_d, dd); worst_u = max(worst_u, du)
            if ds in JT: dd, du = cmp_locus(f"{ds}|{adj}|{c}", J6L[f"{JT[ds]}|{adj}|{c}"], "j06_locus_rho.csv"); worst_d = max(worst_d, dd); worst_u = max(worst_u, du)
for c in CN: dd, du = cmp_locus(f"A|BASE|{c}", E8L[c], "e8_locus_rho.csv"); worst_d = max(worst_d, dd); worst_u = max(worst_u, du)
for c in ["발현", "스플라이싱"]: dd, du = cmp_locus(f"A|CONF6|{c}", E8L6[c], "e8_locus_rho_conf6.csv"); worst_d = max(worst_d, dd); worst_u = max(worst_u, du)
P(f"  대조 {len(V1)}건: 정의된 좌위의 최대 차이 {worst_d:.2e}; 정의되지 않는 좌위(잡음값)의 최대 차이 {worst_u:.2e}")
J["verify1"] = dict(n=len(V1), max_abs_diff_defined=worst_d, max_abs_diff_undefined=worst_u, detail=V1); assert worst_d < 1e-9, worst_d
for c in ["발현", "스플라이싱"]:
    a = RAWD[f"a|BASE|{c}"].dropna(); p_ = RAWD[f"PO|BASE|{c}"].reindex(a.index); k = KD[f"a|BASE|{c}"].reindex(a.index).fillna("")
    assert float((a - p_).abs()[k == ""].max()) < 1e-9 and (KD[f"PO|BASE|{c}"].reindex(a.index).fillna("") == k).all(), c
P("  151개 집합의 75개 좌위: 값과 판정이 발견 GWAS 75개 영역과 같다.")

P("\n=== 검증 2: 정의되지 않는 좌위를 넣은 평균 대 저장된 ρ̄ ===")
A01 = jload(F1F/"results"/"a01_numbers.json"); K1N = jload(K1/"k01_numbers.json")["rho"]; J6N = jload(J1/"j06_numbers.json")["rho"]; E8T = (E1E/"results"/"e8"/"e8_tests.txt").read_text(encoding="utf-8")
def e8(block, cls):
    m = re.search(cls + r"\s+\S+ ([+-][\d.]+)(?: \(귀무 95 % ([+-][\d.]+)\))? 단측 p ([\d.]+)(?: \| 양의 좌위 (\d+)%)?", block); return float(m.group(1)), (float(m.group(2)) if m.group(2) else None), float(m.group(3)), (int(m.group(4)) if m.group(4) else None)
E8B = dict(main=E8T[E8T.index("=== E8 주 검정"):E8T.index("=== E8-S1")], adj=E8T[E8T.index("=== E8-S1"):E8T.index("=== 기술: 집합 A")], p151=E8T[E8T.index("=== 기술: 원래 75 + A"):E8T.index("=== 기술: 집합 B")], B=E8T[E8T.index("=== 기술: 집합 B"):])
is50 = lambda idx: np.array([x.startswith("L") for x in idx]); V2 = {}; worst2 = 0.0; worst2t = 0.0
def chk(key, mask_fn, stored, src, tol):
    global worst2, worst2t
    x = RAWD[key].dropna(); m = mask_fn(x.index); v = float(x[m].mean()); d = abs(v - stored); V2[f"{key} [{src}]"] = dict(mean_including=v, stored=stored, diff=d)
    if tol < 1e-6: worst2 = max(worst2, d)
    else: worst2t = max(worst2t, d)
    assert d < tol, (key, src, v, stored)
ALL = lambda idx: np.ones(len(idx), bool); G50 = is50; A25 = lambda idx: ~is50(idx); G48 = lambda idx: is50(idx) & ~np.isin(idx, TWO); N73 = lambda idx: ~np.isin(idx, TWO)
for c in CN: chk(f"a|BASE|{c}", ALL, A01["e5a"][c]["rho"], "a01 e5a", 1e-9); chk(f"a|CONF6|{c}", ALL, A01["e6"][c]["rho"], "a01 e6", 1e-9)
for ds in "abc":
    for adj, classes in (("BASE", CN), ("CONF6", ["발현", "스플라이싱"])):
        for c in classes:
            for sn, fn in (("ALL75", ALL), ("G50", G50), ("A25", A25), ("G48_표시제외", G48)): chk(f"{ds}|{adj}|{c}", fn, K1N[f"{TAG[ds]}|{adj}|{c}|{sn}"]["rho"], f"k01 {sn}", 1e-9)
            if ds in JT: chk(f"{ds}|{adj}|{c}", ALL, J6N[f"{JT[ds]}|{adj}|{c}"]["rho"], "j06", 1e-9)
for ds, jt in (("b", "대리 제외 GWAS(73)"), ("c", "Bellenguez(73)")):
    for c in ["발현", "스플라이싱"]: chk(f"{ds}|BASE|{c}", N73, J6N[f"{jt}|BASE|{c}"]["rho"], "j06 73", 1e-9)
for c in CN: chk(f"A|BASE|{c}", ALL, e8(E8B["main"], c)[0], "e8_tests 주 검정(글)", 6e-5); chk(f"B|BASE|{c}", ALL, e8(E8B["B"], c)[0], "e8_tests 집합 B(글)", 6e-5)
for c in ["발현", "스플라이싱"]: chk(f"A|CONF6|{c}", ALL, e8(E8B["adj"], c)[0], "e8_tests 위치 보정(글)", 6e-5); chk(f"PO|BASE|{c}", ALL, e8(E8B["p151"], c)[0], "e8_tests 151개(글)", 6e-5)
P(f"  대조 {len(V2)}건: 수로 저장된 값과의 최대 차이 {worst2:.2e}; 글(소수 넷째 자리)로 저장된 값과의 최대 차이 {worst2t:.2e}")
J["verify2"] = dict(n=len(V2), max_abs_diff_numeric=worst2, max_abs_diff_text=worst2t, detail=V2)

P("\n=== 정의되지 않는 좌위 ===")
J["undefined"] = {}
for key in RAWD.columns:
    k = KD[key].fillna(""); x = RAWD[key]; u = k[(k != "") & x.notna()]
    J["undefined"][key] = dict(n_loci=int(x.notna().sum()), n_defined=int(x.notna().sum() - len(u)), a=[l for l in u.index if u[l] == "a"], b=[l for l in u.index if u[l] == "b"], noise={l: float(x[l]) for l in u.index},
                               mean_including=float(x.dropna().mean()), mean_defined=float(DEF[key].dropna().mean()))
    if len(u): P(f"  {key}: 좌위 {int(x.notna().sum())} 가운데 {len(u)}개 — (가) {', '.join(l.split('_')[0] for l in u.index if u[l] == 'a') or '없음'}; (나) {', '.join(l.split('_')[0] for l in u.index if u[l] == 'b') or '없음'} | 평균 {x.dropna().mean():+.5f} → {DEF[key].dropna().mean():+.5f}")
none = [key for key in RAWD.columns if not (J['undefined'][key]['a'] or J['undefined'][key]['b'])]
P(f"  정의되지 않는 좌위가 없는 분석 {len(none)}개: " + ", ".join(none))
nb = sum(len(v["b"]) for v in J["undefined"].values()); P(f"  (나) 종류(값은 다르지만 잔차가 0)인 좌위: 모두 {nb}건")
jdump(J, RES/"n01_observed.json"); P.save(RES/"n01_observed.txt")
