"""Resampling intervals of the mean within-locus correlation (loci resampled 10,000 times, percentile).
Per-locus position-adjusted values of the sub-threshold regions are obtained by running
exp1e/scripts/f04_e8_tests.py with replaced lines.
Reads:  exp1k/results/k01_locus_rho.csv; exp1e/results/e8/e8_locus_rho.csv
Writes: results/part2/e8/ (outputs of f04, e8_locus_rho_conf6.csv), m09_rho_ci.csv, m09_rho_ci.txt, m09_numbers.json
Run:    python m09_rho_ci.py
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}; P2 = RES/"part2"; OUT8 = P2/"e8"; OUT8.mkdir(parents=True, exist_ok=True); SEED = 20261118; NB = 10000
if not (OUT8/"e8_locus_rho_conf6.csv").exists():
    SRC = ROOT/"exp1e"/"scripts"/"f04_e8_tests.py"; src = SRC.read_text(encoding="utf-8")
    src = subst(src, 'EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results"/"e8"; RES.mkdir(parents=True, exist_ok=True)', f'RES = Path(r"{OUT8}")')
    src = subst(src, 'rb, nb, p, fp, _ = rho_bar(A, f"S_{c}", CONF6)', 'rb, nb, p, fp, _per6 = rho_bar(A, f"S_{c}", CONF6); ROWS6_1L[c] = _per6; MEAN6_1L[c] = (rb, p)')
    ns = {"__file__": str(SRC), "__name__": "f04_wrapped", "ROWS6_1L": {}, "MEAN6_1L": {}}
    exec(compile(src, str(SRC), "exec"), ns)
    pd.DataFrame(ns["ROWS6_1L"]).rename_axis("locus").to_csv(OUT8/"e8_locus_rho_conf6.csv")
    (OUT8/"conf6_means.json").write_text(json.dumps({k: [float(v[0]), float(v[1])] for k, v in ns["MEAN6_1L"].items()}, ensure_ascii=False), encoding="utf-8")
E6 = pd.read_csv(OUT8/"e8_locus_rho_conf6.csv", index_col=0); M6 = json.loads((OUT8/"conf6_means.json").read_text(encoding="utf-8"))
E0 = pd.read_csv(ROOT/"exp1e"/"results"/"e8"/"e8_locus_rho.csv", index_col=0); E0n = pd.read_csv(OUT8/"e8_locus_rho.csv", index_col=0)
ok_base = np.allclose(E0.to_numpy(float), E0n.reindex(E0.index)[E0.columns].to_numpy(float), atol=1e-12, equal_nan=True)
P(f"독립 영역 76개: 래퍼가 저장된 좌위별 값(보정 전)을 재현함: {ok_base}; 위치 보정 뒤 평균(순열 P): " + ", ".join(f"{k} {v[0]:.4f} ({v[1]:.3f})" for k, v in M6.items()) + f"; 좌위별 값의 평균 {E6['발현'].mean():.4f}, {E6['스플라이싱'].mean():.4f}")
J["e8_conf6"] = dict(reproduced_base=bool(ok_base), means=M6)
assert ok_base and abs(M6["발현"][0] - 0.010) < 6e-4 and abs(M6["스플라이싱"][0] - 0.013) < 6e-4, M6
K = pd.read_csv(K1/"k01_locus_rho.csv", index_col=0); rng = np.random.default_rng(SEED)
def ci(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]; n = len(x); bs = x[rng.integers(0, n, (NB, n))].mean(1); lo, hi = np.quantile(bs, [.025, .975]); return n, float(x.mean()), float(lo), float(hi)
rows = []
def add(data, adj, cls, x, subset="all"):
    n, mu, lo, hi = ci(x); rows.append(dict(data=data, subset=subset, adjustment=adj, feature_class=cls, n_loci=n, rho_bar=mu, ci_lo=lo, ci_hi=hi, ci_excludes_zero=bool(lo > 0 or hi < 0)))
EN = {"발현": "expression", "스플라이싱": "splicing", "조절": "regulatory", "단백질": "protein", "보존": "conservation"}; is50 = K.index.str.startswith("L")
for pre, nm in [("a_Bellenguez_전체", "discovery GWAS, 75 regions"), ("b_대리제외GWAS_공통", "larger GWAS, 75 regions")]:
    for adj, an in [("BASE", "base covariates"), ("CONF6", "with genic position")]:
        for c in (EN if adj == "BASE" else ["발현", "스플라이싱"]):
            add(nm, an, EN[c], K[f"{pre}|{adj}|{c}"]); add(nm, an, EN[c], K.loc[is50, f"{pre}|{adj}|{c}"], "50 genome-wide significant loci"); add(nm, an, EN[c], K.loc[~is50, f"{pre}|{adj}|{c}"], "25 additional regions")
for c in EN: add("discovery GWAS, 76 independent regions", "base covariates", EN[c], E0[c])
for c in ["발현", "스플라이싱"]: add("discovery GWAS, 76 independent regions", "with genic position", EN[c], E6[c])
T = pd.DataFrame(rows); T.to_csv(P2/"m09_rho_ci.csv", index=False, encoding="utf-8-sig"); J["table"] = rows
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
P("\n발현·스플라이싱 점수 12점(전체 영역)과 구간:"); P(T[(T.subset == "all") & T.feature_class.isin(["expression", "splicing"])].round(4).to_string(index=False))
P("\n다섯 부류(발견 GWAS, 75개 영역, 보정 전):"); P(T[(T.subset == "all") & (T.data == "discovery GWAS, 75 regions") & (T.adjustment == "base covariates")].round(4).to_string(index=False))
P("\n유의 좌위 50개와 추가 영역 25개:"); P(T[(T.subset != "all") & T.feature_class.isin(["expression", "splicing"])].round(4).to_string(index=False))
P.save(P2/"m09_rho_ci.txt"); (P2/"m09_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
