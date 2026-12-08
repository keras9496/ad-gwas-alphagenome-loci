"""Mean within-locus partial Spearman correlation of the expression and splicing scores with the chi-square of
the larger GWAS, on the SNVs analysed in both GWAS (scores and covariates as in the discovery analysis;
chi-square and MAF from the larger GWAS), and on the same SNVs with the discovery statistics.
Runs the preparation part of e05.
Reads:  exp1e/scripts/e05_tests_1e2.py and its inputs; <data>/exp1j/noproxy_analysis_snvs.parquet
Writes: results/j06_rho.txt, j06_numbers.json, j06_locus_rho.csv
Run:    python j06_rho.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, sys, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; ROOT = HERE.parent; E1E = ROOT/"exp1e"; EX = Path("D:/AD_GWAS_Atlas_data/exp1j")
SEED = 20261115; LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
src = (E1E/"scripts"/"e05_tests_1e2.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e05_tests_1e2.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(src[:src.index("# ---------- E4 ----------")], g)
    g["BASE"] = ["ldscore", "maf", "log_tss"]
    exec(src[src.index('grp = {"coding"'):src.index('P("  결과 유형 분포')], g)
D, CN, BASE, CONF6 = g["D"], g["CN"], g["BASE"], g["CONF6"]
P(f"원래 분석 SNV {len(D):,} (좌위 {D.locus.nunique()}); 종류 {CN}; 위치 보정 변수 {len(CONF6)}개")

def rres(v, Z):
    rv = stats.rankdata(v); Zr = np.column_stack([np.ones(len(v))] + [stats.rankdata(z) for z in Z.T]); return rv - Zr @ np.linalg.lstsq(Zr, rv, rcond=None)[0]
def rho_bar(X, col, conf, nperm=1000):
    rng = np.random.default_rng(SEED); obs, nul, names = [], [], []
    for lc, gd in X.groupby("locus", sort=False):
        Z = gd[conf].to_numpy(float); Z = Z[:, Z.std(0) > 0]; y = rres(gd.chi2.to_numpy(), Z); s = gd[col].to_numpy(float); n = len(s)
        obs.append(np.corrcoef(rres(s, Z), y)[0, 1]); names.append(lc)
        if nperm:
            sh = rng.integers(max(1, n // 20), n - max(1, n // 20), nperm); nul.append([np.corrcoef(rres(np.roll(s, k), Z), y)[0, 1] for k in sh])
    o = np.array(obs)
    if not nperm: return o.mean(), None, np.nan, np.mean(o > 0), pd.Series(o, index=names)
    nb = np.array(nul).mean(0); return o.mean(), nb, (1 + (nb >= o.mean()).sum()) / (len(nb) + 1), np.mean(o > 0), pd.Series(o, index=names)

REF = {("발현", "BASE"): 0.0176, ("스플라이싱", "BASE"): 0.0281, ("발현", "CONF6"): 0.0112, ("스플라이싱", "CONF6"): 0.0104}
P("\n=== 구현 점검: 원래 자료 전체(Bellenguez)의 관측 ρ̄ 대 e05 출력 ===")
for (c, cf), ref in REF.items():
    rb = rho_bar(D, f"S_{c}", BASE if cf == "BASE" else CONF6, nperm=0)[0]; P(f"  {c} {cf}: {rb:+.4f} (e05 {ref:+.4f})"); assert abs(rb - ref) < 1e-4, (c, cf, rb, ref)
P("  통과.")

NS = pd.read_parquet(EX/"noproxy_analysis_snvs.parquet"); NS = NS[NS.in_original][["locus", "atlas_variant", "chi2", "maf"]].rename(columns={"chi2": "chi2_new", "maf": "maf_new"})
Dm = D.merge(NS, on=["locus", "atlas_variant"], how="left"); assert len(Dm) == len(D) and (Dm.atlas_variant.to_numpy() == D.atlas_variant.to_numpy()).all()
keep = Dm.chi2_new.notna().to_numpy()
OLD = Dm[keep].copy(); NEW = Dm[keep].copy(); NEW["chi2"] = NEW.chi2_new; NEW["maf"] = NEW.maf_new
P(f"\n공통 집합: {int(keep.sum()):,}/{len(D):,} SNV ({keep.mean():.1%}), 좌위 {NEW.locus.nunique()}; 좌위별 중앙 {int(NEW.groupby('locus').size().median())}")
P(f"  공통 집합에서 χ² 순위 상관(전체) {stats.spearmanr(OLD.chi2, NEW.chi2).statistic:.3f}; MAF 상관 {np.corrcoef(OLD.maf, NEW.maf)[0, 1]:.4f}")
J["n_common"] = int(keep.sum()); J["n_original"] = int(len(D))

res = {}; LR = {}
def run(X, tag, conf, cname, classes):
    for c in classes:
        rb, nb, p, fpos, per = rho_bar(X, f"S_{c}", conf); res[f"{tag}|{cname}|{c}"] = dict(rho=float(rb), p=float(p), null95=float(np.quantile(nb, .95)), frac_pos=float(fpos), n_loci=int(len(per))); LR[f"{tag}|{cname}|{c}"] = per
        P(f"  {tag:22s} {cname:6s} {c:6s} ρ̄ {rb:+.4f} (귀무 95% {np.quantile(nb, .95):+.4f}) 단측 P {p:.4f} | 양의 좌위 {fpos:.0%}")
P("\n=== B3. 기본 보정(LD 점수, MAF, TSS 거리): 발현·스플라이싱은 단측 α 0.025, 나머지는 기술 ===")
run(NEW, "대리 제외 GWAS", BASE, "BASE", CN); run(OLD, "Bellenguez(같은 집합)", BASE, "BASE", CN)
P("\n=== 위치 보정(VEP 결과 유형 + 엑손 경계 거리 추가): 단측 α 0.05 ===")
run(NEW, "대리 제외 GWAS", CONF6, "CONF6", ["발현", "스플라이싱"]); run(OLD, "Bellenguez(같은 집합)", CONF6, "CONF6", ["발현", "스플라이싱"])
P("\n=== 부: LD 불일치 표시 좌위(L006, L028) 제외 ===")
nf = ~NEW.locus.isin(LDFLAG)
run(NEW[nf], "대리 제외 GWAS(73)", BASE, "BASE", ["발현", "스플라이싱"]); run(OLD[nf], "Bellenguez(73)", BASE, "BASE", ["발현", "스플라이싱"])
J["rho"] = res
pd.DataFrame(LR).to_csv(OUT/"j06_locus_rho.csv")
a, b = LR["대리 제외 GWAS|BASE|발현"], LR["Bellenguez(같은 집합)|BASE|발현"]
P(f"\n기술: 좌위별 발현 ρ의 두 GWAS 사이 상관 {np.corrcoef(a, b)[0, 1]:.2f}; 부호가 같은 좌위 {int((np.sign(a) == np.sign(b)).sum())}/75")
J["locus_rho_corr_expr"] = float(np.corrcoef(a, b)[0, 1])
(OUT/"j06_rho.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j06_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
