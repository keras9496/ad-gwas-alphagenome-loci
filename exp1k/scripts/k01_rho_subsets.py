"""Within-locus correlation in subsets of regions (the 50 regions, the 25 additional regions), with
circular-shift permutations: per-locus observed and null correlations are computed once for the 75 loci
and averaged over each subset, for the discovery GWAS, the larger GWAS and the SNVs common to both.
Runs the preparation part of e05.
Reads:  exp1e/scripts/e05_tests_1e2.py and its inputs; <data>/exp1j/noproxy_analysis_snvs.parquet;
        exp1j/results/j06_numbers.json, j06_locus_rho.csv
Writes: results/k01_rho_subsets.txt, k01_locus_rho.csv, k01_numbers.json
Run:    python k01_rho_subsets.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, sys, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent
E1E = ROOT/"exp1e"; J1 = ROOT/"exp1j"/"results"; EX = Path("D:/AD_GWAS_Atlas_data/exp1j")
SEED = 20261115; NPERM = 1000; LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
src = (E1E/"scripts"/"e05_tests_1e2.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e05_tests_1e2.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(src[:src.index("# ---------- E4 ----------")], g)
    g["BASE"] = ["ldscore", "maf", "log_tss"]
    exec(src[src.index('grp = {"coding"'):src.index('P("  결과 유형 분포')], g)
D, CN, BASE, CONF6 = g["D"], g["CN"], g["BASE"], g["CONF6"]
P(f"원래 분석 SNV {len(D):,} (좌위 {D.locus.nunique()}: L {D.locus[D.locus.str.startswith('L')].nunique()}, R {D.locus[D.locus.str.startswith('R')].nunique()}); 종류 {CN}; 위치 보정 변수 {len(CONF6)}개")

def rres(v, Z):
    rv = stats.rankdata(v); Zr = np.column_stack([np.ones(len(v))] + [stats.rankdata(z) for z in Z.T]); return rv - Zr @ np.linalg.lstsq(Zr, rv, rcond=None)[0]
def rho_mat(X, col, conf, nperm=NPERM):
    rng = np.random.default_rng(SEED); obs, nul, names = [], [], []
    for lc, gd in X.groupby("locus", sort=False):
        Z = gd[conf].to_numpy(float); Z = Z[:, Z.std(0) > 0]; y = rres(gd.chi2.to_numpy(), Z); s = gd[col].to_numpy(float); n = len(s)
        obs.append(np.corrcoef(rres(s, Z), y)[0, 1]); names.append(lc)
        if nperm:
            sh = rng.integers(max(1, n // 20), n - max(1, n // 20), nperm); nul.append([np.corrcoef(rres(np.roll(s, k), Z), y)[0, 1] for k in sh])
    return np.array(names), np.array(obs), (np.array(nul) if nperm else None)
def summ(obs, nul, m):
    o = obs[m].mean(); nb = nul[m].mean(0)
    return dict(rho=float(o), p=float((1 + (nb >= o).sum()) / (len(nb) + 1)), null_mean=float(nb.mean()), null95=float(np.quantile(nb, .95)), frac_pos=float(np.mean(obs[m] > 0)), n_loci=int(m.sum()))

NS = pd.read_parquet(EX/"noproxy_analysis_snvs.parquet"); NS = NS[NS.in_original][["locus", "atlas_variant", "chi2", "maf"]].rename(columns={"chi2": "chi2_new", "maf": "maf_new"})
Dm = D.merge(NS, on=["locus", "atlas_variant"], how="left"); assert len(Dm) == len(D) and (Dm.atlas_variant.to_numpy() == D.atlas_variant.to_numpy()).all()
keep = Dm.chi2_new.notna().to_numpy()
OLD = Dm[keep].copy(); NEW = Dm[keep].copy(); NEW["chi2"] = NEW.chi2_new; NEW["maf"] = NEW.maf_new
DATA = [("a_Bellenguez_전체", D), ("b_대리제외GWAS_공통", NEW), ("c_Bellenguez_공통", OLD)]
P(f"자료: (a) Bellenguez 전체 {len(D):,} SNV | (b)(c) 공통 집합 {int(keep.sum()):,} SNV")

RES = {}; LR = {}; STORE = {}
def run(tag, X, conf, cname, classes):
    for c in classes:
        names, obs, nul = rho_mat(X, f"S_{c}", conf); STORE[(tag, cname, c)] = (names, obs, nul); LR[f"{tag}|{cname}|{c}"] = pd.Series(obs, index=names)
        gws = np.array([x.startswith("L") for x in names]); flag = np.isin(names, list(LDFLAG))
        for sname, m in [("ALL75", np.ones(len(names), bool)), ("G50", gws), ("A25", ~gws), ("G48_표시제외", gws & ~flag)]:
            r = summ(obs, nul, m); RES[f"{tag}|{cname}|{c}|{sname}"] = r
        a, b, cc, d_ = (RES[f"{tag}|{cname}|{c}|{s}"] for s in ["ALL75", "G50", "A25", "G48_표시제외"])
        P(f"  {tag:18s} {cname:5s} {c:6s} | 75곳 {a['rho']:+.4f} P {a['p']:.4f} | G50 {b['rho']:+.4f} (귀무 95% {b['null95']:+.4f}) P {b['p']:.4f} 양 {b['frac_pos']:.0%} | A25 {cc['rho']:+.4f} (귀무 95% {cc['null95']:+.4f}) P {cc['p']:.4f} 양 {cc['frac_pos']:.0%} | G48 {d_['rho']:+.4f} P {d_['p']:.4f}")
P("\n=== 기본 보정(LD 점수, MAF, TSS 거리): 발현·스플라이싱은 단측 α 0.025, 나머지는 기술 ===")
for tag, X in DATA: run(tag, X, BASE, "BASE", CN)
P("\n=== 위치 보정(VEP 결과 유형 + 엑손 경계 거리 추가): 단측 α 0.05 ===")
for tag, X in DATA: run(tag, X, CONF6, "CONF6", ["발현", "스플라이싱"])

P("\n=== 구현 점검 ===")
REF = {("발현", "BASE"): 0.0176, ("스플라이싱", "BASE"): 0.0281, ("발현", "CONF6"): 0.0112, ("스플라이싱", "CONF6"): 0.0104}
for (c, cf), ref in REF.items():
    v = RES[f"a_Bellenguez_전체|{cf}|{c}|ALL75"]["rho"]; assert abs(v - ref) < 1e-4, (c, cf, v, ref)
P("  (1) 자료 (a) 75개 좌위의 관측 ρ̄가 e05 출력과 같다: " + ", ".join(f"{c} {cf} {RES[f'a_Bellenguez_전체|{cf}|{c}|ALL75']['rho']:+.4f}" for (c, cf) in REF))
J6 = json.load(open(J1/"j06_numbers.json", encoding="utf-8"))["rho"]; L6 = pd.read_csv(J1/"j06_locus_rho.csv", index_col=0)
MAP = {"b_대리제외GWAS_공통": "대리 제외 GWAS", "c_Bellenguez_공통": "Bellenguez(같은 집합)"}; nchk = 0
for tag, jt in MAP.items():
    for cname, classes in [("BASE", CN), ("CONF6", ["발현", "스플라이싱"])]:
        for c in classes:
            a = RES[f"{tag}|{cname}|{c}|ALL75"]; b = J6[f"{jt}|{cname}|{c}"]
            assert abs(a["rho"] - b["rho"]) < 1e-12 and abs(a["p"] - b["p"]) < 1e-12, (tag, cname, c, a, b)
            lr = LR[f"{tag}|{cname}|{c}"]; assert np.allclose(lr.to_numpy(), L6[f"{jt}|{cname}|{c}"].reindex(lr.index).to_numpy(), atol=1e-12); nchk += 1
P(f"  (2) 자료 (b)(c) 75개 좌위의 ρ̄, P, 좌위별 ρ가 exp1j j06의 값과 같다({nchk}개 검정).")
SEEN = {"c_Bellenguez_공통|BASE|발현|G50": 0.026, "c_Bellenguez_공통|BASE|발현|A25": 0.002, "b_대리제외GWAS_공통|BASE|발현|G50": 0.023, "b_대리제외GWAS_공통|BASE|발현|A25": 0.020}
for k, ref in SEEN.items(): assert abs(RES[k]["rho"] - ref) < 6e-4, (k, RES[k]["rho"], ref)
P("  (3) 부분 집합 평균 넷: " + ", ".join(f"{RES[k]['rho']:+.4f}" for k in SEEN))

P("\n=== 요약: 발현 ===")
for tag, _ in DATA:
    for cname, al in [("BASE", 0.025), ("CONF6", 0.05)]:
        b = RES[f"{tag}|{cname}|발현|G50"]; a = RES[f"{tag}|{cname}|발현|A25"]
        P(f"  {tag:18s} {cname:5s} G50 ρ̄ {b['rho']:+.4f}, 단측 P {b['p']:.4f} ({'P < α' if b['p'] < al else 'P ≥ α'}, α {al}) | A25 ρ̄ {a['rho']:+.4f}, P {a['p']:.4f} (기술)")
P("\n=== 요약: 스플라이싱 ===")
for tag, _ in DATA:
    for cname, al in [("BASE", 0.025), ("CONF6", 0.05)]:
        b = RES[f"{tag}|{cname}|스플라이싱|G50"]; a = RES[f"{tag}|{cname}|스플라이싱|A25"]
        P(f"  {tag:18s} {cname:5s} G50 ρ̄ {b['rho']:+.4f}, 단측 P {b['p']:.4f} ({'P < α' if b['p'] < al else 'P ≥ α'}, α {al}) | A25 ρ̄ {a['rho']:+.4f}, P {a['p']:.4f} (기술)")
J["rho"] = RES; J["n_snv"] = dict(a=int(len(D)), bc=int(keep.sum())); J["seed"] = SEED; J["nperm"] = NPERM
pd.DataFrame(LR).to_csv(OUT/"k01_locus_rho.csv")
(OUT/"k01_rho_subsets.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"k01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
