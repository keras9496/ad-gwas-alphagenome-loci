"""Shared by the scripts of exp1m: paths, data preparation (preparation parts of e05, f04 and j06), the
within-locus partial correlation, detection of loci at which it is undefined, and the null computation.
"""
import io, sys, json, contextlib, warnings
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; HERE = ROOT/"exp1m"; RES = HERE/"results"; RES.mkdir(exist_ok=True); CACHE = RES/"cache"; CACHE.mkdir(exist_ok=True)
E1E = ROOT/"exp1e"; F1F = ROOT/"exp1f"; J1 = ROOT/"exp1j"/"results"; K1 = ROOT/"exp1k"/"results"; L2 = ROOT/"exp1l"/"results"/"part2"
EX = Path("D:/AD_GWAS_Atlas_data/exp1j"); TWO = ("L006_chr11_60254k", "L028_chr16_30010k")
CN = ["발현", "조절", "스플라이싱", "단백질", "보존"]; EN = {"발현": "expression", "조절": "regulatory", "스플라이싱": "splicing", "단백질": "protein", "보존": "conservation"}
BASE = ["ldscore", "maf", "log_tss"]; NPERM = 1000; TOL_B = 1e-8

class Tee:
    def __init__(self): self.lines = []
    def __call__(self, *x):
        s = " ".join(str(i) for i in x); print(s, flush=True); self.lines.append(s)
    def save(self, path): Path(path).write_text("\n".join(self.lines), encoding="utf-8")

def subst(src, old, new, count=1):
    n = src.count(old)
    if n != count: raise SystemExit(f"바꿀 줄이 {n}번 나옴(기대 {count}): {old[:80]}")
    return src.replace(old, new)

def load_75():
    src = (E1E/"scripts"/"e05_tests_1e2.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e05_tests_1e2.py")}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(src[:src.index("# ---------- E4 ----------")], g)
        g["BASE"] = list(BASE)
        exec(src[src.index('grp = {"coding"'):src.index('P("  결과 유형 분포')], g)
    D, conf6 = g["D"], g["CONF6"]; assert g["CN"] == CN and len(D) == 111_446 and D.locus.nunique() == 75
    return D, conf6

def load_common(D):
    NS = pd.read_parquet(EX/"noproxy_analysis_snvs.parquet"); NS = NS[NS.in_original][["locus", "atlas_variant", "chi2", "maf"]].rename(columns={"chi2": "chi2_new", "maf": "maf_new"})
    Dm = D.merge(NS, on=["locus", "atlas_variant"], how="left"); assert len(Dm) == len(D) and (Dm.atlas_variant.to_numpy() == D.atlas_variant.to_numpy()).all()
    keep = Dm.chi2_new.notna().to_numpy(); OLD = Dm[keep].copy(); NEW = Dm[keep].copy(); NEW["chi2"] = NEW.chi2_new; NEW["maf"] = NEW.maf_new
    assert int(keep.sum()) == 109_141
    return NEW, OLD

def load_e8():
    SRC = E1E/"scripts"/"f04_e8_tests.py"; src = SRC.read_text(encoding="utf-8")
    src = subst(src, 'EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results"/"e8"; RES.mkdir(parents=True, exist_ok=True)', f'RES = Path(r"{CACHE}")')
    g = {"__file__": str(SRC), "__name__": "f04_prep"}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(src[:src.index("# ---- ρ̄ (e05와 같은 코드)")], g)
        D, D0, K = g["D"], g["D0"], g["K"]; assert g["CN"] == CN and not g["DRY"]
        A = D[D.set == "A"].copy(); B = D[D.set == "B"].copy(); g["A"] = A; g["BASE"] = list(BASE)
        exec(src[src.index('grp = {"coding"'):src.index('P(f"  VEP 있음')], g)
        A, conf6 = g["A"], g["CONF6"]
    PO = pd.concat([D0[K + ["log_tss", "set"] + [f"S_{c}" for c in CN]], A[K + ["log_tss", "set"] + [f"S_{c}" for c in CN]]], ignore_index=True).sort_values(["locus", "pos"]).reset_index(drop=True)
    assert A.locus.nunique() == 76 and len(A) == 110_121 and B.locus.nunique() == 159 and PO.locus.nunique() == 151
    return A, conf6, B, PO, D0

def rres(v, Z):
    rv = stats.rankdata(v); Zr = np.column_stack([np.ones(len(v))] + [stats.rankdata(z) for z in Z.T]); return rv - Zr @ np.linalg.lstsq(Zr, rv, rcond=None)[0]

def locus_prep(g, conf):
    Z = g[conf].to_numpy(float); Z = Z[:, Z.std(0) > 0]; y = rres(g.chi2.to_numpy(), Z)
    Zr = np.column_stack([np.ones(len(g))] + [stats.rankdata(z) for z in Z.T]); Uf, sv, _ = np.linalg.svd(Zr, full_matrices=False)
    U = Uf[:, sv > sv.max() * max(Zr.shape) * np.finfo(float).eps]
    return Z, y, U

def observe(s, Z, y):
    res = rres(s, Z); rho = float(np.corrcoef(res, y)[0, 1]); r = stats.rankdata(s); rc = r - r.mean()
    if np.ptp(s) == 0: return rho, "a"
    if np.linalg.norm(res) < TOL_B * np.linalg.norm(rc): return rho, "b"
    return rho, ""

def null_fast(r, U, y, shifts, chunk=250):
    n = len(r); out = np.empty(len(shifts)); yn = np.linalg.norm(y); base = np.arange(n)[None, :]
    for a in range(0, len(shifts), chunk):
        idx = (base - shifts[a:a + chunk, None]) % n; Rk = r[idx]; Res = Rk - (Rk @ U) @ U.T
        out[a:a + chunk] = (Res @ y) / (np.linalg.norm(Res, axis=1) * yn)
    return out

def null_slow(s, Z, y, shifts):
    return np.array([np.corrcoef(rres(np.roll(s, int(k)), Z), y)[0, 1] for k in shifts])

def draw_shifts(rng, n, nperm=NPERM):
    return rng.integers(max(1, n // 20), n - max(1, n // 20), nperm)

def jdump(obj, path):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
def jload(path): return json.loads(Path(path).read_text(encoding="utf-8"))
