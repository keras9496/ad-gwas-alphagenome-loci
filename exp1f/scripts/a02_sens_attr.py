"""(1) Mean within-locus correlation of the expression and splicing scores without the two regions in which
SuSiE did not converge; (2) distribution of the largest attribution class among missense variants and the
score quantile of a missense control variant. Runs the preparation part of a01.
Reads:  exp1f/scripts/a01_matrix_oracle.py and its inputs
Writes: results/a02_numbers.json
Run:    python a02_sens_attr.py
"""
import warnings; warnings.filterwarnings("ignore")
import json
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"
src = (HERE/"scripts"/"a01_matrix_oracle.py").read_text(encoding="utf-8")
g = {"__file__": str(HERE/"scripts"/"a01_matrix_oracle.py")}
exec(src[:src.index('P("\\n=== 재현: E5a')], g)
D, rres, CN = g["D"], g["rres"], g["CN"]; rng = np.random.default_rng(20261109)
def rho_bar(col, conf, Dd, nperm=1000):
    obs, nul = [], []
    for lc, gg in Dd.groupby("locus", sort=False):
        Z = gg[conf].to_numpy(float); Z = Z[:, Z.std(0) > 0]; y = rres(gg.chi2.to_numpy(), Z); s = gg[col].to_numpy(float); n = len(s)
        obs.append(np.corrcoef(rres(s, Z), y)[0, 1]); sh = rng.integers(max(1, n // 20), n - max(1, n // 20), nperm); nul.append([np.corrcoef(rres(np.roll(s, k), Z), y)[0, 1] for k in sh])
    o, N = np.array(obs), np.array(nul); nb = N.mean(0); return float(o.mean()), float((1 + (nb >= o.mean()).sum()) / (len(nb) + 1))
J = {}
Dx = D[~D.locus.str[:4].isin(["L006", "L028"])]
for c in ["발현", "스플라이싱"]:
    r, p = rho_bar(f"S_{c}", ["ldscore", "maf", "log_tss"], Dx); J[f"excl_L006_L028|{c}"] = dict(rho=r, p=p, loci=int(Dx.locus.nunique())); print(c, "L006·L028 제외", f"ρ̄ {r:+.4f} 단측 p {p:.4f}")
X = Path("D:/AD_GWAS_Atlas_data/exp1e")
A = pd.concat([pd.read_parquet(f) for f in sorted(X.glob("part_*.parquet"))], ignore_index=True).drop_duplicates("atlas_variant")
print("Atlas 열:", [c for c in A.columns if not c.startswith("fi_")][:20])
CLS = g["CLS"]
col = lambda f: f"fi_{f}" if f in ("MERGED_SPLICING", "ALPHAMISSENSE", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST", "CACTUS_241_WAY", "PHASTCONS_470_WAY") else f"fi_MAX_ABS_{f}"
Kab = np.column_stack([sum(np.abs(A[col(x)].astype(float).fillna(0)) for x in CLS[c]) for c in CN]); tot = Kab.sum(1)
dom = pd.Series(np.where(tot > 0, Kab.argmax(1), -1), index=A.atlas_variant.to_numpy())
ms = D.loc[D.missense == 1, "atlas_variant"]; dd = dom.loc[ms].map(lambda k: CN[k] if k >= 0 else "없음").value_counts(normalize=True)
J["missense_dominant_class"] = {k: float(v) for k, v in dd.items()}; print("미스센스 우세 기여도 종류:", J["missense_dominant_class"])
qcol = [c for c in A.columns if "quant" in c.lower()]
if qcol:
    pr = A[A.atlas_variant == D.loc[D.variant_id == "rs1859788", "atlas_variant"].iat[0]]; J["pilra_avi_quantile"] = float(pr[qcol[0]].iat[0]); print("PILRA Atlas AVI 분위수", qcol[0], J["pilra_avi_quantile"])
(OUT/"a02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding="utf-8")
