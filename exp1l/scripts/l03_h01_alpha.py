"""Runs exp1h/scripts/h01_signals.py with the weight replaced.
pip: unchanged except for the output folder; the output is compared with the stored tables.
alpha: weight = alpha rescaled within the credible set; representative = highest-alpha candidate if the
lead is not a candidate.
Writes: results/h01_<mode>/ (all outputs of h01), l03_numbers.json
Run:    python l03_h01_alpha.py pip|alpha
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
OUTM = RES/("h01_pipcheck" if mode == "pip" else "h01_alpha"); OUTM.mkdir(exist_ok=True)
SRC = ROOT/"exp1h"/"scripts"/"h01_signals.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'OUT = Path(r"{OUTM}")')
src = subst(src, 'REG = pd.read_csv(OUT/"h00_locus_names.csv")', f'REG = pd.read_csv(Path(r"{H1}")/"h00_locus_names.csv")')
ns = {"__file__": str(SRC), "__name__": "h01_wrapped"}
if mode == "alpha":
    A = load_alpha()[["locus", "cs", "atlas_variant", "alpha"]].copy(); A["cs"] = A.cs.astype(float); ns["ALPHA_1L"] = A
    src = subst(src, 'PIPd = PIPd[PIPd.locus == PIPd.locus_D].drop(columns="locus_D")',
                'PIPd = PIPd[PIPd.locus == PIPd.locus_D].drop(columns="locus_D")\nPIPd = PIPd.merge(ALPHA_1L, on=["locus", "cs", "atlas_variant"], how="left"); assert PIPd.alpha.notna().all()')
    src = subst(src, 'w = pp.pip.to_numpy() / pp.pip.sum()', 'w = pp.alpha.to_numpy() / pp.alpha.sum()')
    src = subst(src, 'np.argmax(pp.pip.to_numpy())', 'np.argmax(pp.alpha.to_numpy())')
    src = subst(src, 'pip=float(pp.pip.iat[j]), w=float(w[j])', 'pip=float(pp.pip.iat[j]), alpha=float(pp.alpha.iat[j]), w=float(w[j])')
exec(compile(src, str(SRC), "exec"), ns)

SG, null_S, NPERM, LT = ns["SG"], ns["null_S"], ns["NPERM"], ns["LT"]
def summ(sub, tag):
    keys = [(r.locus, r.cs) for r in sub.itertuples()]; ob = 1 - sub.S_sig.to_numpy(); nul = 1 - np.vstack([null_S[k] for k in keys])
    T, Tn = ob.mean(), nul.mean(0); p = (1 + (Tn <= T).sum()) / (NPERM + 1)
    d = dict(n_ge2=len(sub), median_modal_share=float(sub.m.median()), mean_modal_share=float(sub.m.mean()), n_other_half=int((ob >= 0.5).sum()), frac_other_half=float((ob >= 0.5).mean()),
             mean_other=float(T), null_mean_other=float(Tn.mean()), p_other=float(p), null_frac_other_half=float((nul >= 0.5).mean(0).mean()),
             median_pred_gene_share=float(sub.pred_gene_share.median()), n_gene_gt_class=int((sub.pred_gene_share - sub.m > 1e-9).sum()),
             median_n_cand=float(sub.n_cand.median()), median_neff=float(sub.neff.median()))
    print(f"[{mode}] {tag}: 유효 후보 2 이상 {d['n_ge2']} | 최빈 부류 몫 중앙 {d['median_modal_share']:.3f} | 다른 부류에 절반 이상 {d['n_other_half']}/{d['n_ge2']} | 다른 부류 무게 평균 {d['mean_other']:.3f} (위치 맞춤 {d['null_mean_other']:.3f}, P {d['p_other']:.3f}; 위치 맞춤에서 절반 이상 {d['null_frac_other_half']:.0%}) | 예측 유전자 몫 중앙 {d['median_pred_gene_share']:.3f}, 부류보다 큼 {d['n_gene_gt_class']}")
    return d
J = {"mode": mode}
for tag, S in [("s83", SG[~SG.locus.isin(TWO)]), ("s95", SG)]:
    S2 = S[S.neff >= 2]; ncs = SG.groupby("locus").size()
    J[tag] = dict(n_signals=len(S), n_loci=int(S.locus.nunique()), n_lt2=int((S.neff < 2).sum()), all=summ(S2, f"{tag} 모든 신호"),
                  single_cs_loci=summ(S2[S2.locus.map(ncs) == 1], f"{tag} 신뢰 집합 하나인 좌위"), multi_cs_loci=summ(S2[S2.locus.map(ncs) > 1], f"{tag} 신뢰 집합 여럿인 좌위"),
                  primary=summ(S2[S2.signal.isin(LT.primary_signal.dropna())], f"{tag} 주 신호"), n_primary_lt2=int(((S.neff < 2) & S.signal.isin(LT.primary_signal.dropna())).sum()))
(OUTM/"l03_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")

if mode == "pip":
    ok = True
    for f in ["h01_signals.csv", "h01_candidates.csv"]:
        a = pd.read_csv(H1/f); b = pd.read_csv(OUTM/f)
        same_shape = a.shape == b.shape and list(a.columns) == list(b.columns); bad = []
        if same_shape:
            for c in a.columns:
                if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                    if not np.allclose(a[c].to_numpy(float), b[c].to_numpy(float), atol=1e-9, equal_nan=True): bad.append(c)
                elif not (a[c].fillna("") .astype(str) == b[c].fillna("").astype(str)).all(): bad.append(c)
        print(f"[pip 점검] {f}: 모양·열 같음 {same_shape}, 값이 다른 열 {bad if bad else '없음'}"); ok &= same_shape and not bad
    print("[pip 점검] 저장된 h01 산출을 재현함" if ok else "[pip 점검] 재현 실패")
    (OUTM/"l03_reproduced.txt").write_text(str(ok), encoding="utf-8")
