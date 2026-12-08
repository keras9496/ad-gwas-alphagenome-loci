"""Runs exp1h/scripts/h01_signals.py with replaced lines: output folder, 10,000 position-matched sets, ties of
the top-ranked gene broken by the mean absolute quantile over tracks; with alpha, the weight.
Writes: results/part2/h01_<mode>/ (all outputs of h01), m01_numbers.json, m01_null_other.npz
Run:    python m01_h01.py pip|alpha
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
P2 = RES/"part2"; P2.mkdir(exist_ok=True); OUTM = P2/f"h01_{mode}"; OUTM.mkdir(exist_ok=True)
SRC = ROOT/"exp1h"/"scripts"/"h01_signals.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'OUT = Path(r"{OUTM}")')
src = subst(src, 'REG = pd.read_csv(OUT/"h00_locus_names.csv")', f'REG = pd.read_csv(Path(r"{H1}")/"h00_locus_names.csv")')
src = subst(src, 'NPERM = 1000', 'NPERM = 10000')
src = subst(src, 'G = pd.DataFrame({"atlas_variant": vv, "gene": gg, "maxabs": mx});', 'G = pd.DataFrame({"atlas_variant": vv, "gene": gg, "maxabs": mx, "meanabs": np.abs(Q).mean(1)});')
src = subst(src, 'top_pc = G[G.pc].sort_values("maxabs", ascending=False)', 'top_pc = G[G.pc].sort_values(["maxabs", "meanabs", "gene"], ascending=[False, False, True])')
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
keys = [(r.locus, r.cs) for r in SG[SG.neff >= 2].itertuples()]
np.savez_compressed(OUTM/"m01_null_other.npz", signal=np.array(SG[SG.neff >= 2].signal), null_S=np.vstack([null_S[k] for k in keys]).astype(np.float32))
def summ(sub, tag):
    ks = [(r.locus, r.cs) for r in sub.itertuples()]; ob = 1 - sub.S_sig.to_numpy(); nul = 1 - np.vstack([null_S[k] for k in ks])
    T, Tn = ob.mean(), nul.mean(0); p = (1 + (Tn <= T).sum()) / (NPERM + 1)
    d = dict(n_ge2=len(sub), n_loci=int(sub.locus.nunique()), median_modal_share=float(sub.m.median()), mean_modal_share=float(sub.m.mean()), n_other_half=int((ob >= 0.5).sum()), frac_other_half=float((ob >= 0.5).mean()),
             mean_other=float(T), null_mean_other=float(Tn.mean()), p_other=float(p), null_frac_other_half=float((nul >= 0.5).mean(0).mean()),
             median_pred_gene_share=float(sub.pred_gene_share.median()), n_gene_gt_class=int((sub.pred_gene_share - sub.m > 1e-9).sum()),
             median_n_cand=float(sub.n_cand.median()), median_neff=float(sub.neff.median()), n_p_pos_lt05=int((sub.p_pos_m < 0.05).sum()), exp_p_pos=float(0.05 * len(sub)))
    print(f"[{mode}] {tag}: 유효 후보 2 이상 {d['n_ge2']} | 최빈 부류 몫 중앙 {d['median_modal_share']:.3f} | 다른 부류에 절반 이상 {d['n_other_half']}/{d['n_ge2']} ({d['frac_other_half']:.0%}; 위치 맞춤 {d['null_frac_other_half']:.0%}) | 다른 부류 무게 평균 {d['mean_other']:.3f} 대 위치 맞춤 {d['null_mean_other']:.3f} (P {d['p_other']:.4f}) | 신호별 위치 P<0.05 {d['n_p_pos_lt05']} (기대 {d['exp_p_pos']:.1f})")
    return d
J = {"mode": mode, "nperm": int(NPERM)}; ncs = SG.groupby("locus").size(); prim = set(LT.primary_signal.dropna())
for tag, S in [("s83", SG[~SG.locus.isin(TWO)]), ("s95", SG)]:
    S2 = S[S.neff >= 2]
    J[tag] = dict(n_signals=len(S), n_loci=int(S.locus.nunique()), n_candidates=int(S.n_cand.sum()), n_lt2=int((S.neff < 2).sum()), n_single_candidate=int((S.n_cand == 1).sum()),
                  n_primary=int(S.signal.isin(prim).sum()), n_primary_lt2=int(((S.neff < 2) & S.signal.isin(prim)).sum()), n_rep_is_lead=int(S.rep_is_lead.sum()),
                  all=summ(S2, f"{tag} 모든 신호"), single_cs_loci=summ(S2[S2.locus.map(ncs) == 1], f"{tag} 신뢰 집합 하나인 좌위"),
                  multi_cs_loci=summ(S2[S2.locus.map(ncs) > 1], f"{tag} 신뢰 집합 여럿인 좌위"), primary=summ(S2[S2.signal.isin(prim)], f"{tag} 주 신호"))
(OUTM/"m01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")

ref = pd.read_csv((H1 if mode == "pip" else RES/"h01_alpha")/"h01_signals.csv").set_index("signal"); new = pd.read_csv(OUTM/"h01_signals.csv").set_index("signal").reindex(ref.index)
ok = all(np.allclose(ref[c].to_numpy(float), new[c].to_numpy(float), atol=1e-9, equal_nan=True) for c in ["n_cand", "neff", "m", "S_sig", "max_pip", "rep_pip"]) and (ref.rep == new.rep).all() and (ref.cls == new.cls).all()
chg = int((ref.pred_gene.fillna("") != new.pred_gene.fillna("")).sum())
print(f"[{mode}] 가중치에만 기대는 열(후보 수, 유효 후보 수, 최빈 부류의 몫, 대표 변이의 부류 무게, 대표 변이, 분류)이 기준 표와 같음: {ok} | 동률 규칙으로 신호 단위 예측 유전자가 바뀐 신호 {chg}개")
(OUTM/"m01_check.txt").write_text(f"invariant_columns_equal={ok}\nsignal_pred_gene_changed={chg}\n", encoding="utf-8")
