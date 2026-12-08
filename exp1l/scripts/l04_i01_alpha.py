"""Runs exp1i/scripts/i01_gene_vs_label.py on the tables written by l03.
Writes: results/i01_<mode>/ (all outputs of i01), l04_numbers.json
Run:    python l04_i01_alpha.py pip|alpha
"""
import sys, json, shutil
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
HM = RES/("h01_pipcheck" if mode == "pip" else "h01_alpha"); OUTM = RES/("i01_pip" if mode == "pip" else "i01_alpha"); OUTM.mkdir(exist_ok=True)
if not (HM/"h02_clusters.csv").exists(): shutil.copy(H1/"h02_clusters.csv", HM/"h02_clusters.csv")
SRC = ROOT/"exp1i"/"scripts"/"i01_gene_vs_label.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'OUT = Path(r"{OUTM}")')
src = subst(src, 'H1 = Path(__file__).resolve().parents[2]/"exp1h"/"results"', f'H1 = Path(r"{HM}")')
ns = {"__file__": str(SRC), "__name__": "i01_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)

R, NUL = ns["R"], ns["NUL"]
def summ(sub, tag):
    d = sub.m_gene_pc - sub.m_label; w1 = stats.wilcoxon(d, alternative="greater")
    mg = np.vstack([NUL[s]["mg"] for s in sub.signal]); ml = np.vstack([NUL[s]["ml"] for s in sub.signal])
    og, ol = sub.m_gene_any.mean(), sub.m_label.mean(); ng, nl = mg.mean(0), ml.mean(0); G0 = (sub.m_gene_any - sub.m_label).mean(); Gn = (mg - ml).mean(0)
    o = dict(n=len(sub), median_gene_pc=float(sub.m_gene_pc.median()), median_label=float(sub.m_label.median()), n_d_pos=int((d > 0).sum()), p_wilcoxon=float(w1.pvalue), mean_d=float(d.mean()),
             mean_label=float(ol), null_label=float(nl.mean()), p_label=float((1 + (nl >= ol).sum()) / (len(nl) + 1)),
             mean_gene_any=float(og), null_gene_any=float(ng.mean()), p_gene_any=float((1 + (ng >= og).sum()) / (len(ng) + 1)),
             gap=float(G0), null_gap=float(Gn.mean()), p_gap=float((1 + (Gn >= G0).sum()) / (len(Gn) + 1)),
             median_gene_tie=float(sub.m_gene_tie.median()), n_same_nearest_body=int((sub.m_near_body > 1 - 1e-9).sum()), median_near_body=float(sub.m_near_body.median()),
             n_label_p05=int((sub.p_label < 0.05).sum()))
    print(f"[{mode}] {tag}: 신호 {o['n']} | 예측 유전자 몫 중앙 {o['median_gene_pc']:.3f} 대 부류 {o['median_label']:.3f}, 유전자가 큰 신호 {o['n_d_pos']} (Wilcoxon P {o['p_wilcoxon']:.2g}) | 부류 몫 평균 {o['mean_label']:.3f} 대 위치 맞춤 {o['null_label']:.3f} (P {o['p_label']:.3f}) | 종류 무관 유전자 {o['mean_gene_any']:.3f} 대 {o['null_gene_any']:.3f} (P {o['p_gene_any']:.3f}) | 후보 모두 같은 가까운 유전자 {o['n_same_nearest_body']}")
    return o
J = {"mode": mode, "s83": summ(R[~R.locus.isin(TWO)], "s83"), "s95": summ(R, "s95")}
(OUTM/"l04_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
