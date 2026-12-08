"""Runs exp1i/scripts/i01_gene_vs_label.py on the tables written by m01, with replaced lines: output folder,
input tables, 10,000 position-matched sets.
Writes: results/part2/i01_<mode>/ (all outputs of i01), m02_numbers.json
Run:    python m02_i01.py pip|alpha
"""
import sys, json, shutil
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
P2 = RES/"part2"; HM = P2/f"h01_{mode}"; OUTM = P2/f"i01_{mode}"; OUTM.mkdir(exist_ok=True)
if not (HM/"h02_clusters.csv").exists(): shutil.copy(H1/"h02_clusters.csv", HM/"h02_clusters.csv")
SRC = ROOT/"exp1i"/"scripts"/"i01_gene_vs_label.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'OUT = Path(r"{OUTM}")')
src = subst(src, 'H1 = Path(__file__).resolve().parents[2]/"exp1h"/"results"', f'H1 = Path(r"{HM}")')
src = subst(src, 'rngN = np.random.default_rng(20261108); NPERM = 1000', 'rngN = np.random.default_rng(20261108); NPERM = 10000')
ns = {"__file__": str(SRC), "__name__": "i01_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)
R, NUL = ns["R"], ns["NUL"]
def wl(d, alt="greater"):
    d = d.dropna(); return float(stats.wilcoxon(d, alternative=alt).pvalue) if len(d) and (d != 0).any() else float("nan")
def summ(sub, tag):
    d = sub.m_gene_pc - sub.m_label; Lm = sub.assign(d=d).groupby("locus").d.mean()
    rngB = np.random.default_rng(20261110); locs = sub.locus.unique(); byl = {l: d[sub.locus == l].to_numpy() for l in locs}
    bm = np.array([np.concatenate([byl[l] for l in rngB.choice(locs, len(locs))]).mean() for _ in range(10000)])
    mg = np.vstack([NUL[s]["mg"] for s in sub.signal]); ml = np.vstack([NUL[s]["ml"] for s in sub.signal]); dn = np.vstack([NUL[s]["dn"] for s in sub.signal])
    def t2(mg, ml):
        og, ol = sub.m_gene_any.mean(), sub.m_label.mean(); ng, nl = mg.mean(0), ml.mean(0); G0 = (sub.m_gene_any - sub.m_label).mean(); Gn = (mg - ml).mean(0)
        return dict(mean_label=float(ol), null_label=float(nl.mean()), p_label=float((1 + (nl >= ol).sum()) / (len(nl) + 1)), mean_gene_any=float(og), null_gene_any=float(ng.mean()), p_gene_any=float((1 + (ng >= og).sum()) / (len(ng) + 1)),
                    gap=float(G0), null_gap=float(Gn.mean()), p_gap=float((1 + (Gn >= G0).sum()) / (len(Gn) + 1)))
    selk = np.sort(np.argsort(np.abs(dn - sub.dens_obs.to_numpy()[:, None]), axis=1)[:, :2000], axis=1)
    both = sub.dropna(subset=["agree_label_same_gene", "agree_label_diff_gene"]); ratio = sub.dens_obs / sub.dens_null
    def cmp(a, b): dd = sub[a] - sub[b]; return dict(median_a=float(sub[a].median()), median_b=float(sub[b].median()), n_pos=int((dd > 0).sum()), n=int(dd.notna().sum()), p=wl(dd))
    o = dict(n=len(sub), n_loci=int(sub.locus.nunique()), median_gene_pc=float(sub.m_gene_pc.median()), median_label=float(sub.m_label.median()), n_d_pos=int((d > 0).sum()), p_wilcoxon=wl(d), mean_d=float(d.mean()),
             ci_mean_d=[float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))], n_loci_d_pos=int((Lm > 0).sum()), p_wilcoxon_locus=wl(Lm), **t2(mg, ml),
             density_matched=t2(np.take_along_axis(mg, selk, 1), np.take_along_axis(ml, selk, 1)), density_ratio_median=float(ratio.median()), density_ratio_iqr=[float(ratio.quantile(.25)), float(ratio.quantile(.75))],
             n_label_p05=int((sub.p_label < 0.05).sum()), n_gene_p05=int((sub.p_gene_any < 0.05).sum()), exp_p05=float(0.05 * len(sub)),
             n_same_nearest_body=int((sub.m_near_body > 1 - 1e-9).sum()), n_same_nearest_tss=int((sub.m_near_tss > 1 - 1e-9).sum()), median_near_body=float(sub.m_near_body.median()),
             sens=dict(pairwise=cmp("PA_gene_pc", "PA_label"), tie_split=cmp("m_gene_tie", "m_label"), uncalibrated=cmp("m_gene_pc", "m_label_raw"), gene_fixed=cmp("m_gene_pc", "m_label_gf"), any_biotype=cmp("m_gene_any", "m_label")),
             same_vs_diff_gene=dict(n=len(both), median_same=float(both.agree_label_same_gene.median()), median_diff=float(both.agree_label_diff_gene.median()), p=wl(both.agree_label_same_gene - both.agree_label_diff_gene, "two-sided"),
                                    pooled_same=float(sub.S_same_al.sum() / sub.S_same.sum()), pooled_diff=float(sub.S_diff_al.sum() / sub.S_diff.sum())))
    print(f"[{mode}] {tag}: 신호 {o['n']} (좌위 {o['n_loci']}) | 예측 유전자 몫 중앙 {o['median_gene_pc']:.3f} 대 부류 {o['median_label']:.3f}, 유전자가 큰 신호 {o['n_d_pos']} (P {o['p_wilcoxon']:.2g}; 좌위 {o['n_loci_d_pos']}/{o['n_loci']}, P {o['p_wilcoxon_locus']:.2g}); 평균 차 {o['mean_d']:.3f} ({o['ci_mean_d'][0]:.3f} ~ {o['ci_mean_d'][1]:.3f})")
    print(f"[{mode}] {tag}: 부류 몫 평균 {o['mean_label']:.3f} 대 위치 맞춤 {o['null_label']:.3f} (P {o['p_label']:.4f}) | 종류 무관 유전자 {o['mean_gene_any']:.3f} 대 {o['null_gene_any']:.3f} (P {o['p_gene_any']:.4f}) | 간격 P {o['p_gap']:.3f} | 신호별 P<0.05: 부류 {o['n_label_p05']} (기대 {o['exp_p05']:.1f}) | 가까운 유전자가 모두 같음 {o['n_same_nearest_body']}")
    return o
J = {"mode": mode, "nperm": int(ns["NPERM"]), "s83": summ(R[~R.locus.isin(TWO)], "s83"), "s95": summ(R, "s95")}
(OUTM/"m02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
