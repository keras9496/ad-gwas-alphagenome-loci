"""Comparison of the two weights: PIP product with alpha, signals at which all lines of evidence give one gene,
two example signals, and a table of the summary statistics under each weight.
Reads:  results/l02_*, h01_pipcheck/, h01_alpha/, i01_pip/, i01_alpha/, k02_pip/, k02_alpha/;
        exp1h/results/h01_fungen_matches.csv; exp1j/results/j01_pairs.csv, j02_converging_signals.csv
Writes: results/l06_compare.csv, l06_summary.txt, l06_numbers.json
Run:    python l06_compare.py
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
def jl(p): return json.loads(Path(p).read_text(encoding="utf-8"))
H = {m: jl(RES/d/"l03_numbers.json") for m, d in [("pip", "h01_pipcheck"), ("alpha", "h01_alpha")]}
I = {m: jl(RES/d/"l04_numbers.json") for m, d in [("pip", "i01_pip"), ("alpha", "i01_alpha")]}
K = {m: jl(RES/d/"l05_numbers.json") for m, d in [("pip", "k02_pip"), ("alpha", "k02_alpha")]}
C = pd.read_csv(RES/"l02_candidates_alpha.csv"); W = pd.read_csv(RES/"l02_signal_weights.csv")
NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name

M = pd.read_csv(H1/"h01_fungen_matches.csv"); M = M[M.in_ad_cs].copy()
M = M.merge(C[["signal", "atlas_variant", "alpha"]], on=["signal", "atlas_variant"], how="left"); assert M.alpha.notna().all()
M["c_pip"] = M.ad_pip * M.eqtl_pip; M["c_alpha"] = M.alpha * M.eqtl_pip
g = M.groupby(["signal", "eqtl_cs"])
PR = pd.DataFrame({"clpp_pip": g.c_pip.max(), "clpp_alpha": g.c_alpha.max(), "n_shared": g.size()}).reset_index()
tp = M.loc[g.c_pip.idxmax(), ["signal", "eqtl_cs", "atlas_variant"]].rename(columns={"atlas_variant": "top_pip"}); ta = M.loc[g.c_alpha.idxmax(), ["signal", "eqtl_cs", "atlas_variant"]].rename(columns={"atlas_variant": "top_alpha"})
PR = PR.merge(tp, on=["signal", "eqtl_cs"]).merge(ta, on=["signal", "eqtl_cs"])
JP = pd.read_csv(J1/"j01_pairs.csv"); assert len(PR) == len(JP) == 68
PR = PR.merge(JP[["signal", "eqtl_cs", "locus_name", "celltype", "egene", "clpp_max", "pass_max"]], on=["signal", "eqtl_cs"]); assert np.allclose(PR.clpp_pip, PR.clpp_max, atol=1e-9)
PR["pass_pip"] = PR.clpp_pip >= 0.01; PR["pass_alpha"] = PR.clpp_alpha >= 0.01; assert (PR.pass_pip == PR.pass_max).all()
def cnt(mask): d = PR[mask]; return dict(overlaps=len(d), pairs=int(d.drop_duplicates(["signal", "egene"]).shape[0]), signals=int(d.signal.nunique()))
J["clpp"] = dict(pip_001=cnt(PR.pass_pip), alpha_001=cnt(PR.pass_alpha), pip_01=cnt(PR.clpp_pip >= 0.1), alpha_01=cnt(PR.clpp_alpha >= 0.1),
                 changed_001=int((PR.pass_pip != PR.pass_alpha).sum()), changed_01=int(((PR.clpp_pip >= 0.1) != (PR.clpp_alpha >= 0.1)).sum()), top_variant_changed=int((PR[PR.pass_pip].top_pip != PR[PR.pass_pip].top_alpha).sum()))
P("=== 1. 곱의 alpha 판 (AD 쪽 alpha × eQTL PIP) ===")
P(f"  0.01 이상: PIP 판 겹침 {J['clpp']['pip_001']['overlaps']}·쌍 {J['clpp']['pip_001']['pairs']}·신호 {J['clpp']['pip_001']['signals']} | alpha 판 {J['clpp']['alpha_001']['overlaps']}·{J['clpp']['alpha_001']['pairs']}·{J['clpp']['alpha_001']['signals']} | 통과 여부가 바뀐 겹침 {J['clpp']['changed_001']}")
P(f"  0.1 이상: PIP 판 {J['clpp']['pip_01']['overlaps']}·{J['clpp']['pip_01']['pairs']}·{J['clpp']['pip_01']['signals']} | alpha 판 {J['clpp']['alpha_01']['overlaps']}·{J['clpp']['alpha_01']['pairs']}·{J['clpp']['alpha_01']['signals']} | 바뀐 겹침 {J['clpp']['changed_01']}")
x = PR[PR.pass_pip | PR.pass_alpha].sort_values("clpp_pip", ascending=False)
P(x[["locus_name", "celltype", "egene", "n_shared", "clpp_pip", "clpp_alpha", "pass_pip", "pass_alpha"]].round(4).to_string(index=False))
P(f"  통과 겹침에서 곱 최대 변이가 바뀐 것: {J['clpp']['top_variant_changed']}; 두 곱의 차이 최대 {float((PR.clpp_pip - PR.clpp_alpha).abs().max()):.4f}")
PR.to_csv(RES/"l06_clpp_pairs.csv", index=False)

CV = pd.read_csv(J1/"j02_converging_signals.csv"); old5 = set(CV[CV.converging].signal + "|" + CV[CV.converging].egene)
out = {}
for m, d in [("pip", "i01_pip"), ("alpha", "i01_alpha")]:
    ca = pd.read_csv(RES/d/"i01_candidates.csv"); sg = pd.read_csv(RES/("h01_pipcheck" if m == "pip" else "h01_alpha")/"h01_signals.csv").set_index("signal")
    pr = PR[PR.pass_pip if m == "pip" else PR.pass_alpha].drop_duplicates(["signal", "egene"]); hit = []
    for r in pr.itertuples():
        cc = ca[ca.signal == r.signal]; w = cc.w / cc.w.sum()
        ns_, ps_ = float(w[cc.near_body == r.egene].sum()), float(w[cc.pred_gene == r.egene].sum())
        nb = cc.groupby("near_body").w.sum().idxmax() == r.egene; pg = cc.groupby("pred_gene").w.sum().idxmax() == r.egene
        if sg.neff[r.signal] < 2 and sg.locus[r.signal] not in TWO and nb and ns_ > 0.5 and pg and ps_ > 0.5: hit.append(r.signal + "|" + r.egene)
    out[m] = sorted(hit)
J["converging"] = dict(v7=sorted(old5), pip=out["pip"], alpha=out["alpha"])
P("\n=== 2. 모든 근거가 모인 신호 ===")
P(f"  exp1j: {len(old5)}개 | 이 실험의 PIP 판 {len(out['pip'])}개(같음 {set(out['pip']) == old5}) | alpha 판 {len(out['alpha'])}개(같음 {set(out['alpha']) == old5})")
P("  alpha 판: " + ", ".join(f"{NM.get(s.split('|')[0], s)} {s.split('|')[2]}" for s in out["alpha"]))

P("\n=== 3. 사례 ===")
for nm, sid in [("TSPAN14", "L016_chr10_80494k|CS1"), ("PICALM", "L002_chr11_86156k|CS1")]:
    d = C[C.signal == sid]; rep_lab = d[d.is_rep].label_en.iat[0]
    sp = d.groupby("label_en").w_pip.sum().sort_values(ascending=False); sa = d.groupby("label_en").w_alpha.sum().reindex(sp.index)
    P(f"  {nm}: 후보 {len(d)}, 유효 후보 수 PIP {1 / (d.w_pip ** 2).sum():.5f} / alpha {1 / (d.w_alpha ** 2).sum():.5f}; 대표 변이의 부류 {rep_lab}: PIP {sp[rep_lab]:.3f} / alpha {sa[rep_lab]:.3f}")
    P("     부류별 몫 (PIP / alpha): " + "; ".join(f"{k} {sp[k]:.2f}/{sa[k]:.2f}" for k in sp.index))
    J[nm] = dict(neff_pip=float(1 / (d.w_pip ** 2).sum()), neff_alpha=float(1 / (d.w_alpha ** 2).sum()), rep_class=rep_lab, rep_class_share_pip=float(sp[rep_lab]), rep_class_share_alpha=float(sa[rep_lab]),
                 shares_pip=sp.round(4).to_dict(), shares_alpha=sa.round(4).to_dict(), alpha=d.set_index("variant_id").alpha.round(5).to_dict(), pip=d.set_index("variant_id").pip.round(5).to_dict())

rows = []
def add(name, f, fmt=None):
    r = {"quantity": name}
    for basis in ["s83", "s95"]:
        for m in ["pip", "alpha"]: r[f"{basis}_{m}"] = f(basis, m)
    rows.append(r)
add("signals", lambda b, m: H[m][b]["n_signals"])
add("signals with fewer than two effective candidates", lambda b, m: H[m][b]["n_lt2"])
add("signals with at least two effective candidates", lambda b, m: H[m][b]["all"]["n_ge2"])
add("  median candidates / effective candidates of those", lambda b, m: f"{H[m][b]['all']['median_n_cand']:.0f} / {H[m][b]['all']['median_neff']:.1f}")
add("median share of the most common predicted class", lambda b, m: f"{H[m][b]['all']['median_modal_share']:.3f}")
add("signals with at least half the weight on other classes", lambda b, m: f"{H[m][b]['all']['n_other_half']}/{H[m][b]['all']['n_ge2']}")
add("  same, loci with one credible set", lambda b, m: f"{H[m][b]['single_cs_loci']['n_other_half']}/{H[m][b]['single_cs_loci']['n_ge2']}")
add("  same, loci with several credible sets", lambda b, m: f"{H[m][b]['multi_cs_loci']['n_other_half']}/{H[m][b]['multi_cs_loci']['n_ge2']}")
add("mean weight on other classes: candidates vs position-matched (P)", lambda b, m: f"{H[m][b]['all']['mean_other']:.3f} vs {H[m][b]['all']['null_mean_other']:.3f} ({H[m][b]['all']['p_other']:.3f})")
add("mean share of most common class: candidates vs position-matched (P)", lambda b, m: f"{I[m][b]['mean_label']:.3f} vs {I[m][b]['null_label']:.3f} ({I[m][b]['p_label']:.3f})")
add("median share of the predicted gene", lambda b, m: f"{I[m][b]['median_gene_pc']:.3f}")
add("signals where predicted-gene share exceeds class share (Wilcoxon P)", lambda b, m: f"{I[m][b]['n_d_pos']}/{I[m][b]['n']} ({I[m][b]['p_wilcoxon']:.2g})")
add("gene of any biotype: candidates vs position-matched (P)", lambda b, m: f"{I[m][b]['mean_gene_any']:.3f} vs {I[m][b]['null_gene_any']:.3f} ({I[m][b]['p_gene_any']:.3f})")
add("signals where all candidates have the same nearest gene", lambda b, m: f"{I[m][b]['n_same_nearest_body']}/{I[m][b]['n']}")
add("direction profiles: candidates vs distance-matched (P)", lambda b, m: f"{K[m][b]['T']:+.3f} vs {K[m][b]['null_mean']:+.3f} ({K[m][b]['p']:.3f}); n={K[m][b]['n_signals']}")
T = pd.DataFrame(rows); T.to_csv(RES/"l06_compare.csv", index=False, encoding="utf-8-sig")
P("\n=== 4. 비교표 (83개 신호가 기준, 95개는 옆) ==="); P(T.to_string(index=False))
J["table"] = rows
P.save(RES/"l06_summary.txt"); (RES/"l06_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
