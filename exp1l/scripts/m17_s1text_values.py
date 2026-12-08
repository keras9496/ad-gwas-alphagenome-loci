"""Descriptive values collected from result files: comparison of the two weights, fraction of candidates whose
top-ranked gene is the nearest gene, fraction with ties, candidate-gene pairs by distance, pairs without a
prediction, class shares by eQTL cell type, numbers and distances in the direction analysis, reporter assay.
Reads:  results/, results/part2/; exp1i, exp1j, exp1k results; <data>/work/gene_biotypes.csv, ref/
Writes: results/part2/m17_s1text.json, m17_s1text.txt
Run:    python m17_s1text_values.py
"""
import sys, json, re
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); P2 = RES/"part2"; O = {}
def J(p): return json.loads(Path(p).read_text(encoding="utf-8"))
def k83(d): return d[~d.locus.isin(TWO)].reset_index(drop=True)
W = pd.read_csv(RES/"l02_signal_weights.csv"); P("l02_signal_weights 열:", list(W.columns)); W83 = k83(W)
scol = next(c for c in W.columns if "sum" in c.lower() and "pip" in c.lower())
for name, d in [("s83", W83), ("s95", W)]:
    v = d[scol]; O[f"pip_sum_{name}"] = dict(n=int(len(d)), median=float(v.median()), n_gt101=int((v > 1.01).sum()), n_gt105=int((v > 1.05).sum()), max=float(v.max()), min=float(v.min()))
    P(f"[{name}] 신뢰 집합 안 PIP 합: 중앙값 {v.median():.3f}, 최소 {v.min():.3f}, 최대 {v.max():.2f}, 1.01 초과 {int((v > 1.01).sum())}, 1.05 초과 {int((v > 1.05).sum())}")
for tag in ["pip", "alpha"]:
    a = J(P2/f"h01_{tag}"/"m01_numbers.json")["s83"]; b = J(P2/f"i01_{tag}"/"m02_numbers.json")["s83"]; c = J(P2/f"k02_{tag}"/"m03_numbers.json")["s83"]
    O[f"weights_{tag}"] = dict(n_lt2=a["n_lt2"], n_ge2=a["all"]["n_ge2"], median_modal=a["all"]["median_modal_share"], n_other_half=a["all"]["n_other_half"], mean_other=a["all"]["mean_other"], null_other=a["all"]["null_mean_other"], p_other=a["all"]["p_other"],
                               mean_label=b["mean_label"], null_label=b["null_label"], p_label=b["p_label"], median_gene=b["median_gene_pc"], n_d_pos=b["n_d_pos"], n=b["n"], n_same_nearest=b["n_same_nearest_body"],
                               dir_T=c["main"]["T"], dir_null=c["main"]["null_mean"], dir_p=c["main"]["p"], dir_n=c["main"]["n_signals"])
    P(f"[{tag}] " + json.dumps(O[f"weights_{tag}"], ensure_ascii=False))
L6 = J(RES/"l06_numbers.json"); P("l06 keys:", list(L6)[:30]); O["l06"] = L6
L2n = J(RES/"l02_numbers.json"); P("l02:", json.dumps(L2n, ensure_ascii=False)[:900]); O["l02"] = L2n
CA = k83(pd.read_csv(P2/"i01_pip"/"i01_candidates.csv")); assert len(CA) == 2607
bt = pd.read_csv("D:/AD_GWAS_Atlas_data/work/gene_biotypes.csv"); P("gene_biotypes 열:", list(bt.columns)[:8])
O["cand"] = dict(n=int(len(CA)), top_is_near_body=float((CA.pred_gene == CA.near_body).mean()), top_is_near_tss=float((CA.pred_gene == CA.near_tss).mean()), rep_top_is_near_body=float((CA[CA.is_rep].pred_gene == CA[CA.is_rep].near_body).mean()),
                 rep_top_is_near_tss=float((CA[CA.is_rep].pred_gene == CA[CA.is_rep].near_tss).mean()), n_rep=int(CA.is_rep.sum()), frac_tied=float((CA.n_tied > 1).mean()), n_tied=int((CA.n_tied > 1).sum()))
P("후보:", json.dumps(O["cand"]))
M5 = J(P2/"m05_numbers.json"); O["gtex_pairs_s83"] = M5["cand_gene_pairs_s83"]; O["all_candidates_s83"] = M5["all_candidates_s83"]; O["gtex_excl"] = M5["gtex_excl"]; O["brain_excl"] = M5["brain_excl"]
P("GTEx 후보–유전자 쌍(83):", json.dumps(M5["cand_gene_pairs_s83"], ensure_ascii=False)); P("PIP 0.1 이상 후보 전체(83):", json.dumps(M5["all_candidates_s83"], ensure_ascii=False))
U = pd.read_csv(P2/"m05_units.csv"); nop = U[~U.has_pred]; P("예측이 없는 쌍:"); P(nop[["locus_name", "egene", "celltypes", "d", "hit_body", "clpp_max"]].to_string(index=False))
O["no_prediction_pairs"] = [dict(locus=r.locus_name, gene=r.egene, d=float(r.d), hit_body=bool(r.hit_body)) for r in nop.itertuples()]
CF = pd.read_csv(P2/"k03_s83"/"k03_confusion.csv"); ao = CF[CF["set"] == "모든 겹침"].set_index("celltype"); base = CF[CF["set"] == "기준값"].iloc[0]
O["confusion"] = dict(brain_tissue={c: float(ao.loc[c, "brain tissue"]) for c in ao.index}, myeloid={c: float(ao.loc[c, "myeloid"]) for c in ao.index}, base_brain_tissue=float(base["brain tissue"]), base_myeloid=float(base["myeloid"]), n_cand={c: int(ao.loc[c, "n_cand"]) for c in ao.index})
P("뇌 조직 부류의 몫:", {c: round(v, 3) for c, v in O["confusion"]["brain_tissue"].items()}, "| 전체", round(O["confusion"]["base_brain_tissue"], 3)); P("골수계 부류의 몫:", {c: round(v, 3) for c, v in O["confusion"]["myeloid"].items()}, "| 전체", round(O["confusion"]["base_myeloid"], 3))
M6 = J(P2/"k03_s83"/"m06_numbers.json"); M6b = J(P2/"k03_s95"/"m06_numbers.json")
for k in ["microglia single-nucleus vs other cell types only | myeloid", "microglia single-nucleus vs all other candidates | myeloid", "sorted microglia vs all other candidates | myeloid", "passing microglia single-nucleus vs all other candidates | myeloid"]:
    r = M6[k]; r95 = M6b[k]; P(f"{k}: {100 * r['share_a']:.1f}% vs {100 * r['share_b']:.1f}% (차이 {100 * r['diff']:.1f}, {100 * r['lo']:.1f} ~ {100 * r['hi']:.1f}; n {r['n_a']}/{r['n_b']}) | 95개 기준 {100 * r95['share_a']:.1f}% vs {100 * r95['share_b']:.1f}% ({100 * r95['diff']:.1f}, {100 * r95['lo']:.1f} ~ {100 * r95['hi']:.1f})")
O["m06"] = {k: M6[k] for k in M6 if "myeloid" in k}; O["m06_passing_counts"] = M6["passing_counts"]; P("passing_counts 83:", M6["passing_counts"], "| 95:", M6b["passing_counts"])
KS = k83(pd.read_csv(P2/"k02_pip"/"k02_signals.csv")); KM = pd.read_csv(P2/"k02_pip"/"k02_members.csv"); P("k02_members 열:", list(KM.columns)); KM = KM[KM.signal.isin(set(KS.signal))]
SG = k83(pd.read_csv(P2/"h01_pip"/"h01_signals.csv")); s54 = SG[SG.neff >= 2]; n_other = int(s54.n_cand.sum()) - len(s54)
P("k02_members 정의:", KM.groupby(["ref_def", "gene_def"]).size().to_dict())
KMm = KM[(KM.ref_def == KM.ref_def.iloc[0]) & (KM.gene_def == KM.gene_def.iloc[0])] if False else KM
defs = KM.groupby(["ref_def", "gene_def"]).size(); main_def = [k for k in defs.index if str(k[0]).lower() in ("pipmax", "maxpip") and str(k[1]).lower() == "any"]
KMm = KM[(KM.ref_def == main_def[0][0]) & (KM.gene_def == main_def[0][1])] if main_def else KM[(KM.ref_def == defs.index[0][0]) & (KM.gene_def == defs.index[0][1])]
P("주 분석으로 본 정의:", main_def[0] if main_def else defs.index[0], "| 줄", len(KMm), "| 신호", KMm.signal.nunique())
O["direction"] = dict(n_signals=int(len(KS)), n_members=int(len(KMm)), n_candidates_other=n_other, n_no_prediction=n_other - int(len(KMm)), n_signals_no_prediction=int((s54.set_index("signal").n_cand - 1 - KMm.groupby("signal").size().reindex(s54.signal).fillna(0).to_numpy()).gt(0).sum()),
                      median_dist=float(KMm.dist.median()), median_pool_dist=float(KMm.pool_dist_median.median()), median_n_pool=float(KMm.n_pool.median()), sum_main_n=int(KS.n.sum()))
import gzip
PCn = set(); RN = re.compile(r'gene_name "([^"]+)"'); RT = re.compile(r'gene_type "([^"]+)"'); RI = re.compile(r'gene_id "([^".]+)')
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        a = line.split("\t", 9)
        if a[2] == "gene" and RT.search(a[8]).group(1) == "protein_coding": PCn.add(RN.search(a[8]).group(1)); PCn.add(RI.search(a[8]).group(1))
O["cand"]["any_is_pc"] = float(CA.gene_any.isin(PCn).mean()); P("종류 무관 1위 유전자가 단백질 암호화인 후보의 비율:", round(O["cand"]["any_is_pc"], 3))
P("l06 clpp:", json.dumps(L6["clpp"], ensure_ascii=False)[:1200]); P("l06 TSPAN14:", json.dumps(L6["TSPAN14"], ensure_ascii=False)[:600]); P("l06 PICALM:", json.dumps(L6["PICALM"], ensure_ascii=False)[:600])
fl = W[W.ge2_pip != W.ge2_alpha]; P("유효 후보 2의 기준을 넘나든 신호:", fl[["signal", "locus_name", "neff_pip", "neff_alpha"]].to_dict("records")); O["flipped"] = fl[["signal", "locus_name", "neff_pip", "neff_alpha"]].to_dict("records")
P("방향:", json.dumps(O["direction"]))
M3 = J(P2/"k02_pip"/"m03_numbers.json"); rd = [s for s in M3["ref_differs"] if s in set(KS.signal)]; O["direction"]["ref_differs_ge2"] = rd; P("대표 변이와 PIP 최대 변이가 다른 신호(유효 후보 2 이상, 83개 기준):", rd)
t = (P2/"e09_s83"/"e09_mpra_lead.txt").read_text(encoding="utf-8"); O["mpra_txt"] = t[:2500]; P("== e09 s83"); P(t[:2500])
b2 = J(P2/"b02_s83"/"b02_power_fine.json"); P("b02 power:", {k: v.get("power") if isinstance(v, dict) else v for k, v in b2.items()}); O["power"] = {k: (v.get("power") if isinstance(v, dict) else v) for k, v in b2.items()}
(P2/"m17_s1text.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding="utf-8"); P.save(P2/"m17_s1text.txt")
