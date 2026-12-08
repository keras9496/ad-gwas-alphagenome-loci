"""Per-signal and per-candidate tables of the fine-mapped signals.

Computes, for each 95% credible set: number and effective number of candidates, single-/multi-candidate
group, rank by association strength within the region, largest posterior weight, n50 and n80, representative
variant with its consequence and predicted class, nearest and top-ranked genes, brain cell-type eQTL status,
and the outcome in the larger GWAS; for each candidate: posterior weight, rank and cumulative weight.
Also writes the eQTL overlaps, larger-GWAS outcomes, direction statistics and fine-mapping record of each
region, and the lists of single-candidate signals, multi-candidate signals and signal-gene pairs.

Reads:  exp1l/results/l01_fits.csv, l02_signal_weights.csv, l02_candidates_alpha.csv
        exp1l/results/part2/h01_pip/h01_signals.csv, h01_loci.csv
        exp1l/results/part2/i01_pip/i01_candidates.csv, i01_signals.csv
        exp1l/results/part2/k02_pip/k02_signals.csv
        exp1l/results/part2/m05_units.csv, m07_direction_pairs.csv
        exp1j/results/j01_pairs.csv, j02_pair_hits.csv, j05_signals.csv
        exp1e/results/e13_loci_s3/loci75_table_S3.csv
Writes: exp1n/results/o01_signals.csv, o01_candidates.csv, o01_eqtl_overlaps.csv, o01_larger_gwas.csv,
        o01_direction.csv, o01_fine_mapping.csv, o01_single_candidate_signals.csv,
        o01_multi_candidate_signals.csv, o01_eqtl_pairs.csv
Run:    python o01_signal_tables.py
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/"exp1n"/"results"; OUT.mkdir(parents=True, exist_ok=True)
L1 = ROOT/"exp1l"/"results"; L2 = L1/"part2"; J1 = ROOT/"exp1j"/"results"; E1 = ROOT/"exp1e"/"results"
TWO = ("L006_chr11_60254k", "L028_chr16_30010k")
EN = {"뇌 조직": "brain tissue", "신경세포": "neurons", "교세포": "astrocyte/glioma", "골수계": "myeloid", "림프계": "lymphoid", "혈액·면역 혼합": "mixed blood and immune", "간": "liver",
      "대사·내분비": "metabolic and endocrine", "혈관": "vascular", "근육·심장": "muscle and heart", "섬유아·중간엽": "fibroblast and mesenchymal", "상피·기타 장기": "epithelial and other organs"}
CT = {"mic": "Microglia", "exc": "Excitatory neurons", "inh": "Inhibitory neurons", "ast": "Astrocytes", "oli": "Oligodendrocytes", "opc": "Oligodendrocyte precursor cells", "mic_sorted": "Sorted microglia"}
CTS = {"mic": "Mic", "exc": "Exc", "inh": "Inh", "ast": "Ast", "oli": "Oli", "opc": "OPC", "mic_sorted": "sMic"}
CAT = {"일관된 A": "fewer than two effective candidates", "유지되나 넓어짐": "at least two effective candidates", "담는 CS 없음": "no credible set with the variant or a correlated variant",
       "미수렴": "not converged", "평가 불가": "not assessable"}
NOT_DETECTED = CAT["담는 CS 없음"]
ORD = {2: "2nd", 3: "3rd", 4: "4th", 5: "5th"}

SG = pd.read_csv(L2/"h01_pip"/"h01_signals.csv"); LT = pd.read_csv(L2/"h01_pip"/"h01_loci.csv")
CA = pd.read_csv(L2/"i01_pip"/"i01_candidates.csv"); S56 = pd.read_csv(L2/"i01_pip"/"i01_signals.csv")
WT = pd.read_csv(L1/"l02_signal_weights.csv"); CAA = pd.read_csv(L1/"l02_candidates_alpha.csv"); FIT = pd.read_csv(L1/"l01_fits.csv")
PR = pd.read_csv(J1/"j01_pairs.csv"); PH = pd.read_csv(J1/"j02_pair_hits.csv"); LG = pd.read_csv(J1/"j05_signals.csv")
UN = pd.read_csv(L2/"m05_units.csv"); DP = pd.read_csv(L2/"m07_direction_pairs.csv"); DIR = pd.read_csv(L2/"k02_pip"/"k02_signals.csv")
REG = pd.read_csv(E1/"e13_loci_s3"/"loci75_table_S3.csv", encoding="utf-8-sig")
assert (CA.signal == CAA.signal).all() and (CA.atlas_variant == CAA.atlas_variant).all() and np.allclose(CA.w, CAA.w_pip)
assert (WT.signal == SG.signal).all() and (LG.signal == SG.signal).all()
assert (PR.signal == PH.signal).all() and (PR.egene == PH.egene).all() and (PR.celltype == PH.celltype).all()

def rid(locus): return str(locus).split("_")[0]
def plain_name(name): return "/".join(x.strip() for x in str(name).split("/"))
def top_share(d, col):
    s = d.groupby(col, as_index=False).w.sum().sort_values(["w", col], ascending=[False, True]); return s[col].iat[0], float(s.w.iat[0])
def opt_bool(v, has): return [bool(x) if h else None for x, h in zip(v, has)]
def opt_int(v): return [None if x != x else int(x) for x in v]

NAME = {k: plain_name(v) for k, v in zip(LT.locus, LT.locus_name)}; PRIM = set(LT.primary_signal.dropna()); POS = dict(zip(REG.locus.map(rid), REG.label_Mb))
NR = pd.DataFrame([dict(signal=sig, **dict(zip(["near_body", "near_body_share"], top_share(d, "near_body"))), **dict(zip(["near_tss", "near_tss_share"], top_share(d, "near_tss"))))
                   for sig, d in CA.groupby("signal", sort=False)])
SGX = SG.merge(NR, on="signal", validate="1:1").merge(LG[["signal", "category", "cs_new_size", "cs_new_neff", "cs_new_top_rsid", "cs_new_top_pip", "rep_pip_new", "cs_new_has_rep"]], on="signal", validate="1:1").merge(
    WT[["signal", "sum_pip", "sum_alpha", "neff_alpha"]], on="signal", validate="1:1")
SGX["analysed"] = ~SGX.locus.isin(TWO)
LAB = {}
for sig, d in CA.groupby("signal", sort=False):
    s = d.groupby("label").w.sum(); LAB[sig] = sorted(((EN[k], float(v)) for k, v in s.items()), key=lambda kv: (-kv[1], kv[0]))
BR = {}
for sig, d in PR.groupby("signal", sort=False):
    genes = d.groupby("egene").clpp_max.max().reset_index().sort_values(["clpp_max", "egene"], ascending=[False, True]).egene
    BR[sig] = [(g, [(ct, bool(d[(d.egene == g) & (d.celltype == ct)].pass_max.any())) for ct in CT if ((d.egene == g) & (d.celltype == ct)).any()]) for g in genes]
def brain_genes(sig): return "; ".join(f"{g} ({', '.join(CTS[ct] + ('*' if ps else '') for ct, ps in cts)})" for g, cts in BR[sig]) if sig in BR else None
def class_weights(sig): return "; ".join(f"{k} {v:.3f}" for k, v in LAB[sig] if v >= 0.1)
ORDER = []
for lr in LT.itertuples():
    for s in SGX[SGX.locus == lr.locus].sort_values("max_chi2", ascending=False).itertuples(): ORDER.append(s.signal)
X = SGX.merge(S56[["signal", "m_gene_any", "null_m_gene_any", "p_gene_any", "null_m_label"]], on="signal", how="left", validate="1:1").set_index("signal").loc[ORDER].reset_index()
npair = PR.groupby("signal").size(); npass = PR[PR.pass_max].groupby("signal").size()
S = pd.DataFrame(dict(
    signal_id=X.signal, region_id=X.locus.map(rid), locus_name=X.locus.map(NAME), locus_position_hg38=X.locus.map(rid).map(POS), credible_set=X.cs, primary_signal=X.signal.isin(PRIM), analyzed=X.analysed,
    n_candidates=X.n_cand, sum_pip=X.sum_pip, n_effective_candidates=X.neff, sum_alpha=X.sum_alpha, n_effective_candidates_alpha=X.neff_alpha, max_pip=X.max_pip, max_chi2=X.max_chi2,
    representative_variant=X.rep, representative_rsid=X.rep_rsid, representative_is_gwas_lead=X.rep_is_lead, representative_pip=X.rep_pip, representative_consequence=X.rep_msc, representative_missense=X.rep_coding,
    most_common_class=X.modal_label.map(EN), most_common_class_weight=X.m, classes_weight_ge_0_1=X.signal.map(class_weights), representative_class=X.rep_label.map(EN), weight_on_representative_class=X.S_sig,
    p_position_matched_class=X.p_pos_m, position_matched_mean_class_weight=X.null_m_label, top_ranked_gene=X.pred_gene, top_ranked_gene_weight=X.pred_gene_share, nearest_gene_body=X.near_body,
    nearest_gene_body_weight=X.near_body_share, nearest_gene_tss=X.near_tss, nearest_gene_tss_weight=X.near_tss_share, top_gene_any_biotype_weight=X.m_gene_any, position_matched_mean_gene_any_weight=X.null_m_gene_any,
    p_position_matched_gene_any=X.p_gene_any, gtex_queried=X.gtex_queried, gtex_eqtl_genes=X.gtex_eqtl_genes, gtex_sqtl_genes=X.gtex_sqtl_genes, brain_eqtl_genes=X.signal.map(brain_genes),
    n_brain_eqtl_overlaps=X.signal.map(npair).fillna(0).astype(int), n_brain_eqtl_overlaps_criterion=X.signal.map(npass).fillna(0).astype(int), larger_gwas_outcome=X.category.map(CAT),
    larger_gwas_n_candidates=X.cs_new_size, larger_gwas_n_effective_candidates=X.cs_new_neff, larger_gwas_top_rsid=X.cs_new_top_rsid, larger_gwas_top_pip=X.cs_new_top_pip,
    larger_gwas_representative_pip=X.rep_pip_new, larger_gwas_contains_representative=X.cs_new_has_rep))
assert np.allclose(S.most_common_class_weight, [LAB[s][0][1] for s in S.signal_id]) and (S.most_common_class == [LAB[s][0][0] for s in S.signal_id]).all()
assert len(S) == 95 and int(S.analyzed.sum()) == 83 and S.signal_id.is_unique

C = pd.DataFrame(dict(
    signal_id=CA.signal, region_id=CA.locus.map(rid), locus_name=CA.locus.map(NAME), credible_set=CA.cs, analyzed=~CA.locus.isin(TWO), variant=CA.atlas_variant, rsid=CA.variant_id, ref=CA.ref, alt=CA.alt,
    chi2=CA.chi2, pip=CA.pip, weight=CA.w, alpha=CAA.alpha, weight_alpha=CAA.w_alpha, is_representative=CA.is_rep, predicted_class=CA.label.map(EN), top_ranked_gene=CA.pred_gene,
    top_ranked_gene_max_abs_quantile=CA.pred_gene_maxabs, n_genes_tied_at_maximum=CA.n_tied, top_gene_any_biotype=CA.gene_any, nearest_gene_body=CA.near_body, nearest_gene_tss=CA.near_tss))
C["_row"] = np.arange(len(C))
C = C.sort_values(["signal_id", "weight", "_row"], ascending=[True, False, True], kind="stable")
C["weight_rank"] = C.groupby("signal_id").cumcount() + 1; C["cumulative_weight"] = C.groupby("signal_id").weight.cumsum()
rows = {}
for sid, g in C.groupby("signal_id", sort=False):
    w = g.weight.values; cum = np.cumsum(w); assert abs(cum[-1] - 1) < 1e-9, sid
    rep = g[g.is_representative]; assert len(rep) == 1, sid
    n50 = int(np.searchsorted(cum, .5 - 1e-12) + 1); n80 = int(np.searchsorted(cum, .8 - 1e-12) + 1)
    rows[sid] = dict(n_rows=len(g), largest_weight=float(w[0]), representative_weight=float(rep.weight.iloc[0]), n50=n50, n80=n80, neff_from_weights=1 / float((w ** 2).sum()),
                     candidates_to_80pct=";".join(f"{r.rsid}:{float(r.weight)!r}" for r in g.head(n80).itertuples()))
S = S.join(pd.DataFrame.from_dict(rows, orient="index"), on="signal_id")
assert (S.n_rows == S.n_candidates).all() and np.allclose(S.neff_from_weights, S.n_effective_candidates, rtol=1e-6)
C = C.sort_values("_row").drop(columns=["_row"])

A = S[S.analyzed].copy()
A["association_rank_in_region"] = A.groupby("region_id").max_chi2.transform(lambda v: v.astype(float).rank(ascending=False, method="first")).astype(int)
assert ((A.association_rank_in_region == 1) == A.primary_signal).all()
A["signal_name_ad"] = [r.locus_name if r.association_rank_in_region == 1 else f"{r.locus_name} ({ORD[r.association_rank_in_region]})" for r in A.itertuples()]
assert A.signal_name_ad.is_unique
A["signal_group"] = np.where(A.n_candidates == 1, "single-candidate", "multi-candidate")
A["signal_subgroup"] = np.where(A.n_candidates == 1, "one variant", np.where(A.n_effective_candidates < 2, "two or more variants, fewer than two effective candidates", "at least two effective candidates"))

UC = ["rep_rsid", "in_cand", "rank_pc", "n_pc", "top_gene", "n_tied", "near_c", "near_tss_c", "hit_near", "hit_top", "hit_near_tss", "top_rep_rsid", "t_in_cand", "t_rank_pc", "t_n_pc", "t_hit_near", "t_hit_top", "pass_max", "d", "bin"]
UX = UN[["signal", "egene"] + UC].rename(columns={c: "u_" + c for c in UC})
DX = DP[["signal", "egene", "celltype", "track_class", "pred_risk", "concordant"]]
PX = pd.concat([PR, PH[["rep", "rep_rsid", "rep_ad_pip", "rep_eqtl_pip"]]], axis=1)
PX = PX.merge(UX, on=["signal", "egene"], how="left", validate="m:1").merge(DX, on=["signal", "egene", "celltype"], how="left", validate="1:1")
PX["analysed"] = ~PX.locus.isin(TWO); PX["agrees"] = PX.concordant == True
PX = PX.sort_values(["clpp_max", "signal", "egene"], ascending=[False, True, True], kind="stable").reset_index(drop=True)
LABV = dict(zip(CA.atlas_variant, CA.label.map(EN)))
E = pd.DataFrame(dict(
    signal_id=PX.signal, region_id=PX.locus.map(rid), locus_name=PX.locus_name.map(plain_name), primary_signal=PX.is_primary, analyzed=PX.analysed, data_set=np.where(PX.dataset == "Fujita", "single-nucleus", "sorted microglia"),
    eqtl_context=PX.context, cell_type=PX.celltype.map(CT), eqtl_gene=PX.egene, eqtl_gene_ensembl_id=PX.target_ensembl_id, eqtl_credible_set=PX.eqtl_cs.str.split("|").str[-1], n_shared_variants=PX.n_shared,
    n_candidates_ad_signal=PX.n_ad_cs, pip_product_max=PX.clpp_max, pip_product_sum=PX.clpp_sum, meets_criterion=PX.pass_max, pip_product_sum_ge_0_01=PX.pass_sum, top_product_variant=PX.top_variant, top_product_rsid=PX.top_rsid,
    top_product_ad_pip=PX.top_ad_pip, top_product_eqtl_pip=PX.top_eqtl_pip, top_product_predicted_class=PX.top_variant.map(LABV), eqtl_effect_sign_risk_allele=PX.top_risk_effect_sign.astype(int),
    conditional_and_marginal_same_sign=PX.top_sign_agree, shared_candidate=PX.rep, shared_candidate_rsid=PX.rep_rsid, shared_candidate_ad_pip=PX.rep_ad_pip, shared_candidate_eqtl_pip=PX.rep_eqtl_pip,
    compared_track_class=PX.track_class, predicted_effect_risk_allele=PX.pred_risk, predicted_direction_agrees=opt_bool(PX.agrees, PX.pred_risk.notna()),
    signal_gene_candidate_rsid=PX.u_rep_rsid, signal_gene_has_prediction=PX.u_in_cand, signal_gene_rank=opt_int(PX.u_rank_pc), signal_gene_n_candidate_genes=PX.u_n_pc, signal_gene_top_ranked_gene=PX.u_top_gene,
    signal_gene_n_tied=PX.u_n_tied, signal_gene_nearest_gene_body=PX.u_near_c, signal_gene_nearest_gene_tss=PX.u_near_tss_c, signal_gene_is_top_ranked_gene=opt_bool(PX.u_hit_top, PX.u_in_cand),
    signal_gene_is_nearest_gene_body=PX.u_hit_near, signal_gene_is_nearest_gene_tss=PX.u_hit_near_tss, signal_gene_top_product_rsid=PX.u_top_rep_rsid, signal_gene_top_product_rank=opt_int(PX.u_t_rank_pc),
    signal_gene_top_product_n_candidate_genes=PX.u_t_n_pc, signal_gene_top_product_is_top_ranked_gene=opt_bool(PX.u_t_hit_top, PX.u_t_in_cand),
    signal_gene_top_product_is_nearest_gene_body=opt_bool(PX.u_t_hit_near, PX.u_t_in_cand), signal_gene_meets_criterion=PX.u_pass_max, signal_gene_tss_distance_bp=PX.u_d, signal_gene_tss_distance_bin=PX.u_bin))

Ec = E[E.analyzed & E.meets_criterion].copy(); Ec["ct"] = Ec.cell_type.map({CT[k]: CTS[k] for k in CT})
eq, genes, mic, agree = {}, {}, {}, {}
for sid, g in Ec.sort_values("pip_product_max", ascending=False).groupby("signal_id", sort=False):
    parts, gl = [], []
    for gname, h in g.groupby("eqtl_gene", sort=False):
        sg = set(h.eqtl_effect_sign_risk_allele.astype(int)); assert len(sg) == 1, (sid, gname)
        parts.append(f"{gname} {'↑' if sg.pop() > 0 else '↓'} ({', '.join(h.ct)})"); gl.append(gname)
    eq[sid] = "; ".join(parts); genes[sid] = ";".join(gl)
    mic[sid] = bool(g.cell_type.isin(["Microglia", "Sorted microglia"]).any())
    agree[sid] = bool(((g.signal_gene_is_top_ranked_gene == True) & (g.signal_gene_is_nearest_gene_body == True)).any())
A["brain_eqtl"] = A.signal_id.map(eq); A["brain_eqtl_genes_criterion"] = A.signal_id.map(genes); A["has_brain_eqtl"] = A.brain_eqtl.notna()
A["microglial_eqtl"] = [bool(mic.get(s, False)) for s in A.signal_id]; A["eqtl_gene_is_nearest_and_top_ranked"] = [bool(agree.get(s, False)) for s in A.signal_id]
assert ((A.n_brain_eqtl_overlaps_criterion > 0) == A.has_brain_eqtl).all()
A["larger_gwas_detected"] = A.larger_gwas_outcome.isin([CAT["일관된 A"], CAT["유지되나 넓어짐"]])

ADD_S = ["signal_group", "signal_name_ad", "association_rank_in_region", "largest_weight", "n50", "n80"]
EXTRA = ["signal_subgroup", "representative_weight", "candidates_to_80pct", "brain_eqtl", "brain_eqtl_genes_criterion", "has_brain_eqtl", "microglial_eqtl", "eqtl_gene_is_nearest_and_top_ranked", "larger_gwas_detected",
         "larger_gwas_top_rsid", "larger_gwas_top_pip", "larger_gwas_representative_pip", "larger_gwas_contains_representative"]
BASE_S = [c for c in S.columns if c not in ADD_S + EXTRA + ["n_rows", "neff_from_weights"]]
S = S.drop(columns=["n_rows", "neff_from_weights"]).merge(A[["signal_id"] + [c for c in ADD_S + EXTRA if c not in S.columns]], on="signal_id", how="left")
S.loc[~S.analyzed, ["largest_weight", "n50", "n80", "representative_weight", "candidates_to_80pct"]] = np.nan
for c in ("association_rank_in_region", "n50", "n80"): S[c] = S[c].astype("Int64")
S = S[BASE_S + ADD_S + EXTRA]
grp = A.set_index("signal_id")[["signal_group", "signal_name_ad"]]
C = C.join(grp, on="signal_id"); C = C[[c for c in C.columns if c not in ("weight_rank", "cumulative_weight")] + ["weight_rank", "cumulative_weight"]]
C.loc[~C.analyzed, ["weight_rank", "cumulative_weight"]] = np.nan; C["weight_rank"] = C.weight_rank.astype("Int64")
E = E.join(grp, on="signal_id")

LGo = pd.DataFrame(dict(
    signal_id=LG.signal, region_id=LG.locus.map(rid), locus_name=LG.locus_name.map(plain_name), primary_signal=LG.is_primary, analyzed=~LG.ld_flag, representative_variant=LG.rep,
    representative_rsid=LG.rep_rsid, n_candidates_discovery=LG.n_cand_old, n_effective_candidates_discovery=LG.neff_old, representative_pip_discovery=LG.rep_pip_old, outcome=LG.category.map(CAT),
    locus_converged=LG.converged, susie_lambda=LG.lam, n_credible_sets_locus=LG.n_cs_locus_new, representative_analysed=LG.rep_in_new, n_analysed_variants_r2_ge_0_8=LG.n_proxy, credible_set=LG.cs_new,
    n_candidates=LG.cs_new_size, n_effective_candidates=LG.cs_new_neff, credible_set_contains_representative=LG.cs_new_has_rep, top_variant=LG.cs_new_top, top_rsid=LG.cs_new_top_rsid, top_pip=LG.cs_new_top_pip,
    r2_top_representative=LG.r2_top_rep, representative_pip=LG.rep_pip_new, representative_z=LG.rep_z_new)).set_index("signal_id").loc[ORDER].reset_index().join(grp, on="signal_id")
DD = DIR.set_index("signal").loc[[s for s in ORDER if s in set(DIR.signal)]].reset_index()
DR = pd.DataFrame(dict(
    signal_id=DD.signal, region_id=DD.locus.map(rid), locus_name=DD.locus_name.map(plain_name), credible_set=DD.cs.str.replace("CS", "").astype(int), analyzed=~DD.locus.isin(TWO), n_candidates=DD.n_cs, n_effective_candidates=DD.neff,
    reference_variant=DD.rep, reference_rsid=DD.rep_rsid, target_gene=DD.gene, n_candidates_compared=DD.n, mean_rho_dir=DD.Ts, null_mean=DD.null_mean, null_95th_percentile=DD.null95, p_one_sided=DD.p,
    mean_rho_dir_unweighted=DD.Ts_unweighted, target_gene_protein_coding=DD.gene_pc, mean_rho_dir_protein_coding_gene=DD.Ts_pc_gene)).join(grp, on="signal_id")
FT = FIT.set_index("locus").loc[list(LT.locus)].reset_index()
FM = pd.DataFrame(dict(
    region_id=FT.locus.map(rid), locus_name=FT.locus.map(NAME), region_set=FT["set"].map({"genome-wide 50": "genome-wide significant locus", "additional 25": "additional region"}), n_snvs=FT.p, sample_size=FT.n,
    first_fit_converged=FT.first_converged, first_fit_iterations=FT.first_niter, first_fit_n_credible_sets=FT.first_n_cs, final_fit_lambda=FT["lambda"], converged=FT.converged, iterations=FT.niter,
    n_credible_sets=FT.n_cs, n_variants_in_two_credible_sets=FT.n_variants_in_two_cs, credible_sets_analysed=FT.converged & (FT.n_cs > 0)))

one = A[A.signal_group == "single-candidate"].copy(); many = A[A.signal_group == "multi-candidate"].copy()
def larger_single(r):
    if r.larger_gwas_outcome == NOT_DETECTED: return "not detected"
    assert r.larger_gwas_detected and int(r.larger_gwas_n_candidates) in (1, 2) and r.larger_gwas_top_rsid == r.representative_rsid and r.larger_gwas_contains_representative == True, r.signal_name_ad
    return {1: "one variant", 2: "two candidates"}[int(r.larger_gwas_n_candidates)]
one["order_group"] = np.where(one.eqtl_gene_is_nearest_and_top_ranked, 0, np.where(one.has_brain_eqtl, 1, np.where(one.representative_missense, 2, 3)))
one = one.sort_values(["order_group", "locus_name", "association_rank_in_region"]).reset_index(drop=True)
one["larger_gwas"] = [larger_single(r) for r in one.itertuples()]
T1 = one[["signal_id", "signal_name_ad", "association_rank_in_region", "eqtl_gene_is_nearest_and_top_ranked", "representative_rsid", "representative_variant", "representative_consequence", "representative_missense", "max_pip",
          "representative_is_gwas_lead", "nearest_gene_body", "brain_eqtl", "larger_gwas", "larger_gwas_outcome", "larger_gwas_n_candidates", "larger_gwas_top_rsid", "larger_gwas_top_pip", "larger_gwas_representative_pip",
          "top_ranked_gene", "representative_class"]]
many = many.sort_values(["n_candidates", "n_effective_candidates", "locus_name"])
many = pd.concat([many[many.n_effective_candidates < 2].sort_values("largest_weight", ascending=False), many[many.n_effective_candidates >= 2]])
TS = many[["signal_id", "signal_name_ad", "association_rank_in_region", "signal_subgroup", "n_candidates", "n_effective_candidates", "largest_weight", "n50", "n80", "representative_rsid", "representative_weight",
           "representative_missense", "nearest_gene_body", "nearest_gene_body_weight", "brain_eqtl", "eqtl_gene_is_nearest_and_top_ranked", "larger_gwas_outcome", "larger_gwas_n_candidates",
           "larger_gwas_n_effective_candidates", "top_ranked_gene", "top_ranked_gene_weight", "representative_class", "weight_on_representative_class", "candidates_to_80pct"]].copy()
TS.loc[TS.n80 > 5, "candidates_to_80pct"] = np.nan
Ax = A.set_index("signal_id")
T2 = Ec.sort_values("pip_product_max", ascending=False).groupby(["signal_id", "eqtl_gene"], sort=False).agg(
    cell_types=("ct", ", ".join), pip_product_max=("pip_product_max", "max"), shared_variant=("top_product_rsid", "first")).reset_index()
for c in ("signal_name_ad", "signal_group", "n_candidates", "n_effective_candidates", "eqtl_gene_is_nearest_and_top_ranked", "larger_gwas_outcome"): T2[c] = T2.signal_id.map(Ax[c])

for name, df in (("signals", S), ("candidates", C), ("eqtl_overlaps", E), ("larger_gwas", LGo), ("direction", DR), ("fine_mapping", FM),
                 ("single_candidate_signals", T1), ("multi_candidate_signals", TS), ("eqtl_pairs", T2)):
    df.to_csv(OUT/f"o01_{name}.csv", index=False, encoding="utf-8-sig")
    print(f"o01_{name}.csv: {len(df)} rows, {df.shape[1]} columns")
