"""SNV-level summaries computed from the stored Atlas scores.

(1) Raw-feature class scores (percentile over all SNVs of the 75 regions, maximum within a class) by decile
    of association chi-square within loci: difference from the mean of deciles 1-5, with the standard error
    over loci.
(2) Area under the ROC curve of the protein score for missense variants and of the splicing score for
    splice-region variants.
(3) Minority-sign fraction: for each variant, among the RNA-seq tracks with |quantile| >= 0.5 for its most
    affected gene (at least five tracks), the fraction of tracks with the less frequent sign.

Reads:  D:/AD_GWAS_Atlas_data/work/locus_snps_annot.parquet, work/rep25/snps_annot.parquet,
        exp1e/mf/part_*.parquet, exp1e/annot/vep.parquet, exp1e/signed/variants.parquet, exp1e/signed/part_*.npz
Writes: exp1n/results/o04_score_by_decile.csv, o04_minority_sign.csv, o04_numbers.json
Run:    python o04_snv_level_values.py
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

OUT = Path(__file__).resolve().parents[2]/"exp1n"/"results"; OUT.mkdir(parents=True, exist_ok=True)
DATA = Path("D:/AD_GWAS_Atlas_data"); W = DATA/"work"; X = DATA/"exp1e"
KO = ["발현", "스플라이싱", "조절", "단백질", "보존"]
EN = {"발현": "Expression", "스플라이싱": "Splicing", "조절": "Regulatory", "단백질": "Protein", "보존": "Conservation"}

def load_scores():
    K = ["atlas_variant", "variant_id", "locus", "pos", "chi2"]
    D = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]], ignore_index=True)
    MF = pd.concat([pd.read_parquet(f) for f in sorted((X/"mf").glob("part_*.parquet"))]).drop_duplicates("atlas_variant")
    D = D.merge(MF, on="atlas_variant").sort_values(["locus", "pos"]).reset_index(drop=True)
    pct = lambda v: pd.Series(v).rank(pct=True).to_numpy(); F = {}
    for f in ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION", "DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"]: F[f] = pct(D[f"mf_MAX_ABS_{f}"].astype(float).abs().fillna(0))
    for f in ["MERGED_SPLICING", "ALPHAMISSENSE"]: F[f] = pct(D[f"mf_{f}"].astype(float).abs().fillna(0))
    for f in ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]: F[f] = pct(D[f"mf_{f}"].astype(float).fillna(D[f"mf_{f}"].min()))
    for f in ["PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"]: F[f] = (D[f"mf_{f}"].astype(float).fillna(0) > 0).astype(float).to_numpy()
    CLS = {"발현": ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION"], "조절": ["DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"], "스플라이싱": ["MERGED_SPLICING"],
           "단백질": ["ALPHAMISSENSE", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"], "보존": ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]}
    for c in KO: D[f"S_{c}"] = np.max(np.column_stack([F[f] for f in CLS[c]]), 1)
    return D

def minority_sign():
    V = pd.read_parquet(X/"signed"/"variants.parquet"); Kc = ["atlas_variant", "variant_id", "locus", "pos", "chi2", "ref", "alt", "effect_allele", "beta"]
    A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[Kc], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[Kc]]).drop_duplicates("atlas_variant"); V = V.merge(A.drop(columns=["locus"]), on="atlas_variant")
    Z = [np.load(f, allow_pickle=True) for f in sorted((X/"signed").glob("part_*.npz"))]; Q = np.vstack([z["Q"] for z in Z]).astype(np.float32); vv = np.concatenate([z["variant"] for z in Z]); gg = np.concatenate([z["gene"] for z in Z])
    V["s"] = np.where(V.effect_allele == V.alt, np.sign(V.beta), np.where(V.effect_allele == V.ref, -np.sign(V.beta), np.nan)); V = V[V.s.notna() & (V.s != 0)]
    IDX = pd.Series(np.arange(len(vv)), index=pd.MultiIndex.from_arrays([vv, gg])); IDX = IDX[~IDX.index.duplicated()]; LV0 = set(IDX.index.get_level_values(0)); out = []
    for v in V.atlas_variant:
        if v not in LV0: continue
        rows = IDX.xs(v, level=0); q = Q[rows.to_numpy()[np.argmax(np.abs(Q[rows.to_numpy()]).max(1))]]; mk = np.abs(q) >= .5
        if mk.sum() >= 5: p_ = (q[mk] > 0).mean(); out.append((v, int(mk.sum()), min(p_, 1 - p_)))
    return pd.DataFrame(out, columns=["atlas_variant", "n_tracks", "minority_sign_fraction"])

D = load_scores(); assert D.locus.nunique() == 75
D["dec"] = D.groupby("locus").chi2.rank(pct=True).mul(10).clip(upper=9.999).astype(int)
tab = D.groupby(["locus", "dec"])[[f"S_{c}" for c in KO]].mean(); mdec = tab.groupby("dec").mean(); sdec = tab.groupby("dec").sem()
T = pd.DataFrame({"decile": np.arange(10) + 1})
for c in KO:
    T[f"{EN[c]}_difference_points"] = (100 * (mdec[f"S_{c}"] - mdec[f"S_{c}"].iloc[:5].mean())).to_numpy(); T[f"{EN[c]}_se_points"] = (100 * sdec[f"S_{c}"]).to_numpy()
T.to_csv(OUT/"o04_score_by_decile.csv", index=False)

V = D.merge(pd.read_parquet(X/"annot"/"vep.parquet"), on="atlas_variant", how="left"); hasv = V.msc.notna()
genic = hasv & ~V.msc.isin(["intergenic_variant", "upstream_gene_variant", "downstream_gene_variant", "regulatory_region_variant", "TF_binding_site_variant"]); auc = {}
for key, yt, sc in [("missense", (V.missense == 1)[hasv], V.loc[hasv, "S_단백질"]), ("splice", (V.splice == 1)[genic], V.loc[genic, "S_스플라이싱"])]:
    auc[key] = dict(auc=float(roc_auc_score(yt.to_numpy(), sc.to_numpy())), n_pos=int(yt.sum()), n=int(len(yt)))

M = minority_sign(); M.to_csv(OUT/"o04_minority_sign.csv", index=False); m = M.minority_sign_fraction.to_numpy()
J = dict(n_snvs=int(len(D)), auc=auc, minority_sign=dict(n=int(len(m)), frac_ge_0_10=float((m >= .1).mean()), frac_zero=float((m == 0).mean()), median=float(np.median(m))),
         score_by_decile={EN[c]: [float(x) for x in T[f"{EN[c]}_difference_points"]] for c in KO})
(OUT/"o04_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps({k: J[k] for k in ("n_snvs", "auc", "minority_sign")}, ensure_ascii=False))
