"""SNV-level tables of example loci (position, chi-square, r2 with the lead, PIP, class scores, GTEx status,
predicted class) and the 371-track risk-allele-oriented profiles of two variants at TREM2.
Reads:  <data>/work/*annot.parquet, work/ld/, work/s2*/out_P0, exp1e/mf/, exp1e/annot/, exp1e/ct/, exp1e/signed/
Writes: results/fig_data/locus_<id>.csv, trem2_profiles.csv
Run:    python d01_figure_data.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, re, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"/"fig_data"; OUT.mkdir(parents=True, exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e")
LOCI = ["L022_chr17_44352k", "L016_chr10_80494k", "L018_chr4_11023k", "L001_chr2_127135k", "L014_chr14_92472k", "L008_chr6_41161k"]
K = ["atlas_variant", "variant_id", "locus", "pos", "chi2", "maf"]
D = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]], ignore_index=True)
MF = pd.concat([pd.read_parquet(f) for f in sorted((X/"mf").glob("part_*.parquet"))]).drop_duplicates("atlas_variant")
D = D.merge(MF, on="atlas_variant").merge(pd.read_parquet(X/"annot"/"vep.parquet"), on="atlas_variant", how="left").sort_values(["locus", "pos"]).reset_index(drop=True)
pct = lambda v: pd.Series(v).rank(pct=True).to_numpy(); F = {}
for f in ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION", "DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"]: F[f] = pct(D[f"mf_MAX_ABS_{f}"].astype(float).abs().fillna(0))
for f in ["MERGED_SPLICING", "ALPHAMISSENSE"]: F[f] = pct(D[f"mf_{f}"].astype(float).abs().fillna(0))
for f in ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]: F[f] = pct(D[f"mf_{f}"].astype(float).fillna(D[f"mf_{f}"].min()))
for f in ["PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"]: F[f] = (D[f"mf_{f}"].astype(float).fillna(0) > 0).astype(float).to_numpy()
CLS = {"expr": ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION"], "reg": ["DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"], "splice": ["MERGED_SPLICING"],
       "protein": ["ALPHAMISSENSE", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"], "cons": ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]}
for c in CLS: D[f"S_{c}"] = np.max(np.column_stack([F[f] for f in CLS[c]]), 1)
D = D[["atlas_variant", "variant_id", "locus", "pos", "chi2", "maf", "msc"] + [f"S_{c}" for c in CLS]]
src = (E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e08_entropy.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== G1')], g)
CL = g["CL"]; lab = g["D"][["atlas_variant", "lab"]].assign(label=lambda d: d.lab.map(lambda k: CL[k]))
D = D.merge(lab[["atlas_variant", "label"]], on="atlas_variant", how="left")
PIP = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_pip.csv")])
GT = pd.read_parquet(X/"annot"/"gtex.parquet")[["atlas_variant", "n_eqtl", "eqtl_genes", "n_sqtl", "sqtl_genes"]]
for lc in LOCI:
    d = D[D.locus == lc].copy(); pp = PIP[PIP.locus == lc][["atlas_variant", "pip", "cs"]]; d = d.merge(pp, on="atlas_variant", how="left")
    z = np.load(W/"ld"/f"{lc}.npz", allow_pickle=True); v = pd.Index(z["variant"].astype(str))
    ref = d.loc[d.pip.idxmax(), "atlas_variant"]; i = v.get_indexer([ref])[0]; r2 = pd.Series(z["R"][i].astype(float) ** 2, index=v)
    lead = d.loc[d.chi2.idxmax(), "atlas_variant"]; il = v.get_indexer([lead])[0]; r2l = pd.Series(z["R"][il].astype(float) ** 2, index=v)
    d["r2_toppip"] = d.atlas_variant.map(r2); d["r2_lead"] = d.atlas_variant.map(r2l); d["is_toppip"] = d.atlas_variant == ref; d["is_lead"] = d.atlas_variant == lead
    d = d.merge(GT, on="atlas_variant", how="left"); d.to_csv(OUT/f"locus_{lc.split('_')[0]}.csv", index=False)
    cs = d[d.cs.notna()]
    print(lc, f"SNV {len(d)}, CS 구성원 {len(cs)}, 최대 PIP 변이 {ref} ({d.pip.max():.2f}), 선도 {lead}")
    print(cs.sort_values("pip", ascending=False)[["variant_id", "pos", "pip", "cs", "S_expr", "S_splice", "label", "msc", "eqtl_genes", "sqtl_genes"]].head(15).to_string())
V = pd.read_parquet(X/"signed"/"variants.parquet"); Kc = ["atlas_variant", "variant_id", "locus", "ref", "alt", "effect_allele", "beta"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[Kc], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[Kc]]).drop_duplicates("atlas_variant"); V = V.merge(A.drop(columns=["locus"]), on="atlas_variant")
V["s"] = np.where(V.effect_allele == V.alt, np.sign(V.beta), -np.sign(V.beta)); SV = V.set_index("atlas_variant").s
Z = [np.load(f, allow_pickle=True) for f in sorted((X/"signed").glob("part_*.npz"))]; Q = np.vstack([z["Q"] for z in Z]).astype(np.float32); vv = np.concatenate([z["variant"] for z in Z]); gg = np.concatenate([z["gene"] for z in Z])
df = pd.DataFrame({"v": vv, "g": gg, "i": np.arange(len(vv))}).drop_duplicates(["v", "g"]); idx = df.set_index(["v", "g"]).i
Rc = pd.read_csv(E1E/"results"/"e11_snp_class.csv"); lv = V[(V.locus == "L008_chr6_41161k") & V.role.str.contains("lead")].atlas_variant.iat[0]
iv = Rc[(Rc.locus == "L008_chr6_41161k") & (Rc.rsid == "rs4714447")]; tg = iv.gene.iat[0]; ivv = iv.variant.iat[0]
TR = pd.read_csv(X/"ct"/"tracks_RNA_SEQ.csv"); TR["cls"] = TR.biosample_name.astype(str).map(g["cls"])
prof = pd.DataFrame({"track": np.arange(len(TR)), "biosample": TR.biosample_name.astype(str), "cls": TR.cls, "lead": Q[idx[(lv, tg)]] * SV[lv], "rs4714447": Q[idx[(ivv, tg)]] * SV[ivv]})
for col in [c for c in TR.columns if c not in ("biosample_name", "cls")][:6]: prof[f"tr_{col}"] = TR[col].astype(str).to_numpy()
prof.to_csv(OUT/"trem2_profiles.csv", index=False)
print("TREM2:", lv, ivv, tg, "Spearman", pd.Series(prof["lead"]).corr(pd.Series(prof["rs4714447"]), method="spearman"))
print(prof.groupby("cls")[["lead", "rs4714447"]].mean().round(2).to_string())
print("tracks columns:", TR.columns.tolist())
