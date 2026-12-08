"""One row for each of the 75 regions: window, lead variant, risk allele and its frequency, effect, P values,
number of analysed SNVs, nearest protein-coding genes, GWAS Catalog genes, convergence flag, number of
credible sets and largest PIP. Answers of the Ensembl and GWAS Catalog lookups are kept in
results/e13_loci_s3/_cache_*.json and read from there when present.
Reads:  results/loci.csv, <data>/work/rep25/loci.csv, work/*annot.parquet, sumstats/, work/s2*/out_P0
Writes: results/e13_loci_s3/loci75_table_S3.csv
Run:    python e13_loci_table_s3.py
"""
import json, time, urllib.request
import numpy as np, pandas as pd
from pathlib import Path
EXP = Path(__file__).resolve().parents[1]; OUT = EXP/"results"/"e13_loci_s3"; OUT.mkdir(exist_ok=True)
SRC = EXP.parent; W = Path("D:/AD_GWAS_Atlas_data/work")
def http(url, tries=8):
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=120) as r: return json.load(r)
        except Exception:
            if a == tries - 1: raise
            time.sleep(3 * (a + 1))
def cached(name, fn):
    f = OUT/f"_cache_{name}.json"
    if f.exists(): return json.loads(f.read_text(encoding="utf-8"))
    v = fn(); f.write_text(json.dumps(v), encoding="utf-8"); return v

L = pd.read_csv(SRC/"results"/"loci.csv").rename(columns={"variant_id": "rsid", "p_value": "p_cat"})[["locus", "rsid", "chr", "pos", "start", "end"]]
R = pd.read_csv(W/"rep25"/"loci.csv")[["locus", "rsid", "chr", "pos", "start", "end", "cat_p"]]
A = pd.concat([L.assign(set="original 50"), R.assign(set="replication 25")], ignore_index=True)
S = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet"), pd.read_parquet(W/"rep25"/"snps_annot.parquet")], ignore_index=True)
assert len(S) == 111_446, len(S)
A["n_snv_analysed"] = A.locus.map(S.groupby("locus").size())
A["min_p_stageI_analysed_snv"] = A.locus.map(S.groupby("locus").p_value.min())
lead = S.merge(A[["locus", "rsid"]], left_on=["locus", "variant_id"], right_on=["locus", "rsid"])
miss = A[~A.locus.isin(lead.locus)]
def ss_lookup():
    want = set(miss.rsid); hits = []
    for ch in pd.read_csv("D:/AD_GWAS_Atlas_data/sumstats/GCST90027158_buildGRCh38.tsv.gz", sep="	", chunksize=1_000_000,
                          usecols=["variant_id", "p_value", "chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "variant_alternate_id"]):
        hits.append(ch[ch.variant_id.isin(want)])
    return pd.concat(hits).to_dict("records")
X = pd.DataFrame(cached("sumstats_missing_leads", ss_lookup)).merge(miss[["locus", "rsid"]], left_on="variant_id", right_on="rsid")
X["atlas_variant"] = X.variant_alternate_id.str.replace(r":([ACGT]+):([ACGT]+)$", lambda m: f":{m.group(1)}>{m.group(2)}", regex=True)
lead = pd.concat([lead, X], ignore_index=True)
assert lead.locus.nunique() == 75, lead.locus.nunique()
A["lead_in_common_snv_set"] = np.where(A.locus.isin(miss.locus), "no", "yes")
A["lead_maf"] = A.locus.map(lead.set_index("locus").effect_allele_frequency.map(lambda f: min(f, 1 - f)))
lead = lead.set_index("locus")
A["lead_variant_hg38"] = A.locus.map(lead.atlas_variant)
A["effect_allele"] = A.locus.map(lead.effect_allele); A["other_allele"] = A.locus.map(lead.other_allele)
A["beta_effect_allele"] = A.locus.map(lead.beta); A["se"] = A.locus.map(lead.standard_error)
pos_beta = A.beta_effect_allele > 0
A["risk_allele"] = np.where(pos_beta, A.effect_allele, A.other_allele)
A["non_risk_allele"] = np.where(pos_beta, A.other_allele, A.effect_allele)
eaf = A.locus.map(lead.effect_allele_frequency)
A["risk_allele_freq"] = np.where(pos_beta, eaf, 1 - eaf)
A["OR_risk_allele"] = np.exp(A.beta_effect_allele.abs())
A["p_stageI"] = A.locus.map(lead.p_value)
A["p_gwas_catalog"] = A.cat_p
A["window_hg38"] = "chr" + A.chr.astype(str) + ":" + A.start.astype(str) + "-" + A.end.astype(str)
A["label_Mb"] = "chr" + A.chr.astype(str) + ":" + (A.pos / 1e6).map(lambda x: f"{x:.2f}") + " Mb"

def genes(c, p):
    k = f"{c}:{max(p - 1_000_000, 1)}-{p + 1_000_000}"
    return http(f"https://rest.ensembl.org/overlap/region/human/{k}?feature=gene;biotype=protein_coding;content-type=application/json")
G = cached("ensembl_genes", lambda: {r.locus: genes(r.chr, int(r.pos)) for r in A.itertuples()})
ens_rel = cached("ensembl_info", lambda: http("https://rest.ensembl.org/info/data?content-type=application/json"))
near, near3, inside, dist = [], [], [], []
for r in A.itertuples():
    g = pd.DataFrame(G[r.locus]); g = g[g.external_name.notna()]
    g["tss"] = np.where(g.strand == 1, g.start, g.end); g["d"] = (g.tss - r.pos).abs()
    g = g.sort_values("d").drop_duplicates("external_name")
    near.append(g.external_name.iat[0]); dist.append(int(g.d.iat[0])); near3.append(", ".join(g.external_name.iloc[:3]))
    ins = g[(g.start <= r.pos) & (g.end >= r.pos)].external_name
    inside.append(", ".join(sorted(ins)) if len(ins) else "")
A["nearest_gene_TSS"] = near; A["nearest_gene_TSS_dist_bp"] = dist; A["nearest3_genes_TSS"] = near3; A["genes_containing_lead"] = inside

def cat():
    out, page = [], 0
    while True:
        js = http(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=GCST90027158&size=100&page={page}")
        for a in js.get("_embedded", {}).get("associations", []):
            for sa, loc in zip(a.get("snp_allele", []), a.get("locations", []) or [""]):
                out.append(dict(rsid=sa["rs_id"], effect_allele=sa.get("effect_allele"), OR=a.get("or_per_copy_num"), p=a.get("p_value"), location=loc,
                                mapped_genes=";".join(a.get("mapped_genes", []) or [])))
        page += 1
        if page >= js["page"]["totalPages"]: break
    return out
C = pd.DataFrame(cached("gwas_catalog_v2", cat))
C["chr"] = C.location.str.split(":").str[0]; C["cpos"] = pd.to_numeric(C.location.str.split(":").str[1], errors="coerce")
mg, how, cat_rs, cat_ea, cat_or, cat_p = [], [], [], [], [], []
for r in A.itertuples():
    m = C[C.rsid == r.rsid]
    if len(m): how.append("same rsID")
    else:
        m = C[(C.chr == str(r.chr)) & (C.cpos >= r.start) & (C.cpos <= r.end)]; how.append("other rsID in window" if len(m) else "not in Catalog")
    m = m.sort_values("p"); e = len(m) > 0
    mg.append(m.mapped_genes.iat[0] if e else ""); cat_rs.append(m.rsid.iat[0] if e else ""); cat_ea.append(m.effect_allele.iat[0] if e else "")
    cat_or.append(m.OR.iat[0] if e else np.nan); cat_p.append(m.p.iat[0] if e else np.nan)
A["catalog_match"] = how; A["catalog_rsid"] = cat_rs; A["catalog_mapped_genes"] = mg; A["catalog_effect_allele"] = cat_ea; A["catalog_OR"] = cat_or; A["catalog_p"] = cat_p
same = A.catalog_rsid == A.rsid
cat_risk_is_effect = A.catalog_OR > 1
agree = np.where(cat_risk_is_effect, A.catalog_effect_allele == A.risk_allele, A.catalog_effect_allele == A.non_risk_allele)
A["risk_direction_matches_catalog"] = np.where(same & A.catalog_OR.notna(), np.where(agree, "yes", "no"), "")

MIS = {"L006_chr11_60254k": "suspected (SuSiE non-convergence; MS4A)", "L028_chr16_30010k": "suspected (SuSiE non-convergence; five size-1 CSs with PIP 1)"}
A["ld_mismatch"] = A.locus.map(MIS).fillna("no")
CS = pd.concat([pd.read_csv(f) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_cs.csv")])
A["n_credible_sets_P0"] = A.locus.map(CS.groupby("locus").cs.apply(lambda x: int(x.notna().sum())))
A["max_pip_P0"] = A.locus.map(CS.groupby("locus").max_pip.max())

cols = ["locus", "set", "label_Mb", "window_hg38", "rsid", "lead_variant_hg38", "chr", "pos", "risk_allele", "non_risk_allele", "risk_allele_freq", "OR_risk_allele",
        "beta_effect_allele", "se", "effect_allele", "p_stageI", "p_gwas_catalog", "n_snv_analysed", "min_p_stageI_analysed_snv", "lead_in_common_snv_set", "lead_maf", "nearest_gene_TSS", "nearest_gene_TSS_dist_bp", "nearest3_genes_TSS",
        "genes_containing_lead", "catalog_mapped_genes", "catalog_match", "catalog_rsid", "catalog_effect_allele", "catalog_OR", "catalog_p", "risk_direction_matches_catalog",
        "ld_mismatch", "n_credible_sets_P0", "max_pip_P0"]
A[cols].to_csv(OUT/"loci75_table_S3.csv", index=False, encoding="utf-8-sig")
print(f"75 영역 저장. Ensembl release {ens_rel.get('releases')}", flush=True)
print("Catalog 대응:", A.catalog_match.value_counts().to_dict(), "| 위험 방향 Catalog 일치:", A.risk_direction_matches_catalog.value_counts().to_dict())
nm = A[A.catalog_mapped_genes.ne("") & ~A.apply(lambda r: r.nearest_gene_TSS in r.catalog_mapped_genes.split(";"), axis=1)]
print(f"가장 가까운 유전자가 Catalog mapped gene에 없는 영역 {len(nm)}개")
print(A[A.locus.str.match("L03[89]")][["locus", "label_Mb", "rsid", "nearest3_genes_TSS", "genes_containing_lead", "catalog_mapped_genes", "catalog_match"]].to_string(index=False))
print(A[A.risk_direction_matches_catalog == "no"][["locus", "rsid", "risk_allele", "beta_effect_allele", "effect_allele", "catalog_effect_allele", "catalog_OR"]].to_string(index=False))
