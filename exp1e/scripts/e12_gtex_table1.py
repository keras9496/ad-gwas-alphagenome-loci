"""GTEx v8 single-tissue eQTL and sQTL records of credible-set variants with PIP >= 0.1, one row for each
variant, gene and tissue (GTEx portal).
Reads:  <data>/work/s2*/out_P0, work/*annot.parquet, exp1e/annot/gtex.parquet
Writes: results/e12_gtex/gtex_v8_cs_pip0.1_long.csv, gtex_v8_cs_pip0.1_by_variant.csv,
        gtex_v8_cs_pip0.1_by_locus_gene.csv, loci75_gtex_coverage.csv
Run:    python e12_gtex_table1.py
"""
import json, time, urllib.request
import pandas as pd
from pathlib import Path
EXP = Path(__file__).resolve().parents[1]; OUT = EXP/"results"/"e12_gtex"; OUT.mkdir(exist_ok=True)
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e")
def http(url, tries=8):
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=120) as r: return json.load(r)
        except Exception:
            if a == tries - 1: raise
            time.sleep(2 * (a + 1))
P = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_pip.csv")])
P = P[P.cs.notna() & (P.pip >= .1)].drop_duplicates("atlas_variant")
print(f"대상 CS 변이 {len(P)}, 좌위 {P.locus.nunique()}", flush=True)
rows = []
for k, av in enumerate(P.atlas_variant):
    c, p, ra = av.split(":"); r, a = ra.split(">"); vid = f"{c}_{p}_{r}_{a}_b38"
    for typ, ep in [("eQTL", "singleTissueEqtl"), ("sQTL", "singleTissueSqtl")]:
        page = 0
        while True:
            js = http(f"https://gtexportal.org/api/v2/association/{ep}?datasetId=gtex_v8&variantId={vid}&itemsPerPage=250&page={page}")
            for x in js.get("data", []):
                rows.append(dict(atlas_variant=av, rsid=x.get("snpId"), qtl_type=typ, gene_symbol=x.get("geneSymbol"), gencode_id=x.get("gencodeId"),
                                 tissue=x.get("tissueSiteDetailId"), pvalue=x.get("pValue"), nes=x.get("nes"), phenotype_id=x.get("phenotypeId")))
            pi = js.get("paging_info", {}); page += 1
            if page >= pi.get("numberOfPages", 1): break
    if (k + 1) % 25 == 0: print(f"  {k + 1}/{len(P)}", flush=True)
L = pd.DataFrame(rows).merge(P[["atlas_variant", "locus", "cs", "pip"]], on="atlas_variant")
nd = L.duplicated().sum(); L = L.drop_duplicates(); print(f"API 중복 기록 제거 {nd}행", flush=True)
L = L[["locus", "atlas_variant", "rsid", "cs", "pip", "qtl_type", "gene_symbol", "gencode_id", "tissue", "pvalue", "nes", "phenotype_id"]].sort_values(["locus", "atlas_variant", "qtl_type", "gene_symbol", "pvalue"])
L.to_csv(OUT/"gtex_v8_cs_pip0.1_long.csv", index=False)
def summ(g, typ):
    s = g[g.qtl_type == typ]
    return pd.Series({f"n_{typ}": len(s), f"{typ}_genes": ";".join(sorted(s.gene_symbol.dropna().unique())), f"{typ}_n_tissues": s.tissue.nunique(), f"{typ}_minp": s.pvalue.min() if len(s) else float("nan")})
S = P[["locus", "atlas_variant", "cs", "pip"]].copy()
S["rsid"] = S.atlas_variant.map(L.drop_duplicates("atlas_variant").set_index("atlas_variant").rsid)
for typ in ["eQTL", "sQTL"]:
    S = S.join(pd.DataFrame({av: summ(L[L.atlas_variant == av], typ) for av in S.atlas_variant}).T, on="atlas_variant")
S.sort_values(["locus", "pip"], ascending=[True, False]).to_csv(OUT/"gtex_v8_cs_pip0.1_by_variant.csv", index=False)
G = (L.groupby(["locus", "qtl_type", "gene_symbol"]).agg(n_variants=("atlas_variant", "nunique"), n_tissues=("tissue", "nunique"), min_p=("pvalue", "min"),
     tissues=("tissue", lambda t: ";".join(sorted(set(t))))).reset_index().sort_values(["locus", "qtl_type", "min_p"]))
G.to_csv(OUT/"gtex_v8_cs_pip0.1_by_locus_gene.csv", index=False)
CSF = pd.concat([pd.read_csv(f) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_cs.csv")])
A = CSF.groupby("locus").agg(n_cs=("cs", lambda x: int(x.notna().sum())), max_pip=("max_pip", "max")).reset_index()
A["n_cs_variants_pip0.1"] = A.locus.map(P.groupby("locus").size()).fillna(0).astype(int)
A["gtex_queried"] = A["n_cs_variants_pip0.1"] > 0
A.to_csv(OUT/"loci75_gtex_coverage.csv", index=False)
print(f"완료: 기록 {len(L)}행, 좌위 {len(A)}개 중 조회 {int(A.gtex_queried.sum())}개", flush=True)
E = pd.read_parquet(X/"annot"/"gtex.parquet").set_index("atlas_variant"); S2 = S.set_index("atlas_variant")
print("e04와 eQTL 유전자 목록 일치:", (E.eqtl_genes.fillna("") == S2.loc[E.index, "eQTL_genes"].fillna("")).mean(),
      "| sQTL:", (E.sqtl_genes.fillna("") == S2.loc[E.index, "sQTL_genes"].fillna("")).mean(),
      "| eQTL 건수:", (E.n_eqtl == S2.loc[E.index, "n_eQTL"]).mean(), "| sQTL 건수:", (E.n_sqtl == S2.loc[E.index, "n_sQTL"]).mean(), flush=True)
