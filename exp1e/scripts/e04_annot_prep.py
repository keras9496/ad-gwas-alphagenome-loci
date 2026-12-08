"""Annotations of the SNVs of the 75 regions: most severe consequence with missense and splice-site flags
(Ensembl VEP REST), distance to the nearest exon boundary (Ensembl REST), and GTEx v8 single-tissue eQTLs
and sQTLs of credible-set variants with PIP >= 0.1 (GTEx portal).
Reads:  <data>/exp1b/snp_table.parquet, work/s2*/out_P0
Writes: <data>/exp1e/annot/{vep.parquet, exon_dist.parquet, gtex.parquet}
Run:    python e04_annot_prep.py
"""
import json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from pathlib import Path
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e/annot"); X.mkdir(parents=True, exist_ok=True); VP = X/"vep_parts"; VP.mkdir(exist_ok=True)
T = pd.read_parquet(Path("D:/AD_GWAS_Atlas_data/exp1b")/"snp_table.parquet")[["atlas_variant", "locus"]].drop_duplicates("atlas_variant").reset_index(drop=True)
T["chr"] = T.atlas_variant.str.split(":").str[0].str.replace("chr", ""); T["pos"] = T.atlas_variant.str.split(":").str[1].astype(int)
T["ref"] = T.atlas_variant.str.split(":").str[2].str.split(">").str[0]; T["alt"] = T.atlas_variant.str.split(">").str[1]
def http(url, data=None, tries=8):
    for a in range(tries):
        try:
            req = urllib.request.Request(url, data=None if data is None else json.dumps(data).encode(), headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r: return json.load(r)
        except Exception as e:
            if a == tries - 1: raise
            time.sleep(min(5 * (a + 1), 60))
SPL = {"splice_donor_variant", "splice_acceptor_variant", "splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"}
def vep_chunk(i):
    f = VP/f"{i:05d}.parquet"
    if f.exists(): return
    s = T.iloc[i:i + 200]; res = http("https://rest.ensembl.org/vep/homo_sapiens/region", {"variants": [f"{r.chr} {r.pos} {r.atlas_variant} {r.ref} {r.alt} . . ." for r in s.itertuples()]})
    rows = []
    for x in res:
        terms = set(t for tc in x.get("transcript_consequences", []) for t in tc.get("consequence_terms", []))
        rows.append(dict(atlas_variant=x.get("id"), msc=x.get("most_severe_consequence"), missense=int("missense_variant" in terms), splice=int(bool(terms & SPL)),
                         splice_core=int(bool(terms & {"splice_donor_variant", "splice_acceptor_variant"}))))
    pd.DataFrame(rows).to_parquet(f, index=False)
if not (X/"vep.parquet").exists():
    with ThreadPoolExecutor(4) as ex: list(ex.map(vep_chunk, range(0, len(T), 200)))
    V = pd.concat([pd.read_parquet(f) for f in sorted(VP.glob("*.parquet"))]); V.to_parquet(X/"vep.parquet", index=False); print(f"VEP {len(V):,}/{len(T):,}", flush=True)
if not (X/"exon_dist.parquet").exists():
    out = []
    for lc, g in T.groupby("locus"):
        c = g.chr.iat[0]; s, e = g.pos.min() - 10_000, g.pos.max() + 10_000; ex = []
        for a in range(s, e, 4_000_000):
            ex += http(f"https://rest.ensembl.org/overlap/region/human/{c}:{a}-{min(a + 4_000_000 - 1, e)}?feature=exon;content-type=application/json")
        b = np.unique(np.array([x["start"] for x in ex] + [x["end"] for x in ex])) if ex else np.array([10 ** 12])
        j = np.searchsorted(b, g.pos.to_numpy()); d = np.minimum(np.abs(g.pos.to_numpy() - b[np.clip(j, 0, len(b) - 1)]), np.abs(g.pos.to_numpy() - b[np.clip(j - 1, 0, len(b) - 1)]))
        out.append(pd.DataFrame({"atlas_variant": g.atlas_variant, "exon_dist": d})); print(f"  엑손 {lc}: 경계 {len(b)}", flush=True)
    pd.concat(out).to_parquet(X/"exon_dist.parquet", index=False)
if not (X/"gtex.parquet").exists():
    P = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_pip.csv")])
    P = P[P.cs.notna() & (P.pip >= .1)].drop_duplicates("atlas_variant"); print(f"GTEx 대상 CS 변이 {len(P)}", flush=True)
    def gt(av):
        c, p, ra = av.split(":"); r, a = ra.split(">"); vid = f"{c}_{p}_{r}_{a}_b38"; o = {"atlas_variant": av}
        for k, ep in [("e", "singleTissueEqtl"), ("s", "singleTissueSqtl")]:
            js = http(f"https://gtexportal.org/api/v2/association/{ep}?datasetId=gtex_v8&variantId={vid}&itemsPerPage=250"); d = js.get("data", [])
            o[f"n_{k}qtl"] = len(d); o[f"{k}qtl_genes"] = ";".join(sorted({x["geneSymbol"] for x in d})); o[f"{k}qtl_minp"] = min([x["pValue"] for x in d], default=np.nan)
        return o
    with ThreadPoolExecutor(4) as ex: G = pd.DataFrame(list(ex.map(gt, P.atlas_variant)))
    G.merge(P[["atlas_variant", "pip", "cs", "locus"]], on="atlas_variant").to_parquet(X/"gtex.parquet", index=False)
    print(f"GTEx 완료: eQTL 있음 {(G.n_eqtl > 0).mean():.0%}, sQTL 있음 {(G.n_sqtl > 0).mean():.0%}", flush=True)
print("e04 완료")
