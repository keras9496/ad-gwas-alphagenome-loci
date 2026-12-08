"""Most severe consequence (Ensembl VEP REST) and distance to the nearest exon boundary (Ensembl REST) for the
SNVs of the sub-threshold regions.
Reads:  <data>/exp1e8/snps_annot.parquet, exp1e8/loci.csv
Writes: <data>/exp1e8/annot/{vep.parquet, exon_dist.parquet}
Run:    python f03_e8_annot.py
"""
import json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from pathlib import Path
X = Path("D:/AD_GWAS_Atlas_data/exp1e8"); A = X/"annot"; A.mkdir(exist_ok=True); VP = A/"vep_parts"; VP.mkdir(exist_ok=True)
T = pd.read_parquet(X/"snps_annot.parquet")[["atlas_variant", "locus"]].drop_duplicates("atlas_variant").reset_index(drop=True)
T["chr"] = T.atlas_variant.str.split(":").str[0].str.replace("chr", ""); T["pos"] = T.atlas_variant.str.split(":").str[1].astype(int)
T["ref"] = T.atlas_variant.str.split(":").str[2].str.split(">").str[0]; T["alt"] = T.atlas_variant.str.split(">").str[1]
def http(url, data=None, tries=8):
    for a in range(tries):
        try:
            req = urllib.request.Request(url, data=None if data is None else json.dumps(data).encode(), headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r: return json.load(r)
        except Exception:
            if a == tries - 1: raise
            time.sleep(min(5 * (a + 1), 60))
SPL = {"splice_donor_variant", "splice_acceptor_variant", "splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"}
def vep_chunk(i):
    f = VP/f"{i:06d}.parquet"
    if f.exists(): return
    s = T.iloc[i:i + 200]; res = http("https://rest.ensembl.org/vep/homo_sapiens/region", {"variants": [f"{r.chr} {r.pos} {r.atlas_variant} {r.ref} {r.alt} . . ." for r in s.itertuples()]})
    rows = []
    for x in res:
        terms = set(t for tc in x.get("transcript_consequences", []) for t in tc.get("consequence_terms", []))
        rows.append(dict(atlas_variant=x.get("id"), msc=x.get("most_severe_consequence"), missense=int("missense_variant" in terms), splice=int(bool(terms & SPL)),
                         splice_core=int(bool(terms & {"splice_donor_variant", "splice_acceptor_variant"}))))
    pd.DataFrame(rows).to_parquet(f, index=False)
if not (A/"vep.parquet").exists():
    with ThreadPoolExecutor(4) as ex: list(ex.map(vep_chunk, range(0, len(T), 200)))
    V = pd.concat([pd.read_parquet(f) for f in sorted(VP.glob("*.parquet"))]); V.to_parquet(A/"vep.parquet", index=False); print(f"VEP {len(V):,}/{len(T):,}", flush=True)
if not (A/"exon_dist.parquet").exists():
    out = []
    for lc, g in T.groupby("locus"):
        c = g.chr.iat[0]; s, e = g.pos.min() - 10_000, g.pos.max() + 10_000; ex = []
        for a in range(s, e, 4_000_000):
            ex += http(f"https://rest.ensembl.org/overlap/region/human/{c}:{a}-{min(a + 4_000_000 - 1, e)}?feature=exon;content-type=application/json")
        b = np.unique(np.array([x["start"] for x in ex] + [x["end"] for x in ex])) if ex else np.array([10 ** 12])
        j = np.searchsorted(b, g.pos.to_numpy()); d = np.minimum(np.abs(g.pos.to_numpy() - b[np.clip(j, 0, len(b) - 1)]), np.abs(g.pos.to_numpy() - b[np.clip(j - 1, 0, len(b) - 1)]))
        out.append(pd.DataFrame({"atlas_variant": g.atlas_variant, "exon_dist": d}))
    pd.concat(out).to_parquet(A/"exon_dist.parquet", index=False); print(f"엑손 거리 좌위 {T.locus.nunique()}", flush=True)
print("f03 완료", flush=True)
