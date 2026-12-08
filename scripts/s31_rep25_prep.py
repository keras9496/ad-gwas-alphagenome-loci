# [public version]
"""Define the 25 additional regions and annotate their SNVs.
Regions: associations of the study in the GWAS Catalog more than 1 Mb from the leads of the 50 regions
(APOE and MHC left out; region = lead +-250 kb). SNVs are filtered as in s01 and given LD scores and the
distance to the nearest protein-coding TSS (1000 Genomes European samples, Ensembl REST).
Reads:  <data>/sumstats/GCST90027158_buildGRCh38.tsv.gz, ref_1000G/, results/loci.csv
Writes: <data>/work/rep25/{loci.csv, snps_annot.parquet}, results/rep25_loci.csv
Run:    python s31_rep25_prep.py
"""
import json, re, subprocess, time, urllib.request
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; DATA = Path("D:/AD_GWAS_Atlas_data"); W = DATA/"work"; OUT = W/"rep25"; OUT.mkdir(exist_ok=True)
PL = str(DATA/"tools"/"plink2.exe"); REF = DATA/"ref_1000G"
if not (OUT/"loci.csv").exists():
    d = json.load(urllib.request.urlopen("https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90027158/associations?projection=associationByStudy&size=500", timeout=120))["_embedded"]["associations"]
    A = pd.DataFrame([dict(rsid=ra["riskAlleleName"].split("-")[0], cat_p=x["pvalue"]) for x in d for l in x["loci"] for ra in l["strongestRiskAlleles"]]).drop_duplicates("rsid")
    S = pd.read_csv(DATA/"sumstats"/"GCST90027158_buildGRCh38.tsv.gz", sep="\t", usecols=["variant_id", "chromosome", "base_pair_location", "p_value"], dtype={"chromosome": str})
    A = A.merge(S, left_on="rsid", right_on="variant_id"); L0 = pd.read_csv(ROOT/"results"/"loci.csv", dtype={"chr": str})
    def new(c, p):
        if (c == "19" and 43.9e6 <= p <= 45.9e6) or (c == "6" and 25e6 <= p <= 34e6): return False
        d_ = L0[L0.chr == c]; return (d_.pos - p).abs().min() > 1e6 if len(d_) else True
    A = A[[new(c, p) for c, p in zip(A.chromosome, A.base_pair_location)]].sort_values(["chromosome", "base_pair_location"])
    grp, last = [], None
    for r in A.itertuples():
        grp.append(grp[-1] if (last and r.chromosome == last[0] and r.base_pair_location - last[1] <= 1e6) else (grp[-1] + 1 if grp else 1)); last = (r.chromosome, r.base_pair_location)
    A["grp"] = grp; L = A.sort_values("cat_p").groupby("grp").head(1).sort_values("cat_p").reset_index(drop=True)
    L["locus"] = [f"R{i+1:02d}_chr{c}_{p // 1000}k" for i, (c, p) in enumerate(zip(L.chromosome, L.base_pair_location))]
    L = L.rename(columns={"chromosome": "chr", "base_pair_location": "pos", "p_value": "stageI_p"})[["locus", "rsid", "chr", "pos", "cat_p", "stageI_p"]]
    L["start"], L["end"] = L.pos - 250_000, L.pos + 250_000; L.to_csv(OUT/"loci.csv", index=False); L.to_csv(ROOT/"results"/"rep25_loci.csv", index=False)
L = pd.read_csv(OUT/"loci.csv", dtype={"chr": str}); print(f"좌위 {len(L)}", flush=True)
if not (OUT/"snps_annot.parquet").exists():
    cols = ["variant_id", "p_value", "chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "n_cases", "n_controls", "variant_alternate_id"]
    S = pd.read_csv(DATA/"sumstats"/"GCST90027158_buildGRCh38.tsv.gz", sep="\t", usecols=cols, dtype={"chromosome": str}); S["N"] = S.n_cases + S.n_controls
    S = S[(S.effect_allele.str.len() == 1) & (S.other_allele.str.len() == 1) & (S.N >= .8 * S.N.max())]; S["maf"] = np.minimum(S.effect_allele_frequency, 1 - S.effect_allele_frequency); S = S[S.maf >= .01]
    parts = []
    for r in L.itertuples():
        s = S[(S.chromosome == r.chr) & (S.base_pair_location >= r.start) & (S.base_pair_location <= r.end)].copy(); s["locus"] = r.locus; parts.append(s)
    X = pd.concat(parts, ignore_index=True); X["chr"] = X.chromosome; X["pos"] = X.base_pair_location; X["chi2"] = (X.beta / X.standard_error) ** 2
    sp = X.variant_alternate_id.str.split(":", expand=True); X["ref"], X["alt"] = sp[2], sp[3]; X["atlas_variant"] = sp[0] + ":" + sp[1] + ":" + sp[2] + ">" + sp[3]
    L[["chr", "start", "end", "locus"]].to_csv(OUT/"ranges.txt", sep="\t", header=False, index=False)
    subprocess.run([PL, "--pgen", str(REF/"all_hg38.pgen"), "--pvar", str(REF/"all_hg38_noannot.pvar.zst"), "--psam", str(REF/"hg38_corrected.psam"), "--keep", str(W/"eur.keep"),
                    "--extract", "range", str(OUT/"ranges.txt"), "--snps-only", "just-acgt", "--max-alleles", "2", "--maf", "0.005", "--set-all-var-ids", "chr@:#:$r:$a", "--new-id-max-allele-len", "10",
                    "--make-pgen", "--out", str(OUT/"eur"), "--threads", "16", "--silent"], check=True)
    TC_F = W/"tss_cache.json"; TC = json.loads(TC_F.read_text()) if TC_F.exists() else {}
    def tss(c, lo, hi):
        k = f"{c}:{max(lo, 1)}-{hi}"
        if k not in TC:
            for a in range(8):
                try: dd = json.load(urllib.request.urlopen(f"https://rest.ensembl.org/overlap/region/human/{k}?feature=gene;biotype=protein_coding;content-type=application/json", timeout=120)); break
                except Exception: time.sleep(5 * (a + 1))
            TC[k] = [g["start"] if g["strand"] == 1 else g["end"] for g in dd]; TC_F.write_text(json.dumps(TC))
        return np.array(TC[k] or [np.nan], float)
    out = []
    for r in L.itertuples():
        s = X[X.locus == r.locus].copy(); pre = OUT/f"{r.locus}_tmp"
        subprocess.run([PL, "--pfile", str(OUT/"eur"), "--chr", r.chr, "--from-bp", str(r.start), "--to-bp", str(r.end), "--export", "A-transpose", "--out", str(pre), "--silent"], check=True)
        G = pd.read_csv(f"{pre}.traw", sep="\t"); ids = G.SNP.to_numpy(); g = G.iloc[:, 6:].to_numpy(float)
        for f in OUT.glob(f"{r.locus}_tmp*"): f.unlink()
        g = np.where(np.isnan(g), np.nanmean(g, 1, keepdims=True), g); ok = g.std(1) > 0; g, ids = g[ok], ids[ok]
        z = (g - g.mean(1, keepdims=True)) / g.std(1, keepdims=True); n = z.shape[1]; Rm = z @ z.T / n; r2 = Rm ** 2; lds = (r2 - (1 - r2) / (n - 2)).sum(1)
        key = {}
        for i, v in enumerate(ids): c_, p_, a1, a2 = v.split(":"); key[(p_, a1, a2)] = i; key[(p_, a2, a1)] = i
        s["ref_idx"] = [key.get((str(p), a, b), -1) for p, a, b in zip(s.pos, s.ref, s.alt)]; s = s[s.ref_idx >= 0].copy(); s["ldscore"] = lds[s.ref_idx]
        lead = s.loc[s.p_value.idxmin()]; s["r2_lead"] = r2[s.ref_idx, int(lead.ref_idx)]
        t = tss(r.chr, r.start - 1_000_000, r.end + 1_000_000); s["tss_dist"] = np.nanmin(np.abs(s.pos.to_numpy()[:, None] - t[None, :]), 1)
        out.append(s.drop(columns=["ref_idx"])); print(f"{r.locus}: {len(s)} SNP, stage I 최소 p {s.p_value.min():.1e}", flush=True)
    pd.concat(out, ignore_index=True).to_parquet(OUT/"snps_annot.parquet", index=False)
X = pd.read_parquet(OUT/"snps_annot.parquet"); print(f"SNP {len(X):,}", flush=True)
print("완료")
