"""List of SNVs in the windows of the sub-threshold regions that pass the SNV filter of f01 (the SNVs whose Atlas scores are needed).
Reads:  <data>/exp1e8/loci.csv, sumstats/GCST90027158_buildGRCh38.tsv.gz
Writes: <data>/exp1e8/snv_list.parquet
Run:    python f01b_e8_snv_list.py [output file]
"""
import sys
import numpy as np, pandas as pd
from pathlib import Path
O = Path("D:/AD_GWAS_Atlas_data/exp1e8"); L = pd.read_csv(O/"loci.csv", dtype={"chr": str})
cols = ["p_value", "chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "n_cases", "n_controls", "variant_alternate_id"]
S = pd.read_csv("D:/AD_GWAS_Atlas_data/sumstats/GCST90027158_buildGRCh38.tsv.gz", sep="\t", usecols=cols, dtype={"chromosome": str}); S["N"] = S.n_cases + S.n_controls
S = S[(S.effect_allele.str.len() == 1) & (S.other_allele.str.len() == 1)]; S = S[S.N >= .8 * S.N.max()]
S["maf"] = np.minimum(S.effect_allele_frequency, 1 - S.effect_allele_frequency); S = S[S.maf >= .01]
parts = []
for r in L.itertuples():
    s = S[(S.chromosome == r.chr) & (S.base_pair_location >= r.start) & (S.base_pair_location <= r.end)]
    sp = s.variant_alternate_id.str.split(":", expand=True); parts.append(pd.DataFrame({"atlas_variant": sp[0] + ":" + sp[1] + ":" + sp[2] + ">" + sp[3], "set": r.set}))
X = pd.concat(parts).drop_duplicates("atlas_variant"); X.to_parquet(sys.argv[1] if len(sys.argv) > 1 else O/"snv_list.parquet", index=False); print(X.set.value_counts().to_dict(), len(X))
