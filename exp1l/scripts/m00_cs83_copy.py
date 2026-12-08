"""Copy of the fine-mapping output without the credible sets of the two regions in which fine-mapping did not
converge: in their <locus>_pip.csv the column cs is emptied and <locus>_cs.csv is replaced by a single row
without a credible set; files of the other regions are copied unchanged.
Reads:  <data>/work/s2/out_P0, work/s2_rep25/out_P0
Writes: <data>/exp1l/out_P0_83/{s2,s2_rep25}/
Run:    python m00_cs83_copy.py [output folder]
"""
import sys, glob, os, shutil
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
TWO = ("L006_chr11_60254k", "L028_chr16_30010k"); n = 0
DST = sys.argv[1] if len(sys.argv) > 1 else "D:/AD_GWAS_Atlas_data/exp1l/out_P0_83"
for src, sub in [("D:/AD_GWAS_Atlas_data/work/s2/out_P0", "s2"), ("D:/AD_GWAS_Atlas_data/work/s2_rep25/out_P0", "s2_rep25")]:
    dst = os.path.join(DST, sub); os.makedirs(dst, exist_ok=True)
    for f in glob.glob(src + "/*_pip.csv") + glob.glob(src + "/*_cs.csv"):
        b = os.path.basename(f); lc = b.replace("_pip.csv", "").replace("_cs.csv", "")
        if lc in TWO:
            d = pd.read_csv(f)
            if b.endswith("_pip.csv"): d["cs"] = pd.NA
            else: d = pd.DataFrame({"locus": [lc], "cs": [pd.NA], "size": [0], "max_pip": [pd.NA], "purity": [pd.NA], "lead": [pd.NA]})
            d.to_csv(os.path.join(dst, b), index=False)
        else: shutil.copy(f, os.path.join(dst, b))
        n += 1
print("files written:", n)
P = pd.concat([pd.read_csv(f).assign(locus=os.path.basename(f).replace("_pip.csv", "")) for d in [os.path.join(DST, "s2"), os.path.join(DST, "s2_rep25")] for f in glob.glob(d + "/*_pip.csv")])
c = P[P.cs.notna()]; print("loci", P.locus.nunique(), "| credible sets", c.groupby(["locus", "cs"]).ngroups, "| loci with CS", c.locus.nunique(), "| CS variants", len(c))
