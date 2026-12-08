"""Assign the lead variants reported by Bellenguez et al. 2022 to the 75 regions and name each region.
Positions of rsIDs are taken from the summary statistics (GRCh38).
Reads:  results/loci.csv, <data>/work/rep25/loci.csv, sumstats/GCST90027158_buildGRCh38.tsv.gz,
        exp1e/results/e13_loci_s3/loci75_table_S3.csv
Writes: results/h00_locus_names.csv, h00_bellenguez_entries.csv
Run:    python h00_locus_names.py
"""
import sys, gzip
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"
SUMSTATS = Path("D:/AD_GWAS_Atlas_data/sumstats/GCST90027158_buildGRCh38.tsv.gz")

KNOWN = """rs679515 1 207577223 CR1 CR1
rs6733839 2 127135234 BIN1 BIN1
rs10933431 2 233117202 INPP5D INPP5D
rs6846529 4 11023507 CLNK CLNK/HS3ST1
rs6605556 6 32615322 HLA-DQA1 HLA
rs10947943 6 41036354 UNC5CL TREM2
rs143332484 6 41161469 TREM2 TREM2
rs75932628 6 41161514 TREM2 TREM2
rs60755019 6 41181270 TREML2 TREM2
rs7767350 6 47517390 CD2AP CD2AP
rs6966331 7 37844191 EPDR1 NME8
rs7384878 7 100334426 SPDYE3 ZCWPW1/NYAP1
rs11771145 7 143413669 EPHA1 EPHA1
rs73223431 8 27362470 PTK2B PTK2B
rs11787077 8 27607795 CLU CLU
rs7912495 10 11676714 USP6NL ECHDC3
rs10437655 11 47370397 SPI1 CELF1/SPI1
rs1582763 11 60254475 MS4A4A MS4A
rs3851179 11 86157598 EED PICALM
rs74685827 11 121482368 SORL1 SORL1
rs11218343 11 121564878 SORL1 SORL1
rs17125924 14 52924962 FERMT2 FERMT2
rs7401792 14 92464917 SLC24A4 SLC24A4/RIN3
rs12590654 14 92472511 SLC24A4 SLC24A4/RIN3
rs8025980 15 50701814 SPPL2A SPPL2A
rs602602 15 58764824 MINDY2 ADAM10
rs117618017 15 63277703 APH1B APH1B
rs889555 16 31111250 BCKDK KAT8
rs4985556 16 70660097 IL34 IL34
rs12446759 16 81739398 PLCG2 PLCG2
rs72824905 16 81908423 PLCG2 PLCG2
rs7225151 17 5233752 SCIMP SCIMP/RABEP1
rs199515 17 46779275 WNT3 MAPT
rs616338 17 49219935 ABI3 ABI3
rs2526377 17 58332680 TSPOAP1 TSPOAP1
rs4277405 17 63471557 ACE ACE
rs12151021 19 1050875 ABCA7 ABCA7
rs6014724 20 56423488 CASS4 CASS4
rs2830489 21 26775872 ADAMTS1 ADAMTS1"""
NEW = """rs141749679 1 109345810 SORT1
rs72777026 2 9558882 ADAM17
rs17020490 2 37304796 PRKD3
rs143080277 2 105749599 NCK2
rs139643391 2 202878716 WDR12
rs16824536 3 155069722 MME
rs61762319 3 155084189 MME
rs3822030 4 993555 IDUA
rs2245466 4 40197226 RHOH
rs112403360 5 14724304 ANKH
rs62374257 5 86927378 COX7C
rs871269 5 151052827 TNIP1
rs113706587 5 180201150 RASGEF1C
rs785129 6 114291731 HS3ST5
rs6943429 7 7817263 UMAD1
rs10952097 7 8204382 ICA1
rs13237518 7 12229967 TMEM106B
rs1160871 7 28129126 JAZF1
rs76928645 7 54873635 SEC61G
rs1065712 8 11844613 CTSB
rs34173062 8 144103704 SHARPIN
rs1800978 9 104903697 ABCA1
rs7068231 10 60025170 ANK3
rs6586028 10 80494228 TSPAN14
rs6584063 10 96266650 BLNK
rs7908662 10 122413396 PLEKHA1
rs6489896 12 113281983 TPCN1
rs7157106 14 105761758 IGH
rs10131280 14 106665591 IGH
rs3848143 15 64131307 SNX1
rs12592898 15 78936857 CTSH
rs1140239 16 30010081 DOC2A
rs450674 16 79574511 MAF
rs16941239 16 86420604 FOXF1
rs56407236 16 90103687 PRDM7
rs35048651 17 1728046 WDR81
rs2242595 17 18156140 MYO15A
rs5848 17 44352876 GRN
rs149080927 19 1854254 KLF16
rs9304690 19 49950060 SIGLEC11
rs587709 19 54267597 LILRB2
rs1358782 20 413334 RBCK1
rs6742 20 63743088 SLC2A4RG
rs2154481 21 26101558 APP"""
rows = [dict(rsid=a, chr=int(b), pos=int(c), table_gene=d, name=e, table="Table 1 (known)") for a, b, c, d, e in (l.split() for l in KNOWN.splitlines())]
rows += [dict(rsid=a, chr=int(b), pos=int(c), table_gene=d, name=d, table="Table 2 (new)") for a, b, c, d in (l.split() for l in NEW.splitlines())]
B = pd.DataFrame(rows); print(f"Bellenguez 항목 {len(B)}개 (표 1 {int((B.table == 'Table 1 (known)').sum())}, 표 2 {int((B.table == 'Table 2 (new)').sum())})")

want = set(B.rsid); hit = []
with gzip.open(SUMSTATS, "rt") as f:
    for ch in pd.read_csv(f, sep="\t", chunksize=1_000_000, usecols=["variant_id", "chromosome", "base_pair_location"], dtype=str):
        hit.append(ch[ch.variant_id.isin(want)])
H = pd.concat(hit).drop_duplicates("variant_id").rename(columns={"variant_id": "rsid"})
B = B.merge(H, on="rsid", how="left")
B["pos_check"] = np.where(B.base_pair_location.isna(), "rsID not in stage I sumstats",
                          np.where((B.chromosome.astype(str) == B.chr.astype(str)) & (B.base_pair_location.astype(float) == B.pos), "match", "MISMATCH"))
print(B.pos_check.value_counts().to_string())
if (B.pos_check == "MISMATCH").any(): print(B[B.pos_check == "MISMATCH"].to_string())

R = pd.read_csv(E1E/"results"/"e13_loci_s3"/"loci75_table_S3.csv")[["locus", "set", "rsid", "chr", "pos", "nearest_gene_TSS"]]
R["chr"] = R.chr.astype(int)
assign = []
for _, b in B.iterrows():
    rr = R[R.chr == b.chr]
    if len(rr) == 0: assign.append((None, np.nan)); continue
    d = (rr.pos - b.pos).abs(); k = d.idxmin()
    assign.append((rr.at[k, "locus"], float(d[k])) if d[k] <= 1_000_000 else (None, float(d[k])))
B["assigned_locus"] = [a for a, _ in assign]; B["dist_to_index_bp"] = [d for _, d in assign]
B.to_csv(OUT/"h00_bellenguez_entries.csv", index=False)
out = []
for _, r in R.iterrows():
    bb = B[B.assigned_locus == r.locus].sort_values("dist_to_index_bp")
    names = list(dict.fromkeys(bb.name)) if len(bb) else []
    out.append(dict(locus=r.locus, set=r.set, index_rsid=r.rsid, chr=r.chr, pos=r.pos, nearest_gene_S1=r.nearest_gene_TSS,
                    locus_name=" / ".join(names) if names else r.nearest_gene_TSS,
                    name_source="Bellenguez 2022" if names else "nearest protein-coding gene (not in Bellenguez Tables 1–2)",
                    bellenguez_entries=";".join(f"{x.rsid}:{x.name}:{int(x.dist_to_index_bp/1000)}kb" for x in bb.itertuples()),
                    nearest_entry_kb=float(bb.dist_to_index_bp.min() / 1000) if len(bb) else np.nan,
                    any_entry_outside_window=bool((bb.dist_to_index_bp > 250_000).any()) if len(bb) else False))
O = pd.DataFrame(out); O.to_csv(OUT/"h00_locus_names.csv", index=False)
print(f"\n영역 {len(O)}개: Bellenguez 이름 {int((O.name_source == 'Bellenguez 2022').sum())}, 가장 가까운 유전자로 대신 {int((O.name_source != 'Bellenguez 2022').sum())}")
print("배정되지 않은 Bellenguez 항목:", ", ".join(f"{x.rsid}({x.name})" for x in B[B.assigned_locus.isna()].itertuples()))
for r in O.itertuples(): print(f"  {r.locus:20s} {r.index_rsid:12s} S1 {str(r.nearest_gene_S1):10s} → {r.locus_name:28s} {r.bellenguez_entries}" + (" [창 밖 항목]" if r.any_entry_outside_window else "") + ("" if r.name_source == "Bellenguez 2022" else " [표에 없음]"))
