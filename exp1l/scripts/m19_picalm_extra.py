"""Further values for the two candidates of the PICALM signal: distance to PICALM and EED by the TSS of the
gene record and by the TSS of the MANE Select transcript, PIP in the larger GWAS, predicted class.
Reads:  results/part2/m16_picalm.json; exp1j/results/j05_signals.csv; <data>/ref/gencode.v46.annotation.gtf.gz
Writes: results/part2/m19_picalm_extra.json, m19_picalm_extra.txt
Run:    python m19_picalm_extra.py
"""
import sys, json, gzip, re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); P2 = RES/"part2"; PIC = json.loads((P2/"m16_picalm.json").read_text(encoding="utf-8")); V = PIC["variants"]; GENES = ("PICALM", "EED")
RN = re.compile(r'gene_name "([^"]+)"'); TN = re.compile(r'transcript_name "([^"]+)"'); TT = re.compile(r'transcript_type "([^"]+)"'); rec, mane, tx = {}, {}, {g: [] for g in GENES}
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        a = line.split("\t", 9)
        if a[0] != "chr11" or a[2] not in ("gene", "transcript"): continue
        g = RN.search(a[8]).group(1)
        if g not in GENES: continue
        s, e, st = int(a[3]), int(a[4]), a[6]
        if a[2] == "gene": rec[g] = dict(start=s, end=e, strand=st, tss=s if st == "+" else e)
        else:
            t = dict(name=TN.search(a[8]).group(1), type=TT.search(a[8]).group(1), start=s, end=e, tss=s if st == "+" else e, mane="MANE_Select" in a[8]); tx[g].append(t)
            if t["mane"]: mane[g] = t
assert set(rec) == set(mane) == set(GENES)
for g in GENES:
    assert rec[g]["tss"] == next(x["tss"] for x in PIC["genes"] if x["name"] == g)
    far = [t for t in tx[g] if t["tss"] == rec[g]["tss"]]
    rec[g]["tss_transcripts"] = [f"{t['name']} ({t['type']})" for t in far]; rec[g]["record_tss_minus_mane_tss"] = int(abs(rec[g]["tss"] - mane[g]["tss"]))
    P(f"{g} ({rec[g]['strand']}): 유전자 기록 {rec[g]['start']:,}–{rec[g]['end']:,}, 기록의 TSS {rec[g]['tss']:,} (전사체 {', '.join(rec[g]['tss_transcripts'])}) | MANE Select {mane[g]['name']} {mane[g]['start']:,}–{mane[g]['end']:,}, TSS {mane[g]['tss']:,}"
      f" | 두 TSS의 차이 {rec[g]['record_tss_minus_mane_tss'] / 1e3:.1f} kb")
OUT = dict(gene_records={g: rec[g] for g in GENES}, mane_select={g: {k: mane[g][k] for k in ("name", "start", "end", "tss")} for g in GENES}, variants={})
for rs, d in V.items():
    pos = d["pos"]; o = dict(pos=pos, predicted_class=d["label"], ad_pip=d["ad_pip"], weight=d["weight"], is_rep=d["is_rep"])
    for g in GENES: o[f"{g}_record_tss_kb"] = abs(rec[g]["tss"] - pos) / 1e3; o[f"{g}_mane_tss_kb"] = abs(mane[g]["tss"] - pos) / 1e3
    o["nearest_by_record_tss"] = min(GENES, key=lambda g: o[f"{g}_record_tss_kb"]); o["nearest_by_mane_tss"] = min(GENES, key=lambda g: o[f"{g}_mane_tss_kb"]); OUT["variants"][rs] = o
    P(f"{rs}: 예측 부류 {o['predicted_class']} | 기록의 TSS까지 PICALM {o['PICALM_record_tss_kb']:.1f} kb, EED {o['EED_record_tss_kb']:.1f} kb (가까운 쪽 {o['nearest_by_record_tss']}) | MANE Select TSS까지 PICALM {o['PICALM_mane_tss_kb']:.1f} kb, EED {o['EED_mane_tss_kb']:.1f} kb (가까운 쪽 {o['nearest_by_mane_tss']})")
allm = [OUT["variants"][rs][f"{g}_mane_tss_kb"] for rs in V for g in GENES]; OUT["mane_tss_kb_range"] = [min(allm), max(allm)]
OUT["mane_tss_gap_kb"] = {rs: abs(OUT["variants"][rs]["PICALM_mane_tss_kb"] - OUT["variants"][rs]["EED_mane_tss_kb"]) for rs in V}
P(f"MANE Select TSS까지의 네 거리 {min(allm):.1f}–{max(allm):.1f} kb; 한 후보에서 두 유전자까지 거리의 차이 " + ", ".join(f"{rs} {v:.1f} kb" for rs, v in OUT["mane_tss_gap_kb"].items()))
J5 = pd.read_csv(J1/"j05_signals.csv"); r = J5[J5.signal == PIC["signal"]].iloc[0]; assert r.rep_rsid == "rs10792832" and r.cs_new_top_rsid == "rs3851179" and int(r.cs_new_size) == 2 and bool(r.cs_new_has_rep)
OUT["larger_gwas"] = dict(rs10792832=float(r.rep_pip_new), rs3851179=float(r.cs_new_top_pip), cs_size=int(r.cs_new_size), cs_neff=float(r.cs_new_neff), r2=float(r.r2_top_rep))
P(f"더 큰 GWAS: 두 변이로 된 신뢰 집합(유효 후보 {r.cs_new_neff:.2f}) | PIP rs10792832 {r.rep_pip_new:.3f}, rs3851179 {r.cs_new_top_pip:.3f} | 두 변이의 r² {r.r2_top_rep:.3f}")
(P2/"m19_picalm_extra.json").write_text(json.dumps(OUT, ensure_ascii=False, indent=1), encoding="utf-8"); P.save(P2/"m19_picalm_extra.txt")
