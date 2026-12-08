"""Nearest gene against top-ranked gene by distance between the variant and the TSS of the eQTL gene
(< 10 kb, 10-100 kb, >= 100 kb, and a median split), for brain cell-type signal-gene pairs and for GTEx.
Reads:  exp1j/results/j02_unit_hits.csv, j01_pairs.csv; exp1i/results/i01_pairs_gtex.csv;
        <data>/ref/gencode.v46.annotation.gtf.gz
Writes: results/k04_tss.txt, k04_units.csv, k04_gtex_signals.csv, k04_gtex_pairs.csv, k04_numbers.json
Run:    python k04_tss_strata.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, gzip, re
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent
I1 = ROOT/"exp1i"/"results"; J1 = ROOT/"exp1j"/"results"
CUTS = [10_000, 100_000]; BIN = ["< 10 kb", "10–100 kb", "≥ 100 kb"]
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def fp(p): return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"
def mcnemar(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool); b1 = int((a & ~b).sum()); c1 = int((~a & b).sum())
    return (stats.binomtest(min(b1, c1), b1 + c1, 0.5).pvalue if b1 + c1 > 0 else 1.0), b1, c1

BYID, BYNAME = {}, {}
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if "\tgene\t" not in line: continue
        a = line.split("\t", 9)
        if a[2] != "gene": continue
        nm = re.search(r'gene_name "([^"]+)"', a[8]).group(1); gt = re.search(r'gene_type "([^"]+)"', a[8]).group(1); gid = re.search(r'gene_id "([^".]+)', a[8]).group(1)
        rec = dict(chrom=a[0], tss=int(a[3]) if a[6] == "+" else int(a[4]), strand=a[6], name=nm, gid=gid, gtype=gt)
        BYID[gid] = rec
        if nm not in BYNAME or (gt == "protein_coding" and BYNAME[nm]["gtype"] != "protein_coding"): BYNAME[nm] = rec
P(f"GENCODE v46 유전자 기록 {len(BYID):,}개")
def tss_of(chrom, gid=None, name=None):
    for rec in (BYID.get(str(gid).split(".")[0]) if isinstance(gid, str) else None, BYNAME.get(name)):
        if rec is not None and rec["chrom"] == chrom: return rec["tss"], rec["gtype"]
    return np.nan, None
def vpos(v): return v.split(":")[0], int(v.split(":")[1])
def binof(d): return BIN[int(np.searchsorted(CUTS, d, side="right"))]
def table(T, tag, key, dcol="d", with_tss=True):
    out = {}
    med = float(T[dcol].median()); T = T.assign(bin=[binof(x) for x in T[dcol]], half=np.where(T[dcol] < med, "중앙값 미만", "중앙값 이상"))
    P(f"  [{tag}] 단위 {len(T)}: 예측 {int(T.hit_pred.sum())}, 가까운(본체) {int(T.hit_body.sum())}" + (f", (TSS) {int(T.hit_tss.sum())}" if with_tss else "") + f" | 거리 중앙 {med / 1000:.1f} kb, 사분위 {T[dcol].quantile(.25) / 1000:.1f}–{T[dcol].quantile(.75) / 1000:.1f} kb, 최대 {T[dcol].max() / 1000:.0f} kb")
    for col, names in [("bin", BIN), ("half", ["중앙값 미만", "중앙값 이상"])]:
        for b in names:
            x = T[T[col] == b]; p, b1, c1 = mcnemar(x.hit_pred, x.hit_body)
            out[b] = dict(n=int(len(x)), pred=int(x.hit_pred.sum()), body=int(x.hit_body.sum()), tss=int(x.hit_tss.sum()) if with_tss else None, both=int((x.hit_pred & x.hit_body).sum()), neither=int((~x.hit_pred & ~x.hit_body).sum()), pred_only=b1, body_only=c1, p_mcnemar=float(p))
            P(f"    {b:10s} n {len(x):2d} | 예측 {int(x.hit_pred.sum()):2d}, 가까운(본체) {int(x.hit_body.sum()):2d}" + (f", (TSS) {int(x.hit_tss.sum()):2d}" if with_tss else "") + f" | 예측만 {b1}, 가까운 유전자만 {c1}, 둘 다 {int((x.hit_pred & x.hit_body).sum())}, 둘 다 아님 {int((~x.hit_pred & ~x.hit_body).sum())} | McNemar P {fp(p)}")
    out["median_kb"] = med / 1000; J[key] = out; return T

UH = pd.read_csv(J1/"j02_unit_hits.csv"); PR = pd.read_csv(J1/"j01_pairs.csv")
eid = PR.drop_duplicates(["signal", "egene"]).set_index(["signal", "egene"]).target_ensembl_id
UH["ensembl"] = [eid.get((s, e)) for s, e in zip(UH.signal, UH.egene)]
d_, gt_ = [], []
for r in UH.itertuples():
    ch, ps = vpos(r.rep); t, gt = tss_of(ch, r.ensembl, r.egene); d_.append(abs(ps - t) if t == t else np.nan); gt_.append(gt)
UH["d"] = d_; UH["egene_type"] = gt_
for c in ["has_pred", "hit_pred", "hit_body", "hit_tss", "pass_max"]: UH[c] = UH[c].astype(bool)
miss = UH[UH.d.isna()]; P(f"뇌 세포형 단위 {len(UH)}개: TSS를 찾지 못한 것 {len(miss)}" + (": " + ", ".join(f"{r.locus_name}/{r.egene}" for r in miss.itertuples()) if len(miss) else ""))
UH = UH[UH.d.notna()].copy(); UH["bin"] = [binof(x) for x in UH.d]; UH.to_csv(OUT/"k04_units.csv", index=False)
U39 = UH[UH.has_pred]
P("\n=== 구현 점검 ===")
assert len(U39) == 39 and int(U39.hit_pred.sum()) == 10 and int(U39.hit_body.sum()) == 24, (len(U39), int(U39.hit_pred.sum()), int(U39.hit_body.sum()))
u18 = U39[U39.pass_max]; assert len(u18) == 18 and int(u18.hit_pred.sum()) == 9 and int(u18.hit_body.sum()) == 14, (len(u18), int(u18.hit_pred.sum()), int(u18.hit_body.sum()))
P("  뇌 세포형: 39개 중 예측 10 대 가까운 유전자 24, 통과 18개 중 9 대 14. 기존 값과 같다.")
P("\n=== T. 뇌 세포형 eQTL: 고유 (신호, eGene) 단위 ===")
table(U39, "주: 예측이 있는 단위", "brain_39")
table(U39[U39.pass_max], "기준 통과 단위", "brain_pass18")
nop = UH[~UH.has_pred]
P(f"  eGene이 예측 유전자 목록에 없는 단위 {len(nop)}개: " + "; ".join(f"{r.locus_name}/{r.egene} d {r.d / 1000:.0f} kb ({r.bin}), 가까운 유전자 {'적중' if r.hit_body else '아님'}" for r in nop.itertuples()))
table(UH.assign(hit_pred=UH.hit_pred & UH.has_pred), "병기: 예측이 없는 단위를 예측 실패로 넣음", "brain_42")
J["brain_no_pred"] = [dict(locus_name=r.locus_name, egene=r.egene, d_kb=r.d / 1000, bin=r.bin, hit_body=bool(r.hit_body)) for r in nop.itertuples()]
P("  단위별: " + "; ".join(f"{r.locus_name}/{r.egene} {r.d / 1000:.0f} kb{'*' if r.pass_max else ''} 예측{'○' if r.hit_pred else '×'} 가까운{'○' if r.hit_body else '×'}" for r in U39.sort_values('d').itertuples()))

GX = pd.read_csv(I1/"i01_pairs_gtex.csv"); GX = GX[GX.tissue_set == "전 조직"].sort_values("pip", ascending=False).drop_duplicates("signal").reset_index(drop=True)
for c in ["hit_pred", "hit_body", "hit_tss"]: GX[c] = GX[c].astype(bool)
assert len(GX) == 61 and int(GX.hit_pred.sum()) == 27 and int(GX.hit_body.sum()) == 43, (len(GX), int(GX.hit_pred.sum()), int(GX.hit_body.sum()))
P("\n  GTEx: 61개 신호 중 예측 27 대 가까운 유전자 43. 기존 값과 같다.")
prow, dmin, nfound = [], [], 0
for r in GX.itertuples():
    ch, ps = vpos(r.atlas_variant); ds = []
    for ge in [x.strip() for x in str(r.egenes).split(";") if x.strip()]:
        t, gt = tss_of(ch, None, ge)
        if t != t: prow.append(dict(signal=r.signal, atlas_variant=r.atlas_variant, egene=ge, d=np.nan)); continue
        d = abs(ps - t); ds.append(d); prow.append(dict(signal=r.signal, atlas_variant=r.atlas_variant, egene=ge, d=d, is_pred=bool(r.pred_gene == ge), is_body=bool(r.near_body == ge), is_tss=bool(r.near_tss == ge)))
    dmin.append(min(ds) if ds else np.nan)
GX["d_min"] = dmin; GP = pd.DataFrame(prow)
P(f"  GTEx (후보, eGene) 쌍 {len(GP)}개(신호 {GP.signal.nunique()}); TSS를 찾지 못한 쌍 {int(GP.d.isna().sum())}; 신호당 eGene 수 중앙 {GP.groupby('signal').size().median():.0f}")
GP = GP[GP.d.notna()].copy(); GP["bin"] = [binof(x) for x in GP.d]
for c in ["is_pred", "is_body", "is_tss"]: GP[c] = GP[c].astype(bool)
GP.to_csv(OUT/"k04_gtex_pairs.csv", index=False)
P("\n=== T. GTEx(전 조직): 신호 단위, 가장 가까운 eGene TSS까지의 거리 d_min ===")
GS = table(GX[GX.d_min.notna()], "신호당 하나", "gtex_61", dcol="d_min"); GS.to_csv(OUT/"k04_gtex_signals.csv", index=False)
P("\n=== T. GTEx(전 조직): (후보, eGene) 쌍 단위(기술, 검정 없음) ===")
med = float(GP.d.median()); GP["half"] = np.where(GP.d < med, "중앙값 미만", "중앙값 이상"); out = {}
P(f"  쌍 {len(GP)}개: eGene이 예측 유전자 {int(GP.is_pred.sum())}, 가까운 유전자(본체) {int(GP.is_body.sum())}, (TSS) {int(GP.is_tss.sum())} | 거리 중앙 {med / 1000:.1f} kb")
for col, names in [("bin", BIN), ("half", ["중앙값 미만", "중앙값 이상"])]:
    for b in names:
        x = GP[GP[col] == b]; out[b] = dict(n_pairs=int(len(x)), n_signals=int(x.signal.nunique()), pred=int(x.is_pred.sum()), body=int(x.is_body.sum()), tss=int(x.is_tss.sum()))
        P(f"    {b:10s} 쌍 {len(x):3d} (신호 {x.signal.nunique():2d}) | eGene = 예측 유전자 {int(x.is_pred.sum()):2d} ({x.is_pred.mean() if len(x) else float('nan'):.0%}), = 가까운 유전자(본체) {int(x.is_body.sum()):2d} ({x.is_body.mean() if len(x) else float('nan'):.0%}), (TSS) {int(x.is_tss.sum()):2d}")
out["median_kb"] = med / 1000; J["gtex_pairs"] = out
(OUT/"k04_tss.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"k04_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
