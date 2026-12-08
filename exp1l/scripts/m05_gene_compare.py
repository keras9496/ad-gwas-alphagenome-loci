"""Nearest gene against top-ranked gene among the same protein-coding candidate genes.
Candidate genes = protein-coding genes with a prediction for the variant; top-ranked = largest absolute
quantile over 371 tracks, ties broken by the mean absolute quantile, then by name. Variant: for GTEx, the
candidate with PIP >= 0.1 and an eQTL that has the largest AD PIP; for brain cell types, the shared candidate
with the largest AD PIP.
Reads:  exp1i/results/i01_pairs_gtex.csv; exp1k/results/k04_gtex_signals.csv, k04_units.csv;
        <data>/exp1e/signed/, ref/gencode.v46.annotation.gtf.gz
Writes: results/part2/m05_gene_compare.txt, m05_sets.csv, m05_units.csv, m05_gtex_signals.csv,
        m05_table1_ranks.csv, m05_numbers.json
Run:    python m05_gene_compare.py
"""
import sys, json, glob, gzip, re
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}; P2 = RES/"part2"; SEED = 20261118; NB = 10000
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 200)
G = []; RN = re.compile(r'gene_name "([^"]+)"'); RT = re.compile(r'gene_type "([^"]+)"'); RI = re.compile(r'gene_id "([^".]+)')
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        a = line.split("\t", 9)
        if a[2] != "gene": continue
        G.append((a[0], int(a[3]), int(a[4]), a[6], RN.search(a[8]).group(1), RI.search(a[8]).group(1), RT.search(a[8]).group(1)))
G = pd.DataFrame(G, columns=["chr", "start", "end", "strand", "name", "gid", "gtype"]); G["tss"] = np.where(G.strand == "+", G.start, G.end)
Gpc = G[G.gtype == "protein_coding"]; PC = set(Gpc.name) | set(Gpc.gid)
IG = pd.read_csv(I1/"i01_pairs_gtex.csv"); KG = pd.read_csv(K1/"k04_gtex_signals.csv"); U = pd.read_csv(K1/"k04_units.csv")
want = set(U.rep) | set(U.top_rep) | set(IG.atlas_variant); rows = {}
for f in sorted(glob.glob("D:/AD_GWAS_Atlas_data/exp1e/signed/part_*.npz")):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(want))
    if keep.any():
        Q = np.abs(z["Q"][keep].astype(np.float32))
        for v, g, q in zip(z["variant"][keep], z["gene"][keep], Q): rows.setdefault(v, []).append((g, float(q.max()), float(q.mean())))
CAND = {}
for v, L in rows.items():
    r = pd.DataFrame(L, columns=["gene", "mx", "mn"]).sort_values("mx").drop_duplicates("gene", keep="last"); r = r[r.gene.isin(PC)].sort_values(["mx", "mn", "gene"], ascending=[False, False, True]).reset_index(drop=True); CAND[v] = r
def top(v): r = CAND[v]; return (None, 0, set()) if r.empty else (r.gene.iat[0], int((r.mx >= r.mx.max()).sum()), set(r.gene[r.mx >= r.mx.max()]))
def rank(v, g): r = CAND[v]; i = np.where(r.gene.to_numpy() == g)[0]; return (int(i[0]) + 1 if len(i) else np.nan), len(r)
def nearest(v, genes, by="body"):
    c, pos = v.split(":")[0], int(v.split(":")[1]); g = Gpc[(Gpc.chr == c) & (Gpc.name.isin(genes) | Gpc.gid.isin(genes))].copy()
    if g.empty: return None
    g["db"] = np.where((g.start <= pos) & (pos <= g.end), 0, np.minimum((g.start - pos).abs(), (g.end - pos).abs())); g["dt"] = (g.tss - pos).abs()
    return g.sort_values(["db", "dt", "name"] if by == "body" else ["dt", "name"]).name.iat[0]
def mc(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool); both, ao, bo, nn = int((a & b).sum()), int((a & ~b).sum()), int((~a & b).sum()), int((~a & ~b).sum())
    return both, ao, bo, nn, (float(stats.binomtest(min(ao, bo), ao + bo, 0.5).pvalue) if ao + bo else 1.0)
def boot(d, a, b, lcol="lc"):
    rng = np.random.default_rng(SEED); loci = d[lcol].unique(); idx = {l: np.where(d[lcol].values == l)[0] for l in loci}; A = d[a].values.astype(float); B = d[b].values.astype(float); out = np.empty(NB)
    for i in range(NB): ii = np.concatenate([idx[l] for l in rng.choice(loci, len(loci))]); out[i] = A[ii].mean() - B[ii].mean()
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))
SETS = []
def show(basis, name, unit, d, a="hit_near", b="hit_top", sens=""):
    if len(d) == 0: return
    both, ao, bo, nn, p = mc(d[a], d[b]); lo, hi = boot(d, a, b)
    r = dict(basis=basis, set=name, sensitivity=sens, unit=unit, n=len(d), n_loci=int(d.lc.nunique()), both=both, nearest_only=ao, top_only=bo, neither=nn, nearest=both + ao, top=both + bo,
             diff_pt=round((d[a].mean() - d[b].mean()) * 100, 1), ci_lo=round(lo * 100, 1), ci_hi=round(hi * 100, 1), mcnemar_p=p)
    SETS.append(r); P(f"  [{basis}] {name + (' | ' + sens if sens else ''):60s} n={r['n']:3d} 좌위 {r['n_loci']:2d} | 가까운 {r['nearest']:2d} 예측 1위 {r['top']:2d} | 둘 다 {both:2d}, 가까운 것만 {ao:2d}, 예측만 {bo:2d}, 둘 다 아님 {nn:2d} | 차이 {r['diff_pt']:5.1f}%p ({r['ci_lo']:.1f} ~ {r['ci_hi']:.1f}) | McNemar {p:.4g}")

gt = {}
for ts, d in IG.groupby("tissue_set"):
    key = "GTEx all tissues" if "전" in ts else "GTEx 13 brain regions"; one = d.sort_values("pip", ascending=False).drop_duplicates("signal").copy(); one["lc"] = one.locus
    T = [top(v) for v in one.atlas_variant]; one["top_gene"] = [t[0] for t in T]; one["n_tied"] = [t[1] for t in T]; one["tied"] = [t[2] for t in T]
    one["eg"] = [[x.strip() for x in str(e).split(";")] for e in one.egenes]; one["eg_in"] = [[g for g in e if g in set(CAND[v].gene)] for e, v in zip(one.eg, one.atlas_variant)]
    one["near_c"] = [nearest(v, set(CAND[v].gene)) for v in one.atlas_variant]; one["near_tss_c"] = [nearest(v, set(CAND[v].gene), "tss") for v in one.atlas_variant]
    assert (one.near_c == one.near_body).all(), "가장 가까운 유전자가 후보군 밖에 있는 신호가 있다"
    one["hit_near"] = [n in e for n, e in zip(one.near_c, one.eg)]; one["hit_top"] = [t in e for t, e in zip(one.top_gene, one.eg)]
    one["hit_top_tie"] = [len(t & set(e)) > 0 for t, e in zip(one.tied, one.eg)]; one["hit_near_tss"] = [n in e for n, e in zip(one.near_tss_c, one.eg)]; one["has_eg_in"] = [len(e) > 0 for e in one.eg_in]
    assert (one.hit_near == one.hit_body).all()
    if key == "GTEx all tissues": one = one.merge(KG[["signal", "bin", "d_min"]], on="signal", how="left")
    gt[key] = one
P("=== GTEx (신호 단위) ===")
for basis in ["s83", "s95"]:
    for key, one in gt.items():
        d = one if basis == "s95" else one[~one.locus.isin(TWO)]
        show(basis, key, "signal", d); show(basis, key, "signal", d, b="hit_top_tie", sens="ties counted as matches"); show(basis, key, "signal", d, a="hit_near_tss", sens="nearest gene by TSS")
        show(basis, key, "signal", d[d.has_eg_in], sens="signals with an eQTL gene among the candidates only")
        show(basis, key, "signal", d[d.neff >= 2], sens="at least two effective candidates"); show(basis, key, "signal", d[d.neff < 2], sens="fewer than two effective candidates")
        if "bin" in d:
            for bn in ["< 10 kb", "10–100 kb", "≥ 100 kb"]: show(basis, f"{key}, {bn}", "signal", d[d.bin == bn])
one = gt["GTEx all tissues"]; ne = sum(len(e) for e in one.eg); ni = sum(len(e) for e in one.eg_in)
P(f"  예측값이 없는 eQTL 유전자: {ne - ni}/{ne} (신호 {int((one.eg.map(len) != one.eg_in.map(len)).sum())}개); eQTL 유전자가 모두 후보군 밖인 신호 {int((~one.has_eg_in).sum())}개: " + ", ".join(f"{r.variant_id}({r.locus.split('_')[0]})" for r in one[~one.has_eg_in].itertuples()))
J["gtex_excl"] = dict(n_egenes=ne, n_without_prediction=ne - ni, n_signals_none=int((~one.has_eg_in).sum()), n_signals_none_83=int((~one[~one.locus.isin(TWO)].has_eg_in).sum()))
P("  동률이 있는 비교 변이: " + "; ".join(f"{r.variant_id} {sorted(r.tied)} → {r.top_gene}" for r in one[one.n_tied > 1].itertuples()))
pd.concat([d.assign(set=k) for k, d in gt.items()]).drop(columns=["tied"]).to_csv(P2/"m05_gtex_signals.csv", index=False)
rr = []
for r in one.itertuples():
    c, pos = r.atlas_variant.split(":")[0], int(r.atlas_variant.split(":")[1])
    for g in r.eg:
        t = Gpc[(Gpc.chr == c) & (Gpc.name == g)].tss
        if len(t): dist = int(abs(t.iat[0] - pos)); rr.append((r.signal, r.locus, g, dist, g == r.near_c, g == r.top_gene))
CG = pd.DataFrame(rr, columns=["signal", "locus", "egene", "d", "is_near", "is_top"]); CG["bin"] = pd.cut(CG.d, [-1, 1e4, 1e5, 1e12], labels=["< 10 kb", "10–100 kb", "≥ 100 kb"])
for basis, d in [("s83", CG[~CG.locus.isin(TWO)]), ("s95", CG)]:
    P(f"  [{basis}] 변이–eQTL 유전자 쌍 {len(d)} (신호 {d.signal.nunique()}): " + "; ".join(f"{b}: 가까운 유전자 {x.is_near.mean():.0%}, 예측 1위 {x.is_top.mean():.0%} (n {len(x)})" for b, x in d.groupby("bin", observed=True)))
    J[f"cand_gene_pairs_{basis}"] = {str(b): dict(n=len(x), nearest=float(x.is_near.mean()), top=float(x.is_top.mean())) for b, x in d.groupby("bin", observed=True)}
allc = IG[IG.tissue_set.str.contains("전")].copy(); allc["top_gene"] = [top(v)[0] for v in allc.atlas_variant]; allc["eg"] = [[x.strip() for x in str(e).split(";")] for e in allc.egenes]
for basis, d in [("s83", allc[~allc.locus.isin(TWO)]), ("s95", allc)]:
    o = dict(n=len(d), top=int(sum(t in e for t, e in zip(d.top_gene, d.eg))), near_body=int(sum(n in e for n, e in zip(d.near_body, d.eg))), near_tss=int(sum(n in e for n, e in zip(d.near_tss, d.eg))))
    J[f"all_candidates_{basis}"] = o; P(f"  [{basis}] PIP 0.1 이상이고 eQTL이 있는 후보 {o['n']}: 예측 1위 {o['top']}, 가까운 유전자(본체) {o['near_body']}, (TSS) {o['near_tss']}")

U["lc"] = U.signal.str.split("|").str[0]; U["two"] = U.lc.isin(TWO)
for pre, col in [("", "rep"), ("t_", "top_rep")]:
    T = [top(v) for v in U[col]]; U[pre + "top_gene"] = [t[0] for t in T]; U[pre + "n_tied"] = [t[1] for t in T]; U[pre + "tied"] = [t[2] for t in T]
    U[pre + "in_cand"] = [g in set(CAND[v].gene) for g, v in zip(U.egene, U[col])]
    U[pre + "near_c"] = [nearest(v, set(CAND[v].gene)) for v in U[col]]; U[pre + "near_tss_c"] = [nearest(v, set(CAND[v].gene), "tss") for v in U[col]]
    rk = [rank(v, g) for v, g in zip(U[col], U.egene)]; U[pre + "rank_pc"] = [r[0] for r in rk]; U[pre + "n_pc"] = [r[1] for r in rk]
    U[pre + "hit_near"] = U[pre + "near_c"] == U.egene; U[pre + "hit_top"] = U[pre + "top_gene"] == U.egene; U[pre + "hit_top_tie"] = [g in t for g, t in zip(U.egene, U[pre + "tied"])]; U[pre + "hit_near_tss"] = U[pre + "near_tss_c"] == U.egene
assert (U.near_c == U.near_body).all() and (U.in_cand == U.has_pred).all() and (U.hit_near == U.hit_body).all()
P("\n=== 뇌 세포형 (신호–유전자 쌍 단위) ===")
P(f"  쌍 {len(U)} (두 영역 {int(U.two.sum())}); eQTL 유전자에 예측이 없어 빠지는 쌍: " + "; ".join(f"{r.locus_name} {r.egene} ({r.celltypes}, 곱 {r.clpp_max:.4f}, TSS {r.d / 1000:.0f} kb)" for r in U[~U.in_cand].itertuples()))
J["brain_excl"] = dict(n_pairs_95=len(U), n_pairs_83=int((~U.two).sum()), n_no_prediction_95=int((~U.in_cand).sum()), n_no_prediction_83=int((~U.in_cand & ~U.two).sum()))
MIC = U.celltypes.str.contains("mic")
for basis in ["s83", "s95"]:
    x = U[U.in_cand & (~U.two if basis == "s83" else True)]; y = x[x.pass_max]
    show(basis, "brain cell-type overlaps", "pair", x); show(basis, "brain cell-type overlaps", "pair", x, b="hit_top_tie", sens="ties counted as matches"); show(basis, "brain cell-type overlaps", "pair", x, a="hit_near_tss", sens="nearest gene by TSS")
    show(basis, "brain cell-type overlaps", "pair", x[x.t_in_cand], a="t_hit_near", b="t_hit_top", sens="variant with the largest product")
    show(basis, "brain cell-type overlaps", "pair", x[~x.locus_name.isin(["MAPT", "WDR12"])], sens="without MAPT and WDR12")
    show(basis, "product >= 0.01", "pair", y); show(basis, "product >= 0.01", "pair", y, b="hit_top_tie", sens="ties counted as matches"); show(basis, "product >= 0.01", "pair", y, a="hit_near_tss", sens="nearest gene by TSS")
    show(basis, "product >= 0.01", "pair", y, a="t_hit_near", b="t_hit_top", sens="variant with the largest product")
    show(basis, "product >= 0.1", "pair", x[x.clpp_max >= 0.1]); show(basis, "product < 0.01", "pair", x[~x.pass_max])
    for bn in ["< 10 kb", "10–100 kb", "≥ 100 kb"]: show(basis, f"brain cell-type overlaps, {bn}", "pair", x[x.bin == bn])
    show(basis, "microglia (either data set)", "pair", x[x.celltypes.str.contains("mic")]); show(basis, "microglia, product >= 0.01", "pair", y[y.pass_celltypes.fillna("").str.contains("mic")])
P("  예측 1위만 맞은 쌍: " + "; ".join(f"{r.locus_name} {r.egene} ({r.celltypes})" for r in U[U.in_cand & U.hit_top & ~U.hit_near].itertuples()))
P("  동률이 있는 비교 변이: " + "; ".join(f"{r.locus_name} {r.rep_rsid} {sorted(r.tied)} → {r.top_gene}" for r in U[U.n_tied > 1].drop_duplicates("rep").itertuples()))
y = U[U.pass_max].sort_values(["celltypes", "clpp_max"], ascending=[True, False])
T1 = y[["locus_name", "egene", "celltypes", "clpp_max", "rep_rsid", "rank_pc", "n_pc", "top_gene", "near_c", "top_rep_rsid", "t_rank_pc", "t_n_pc", "t_top_gene", "t_near_c", "t_n_tied"]]
T1.to_csv(P2/"m05_table1_ranks.csv", index=False); P("\n후보 유전자 가운데 순위(단백질 암호화 후보 가운데; 왼쪽은 대조에 쓴 변이, 오른쪽 t_는 곱이 가장 큰 변이):"); P(T1.round(4).to_string(index=False))
P(f"  곱이 가장 큰 변이에서 1위인 쌍 {int((y.t_rank_pc == 1).sum())}/18, 대조에 쓴 변이에서 {int((y.rank_pc == 1).sum())}/18; 두 변이가 다른 쌍: " + ", ".join(f"{r.locus_name}({r.rep_rsid}/{r.top_rep_rsid})" for r in y[y.rep != y.top_rep].itertuples()))
U.drop(columns=["tied", "t_tied"]).to_csv(P2/"m05_units.csv", index=False)
S = pd.DataFrame(SETS); S.to_csv(P2/"m05_sets.csv", index=False, encoding="utf-8-sig"); J["sets"] = SETS
P.save(P2/"m05_gene_compare.txt"); (P2/"m05_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
