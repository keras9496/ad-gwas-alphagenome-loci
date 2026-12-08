"""Direction profiles within signals. Reference variant = highest-PIP candidate of the signal; target gene =
its most affected gene; for each other candidate the Spearman correlation of its risk-allele-oriented
371-track profile with that of the reference; signal value = PIP-weighted mean; statistic = mean over
signals; null = candidates replaced by distance-matched random SNVs of the locus.
Reads:  <data>/exp1e/signed/, work/*annot.parquet, work/ld/; exp1h/results/h01_candidates.csv, h01_signals.csv,
        h01_loci.csv
Writes: results/k02_direction.txt, k02_signals.csv, k02_members.csv, k02_numbers.json
Run:    python k02_direction_signal.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent
H1 = ROOT/"exp1h"/"results"; W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e/signed")
SEED = 20261116; NPERM = 1000; LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)

V = pd.read_parquet(X/"variants.parquet")
K = ["atlas_variant", "variant_id", "locus", "pos", "chi2", "ref", "alt", "effect_allele", "beta"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]]).drop_duplicates("atlas_variant")
V = V.merge(A.drop(columns=["locus"]), on="atlas_variant")
V["s"] = np.where(V.effect_allele == V.alt, np.sign(V.beta), np.where(V.effect_allele == V.ref, -np.sign(V.beta), np.nan))
n0 = len(V); V = V[V.s.notna() & (V.s != 0)]; P(f"부호 있는 예측의 변이 {n0:,}; 위험 방향을 정할 수 없어 뺀 것 {n0 - len(V)}")
Z = [np.load(f, allow_pickle=True) for f in sorted(X.glob("part_*.npz"))]
Q = np.vstack([z["Q"] for z in Z]).astype(np.float32); vv = np.concatenate([z["variant"] for z in Z]); gg = np.concatenate([z["gene"] for z in Z])
T0 = pd.DataFrame({"v": vv, "g": gg, "row": np.arange(len(vv))}).drop_duplicates(["v", "g"], keep="first")
KEY = dict(zip(zip(T0.v, T0.g), T0.row)); BYV = {v: (d.g.to_numpy(), d.row.to_numpy()) for v, d in T0.groupby("v", sort=False)}
SV = V.set_index("atlas_variant").s.to_dict(); POS = V.set_index("atlas_variant").pos.to_dict()
def prof(v, g, orient=True):
    i = KEY.get((v, g)); return None if (i is None or v not in SV) else Q[i] * (SV[v] if orient else 1.0)
def top_gene(v):
    if v not in BYV: return None
    genes, rows = BYV[v]; return genes[np.argmax(np.abs(Q[rows]).max(1))]
rho = lambda a, b: stats.spearmanr(a, b).statistic
def sc(a, b):
    m = (np.abs(a) >= .5) & (np.abs(b) >= .5); return np.mean(np.sign(a[m]) == np.sign(b[m])) if m.sum() >= 5 else np.nan
LDC = {}
def r2(lc, a, b):
    if lc not in LDC: z = np.load(W/"ld"/f"{lc}.npz", allow_pickle=True); LDC[lc] = (pd.Index(z["variant"].astype(str)), z["R"].astype(np.float32))
    ix, R_ = LDC[lc]; i, j = ix.get_indexer([a, b]); return float(R_[i, j] ** 2) if i >= 0 and j >= 0 else np.nan

P("\n=== 구현 점검: 좌위 단위, 선도 기준, 모든 신뢰 집합 구성원, 단순 평균 ===")
pub = []
for lc, g_ in V.groupby("locus"):
    L = g_[g_.role.str.contains("lead")]
    if L.empty: continue
    lv = L.atlas_variant.iat[0]; tg = top_gene(lv)
    if tg is None: continue
    pl = prof(lv, tg)
    for r in g_[~g_.role.str.contains("lead") & (g_.role != "random;") & g_.role.str.contains("cs")].itertuples():
        p_ = prof(r.atlas_variant, tg)
        if p_ is not None: pub.append((lc, rho(pl, p_)))
PB = pd.DataFrame(pub, columns=["locus", "rho"]); pub_obs = float(np.nanmean([x.rho.mean() for _, x in PB.groupby("locus")]))
P(f"  좌위 {PB.locus.nunique()}, SNP {len(PB):,}, 평균 {pub_obs:+.4f} (e11 출력: 좌위 54, SNP 2,536, +0.0010; 귀무 +0.0058, 단측 P 0.62)")
assert PB.locus.nunique() == 54 and len(PB) == 2536 and abs(pub_obs - 0.0010) < 5e-5, (PB.locus.nunique(), len(PB), pub_obs)
P("  통과."); J["published_check"] = dict(n_loci=int(PB.locus.nunique()), n_snp=int(len(PB)), mean=pub_obs)

CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal"); NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name
rng = np.random.default_rng(SEED)
RND = {lc: g_[g_.role == "random;"] for lc, g_ in V.groupby("locus")}
REC = {}; RECL = {}; mem_rows = []; skip = []; differ = []
def build(sig, cc, r, rsid, G, gdef, refdef):
    lc = cc.locus.iat[0]
    if G is None or G != G: skip.append((sig, gdef, refdef, "기준 변이에 예측 유전자가 없음")); return None
    pl = prof(r, G)
    if pl is None: skip.append((sig, gdef, refdef, "기준 변이에 그 유전자의 예측이 없음")); return None
    rnd = RND[lc]; rnd = rnd[[(v, G) in KEY for v in rnd.atlas_variant]]
    if len(rnd) < 3: skip.append((sig, gdef, refdef, f"그 유전자의 예측이 있는 무작위 변이 {len(rnd)}개")); return None
    rd = np.abs(rnd.pos.to_numpy() - POS[r]); pr = [prof(v, G) for v in rnd.atlas_variant]
    pool_rho = np.array([rho(pl, p_) for p_ in pr]); pool_sc = np.array([sc(pl, p_) for p_ in pr])
    rows = []
    for m in cc[cc.atlas_variant != r].itertuples():
        p_ = prof(m.atlas_variant, G)
        if p_ is None: continue
        d = abs(POS[m.atlas_variant] - POS[r]); ok = (rd >= .5 * d) & (rd <= 2 * d); n_in = int(ok.sum())
        if n_in < 3: ok = np.isin(np.arange(len(rd)), np.argsort(np.abs(rd - d))[:max(3, min(10, len(rd)))])
        cand = np.where(ok)[0]
        rows.append(dict(signal=sig, locus=lc, ref_def=refdef, gene_def=gdef, gene=G, rep=r, variant=m.atlas_variant, rsid=m.variant_id, pip=m.pip, dist=d, r2=r2(lc, r, m.atlas_variant),
                         rho=rho(pl, p_), sc=sc(pl, p_), n_in=n_in, n_pool=len(cand), pool_dist_median=float(np.median(rd[cand])), draws=rng.choice(cand, NPERM)))
    if not rows: skip.append((sig, gdef, refdef, "그 유전자의 예측이 있는 다른 구성원이 없음")); return None
    M = pd.DataFrame(rows); mem_rows.append(M.drop(columns=["draws"]))
    return dict(locus=lc, gene=G, rep=r, rep_rsid=rsid, pip=M.pip.to_numpy(float), rho=M.rho.to_numpy(float), sc=M.sc.to_numpy(float), r2=M.r2.to_numpy(float), n_in=M.n_in.to_numpy(int),
                dist=M.dist.to_numpy(float), pool_dist=M.pool_dist_median.to_numpy(float), draws=np.vstack(M.draws.to_numpy()), pool_rho=pool_rho, pool_sc=pool_sc, n_members=len(M), n_cs=len(cc))
for sig, cc in CA.groupby("signal", sort=True):
    if len(cc) < 2: continue
    top = cc.sort_values(["pip", "atlas_variant"], ascending=[False, True]).iloc[0]; r = top.atlas_variant
    rr = cc[cc.is_rep]; assert len(rr) == 1, sig; rl = rr.atlas_variant.iat[0]
    for gdef, G in [("any", top_gene(r)), ("pc", top.pred_gene)]:
        rec = build(sig, cc, r, top.variant_id, G, gdef, "pipmax")
        if rec is not None: REC[(sig, gdef)] = rec
    if rl == r:
        if (sig, "any") in REC: RECL[(sig, "any")] = REC[(sig, "any")]
    else:
        differ.append(sig); rec = build(sig, cc, rl, rr.variant_id.iat[0], top_gene(rl), "any", "lead_first")
        if rec is not None: RECL[(sig, "any")] = rec
MEM = pd.concat(mem_rows, ignore_index=True); MEM.to_csv(OUT/"k02_members.csv", index=False)
S64 = [s for s, d in CA.groupby("signal") if len(d) >= 2]; S56 = [s for s in S64 if SG.neff[s] >= 2]
P(f"\n신호 95개 가운데 구성원이 둘 이상인 신호 {len(S64)}, n_eff ≥ 2 신호 {len(S56)}")
P(f"  기준 변이(PIP 최대)가 exp1h의 대표 변이(선도가 후보이면 선도)와 다른 신호 {len(differ)}개: " + ", ".join(f"{NM.get(SG.locus[s], s)} {s.split('|')[1]}{'' if s in S56 else ' (n_eff < 2)'}" for s in differ))
for gdef in ["any", "pc"]:
    P(f"  표적 유전자 정의 {gdef}: 계산할 수 있는 신호 {sum((s, gdef) in REC for s in S64)}/{len(S64)} (n_eff ≥ 2 가운데 {sum((s, gdef) in REC for s in S56)}/{len(S56)}); 빠진 것: " + ("; ".join(f"{NM.get(SG.locus[s], s)}|{s.split('|')[1]} {why}" for s, gd, rf, why in skip if gd == gdef and rf == "pipmax") or "없음"))
J["n_signals"] = dict(ge2=len(S64), neff2=len(S56), computable_any=sum((s, "any") in REC for s in S56), computable_pc=sum((s, "pc") in REC for s in S56), ref_differs=differ, skipped=[dict(signal=s, gene_def=gd, ref_def=rf, why=why) for s, gd, rf, why in skip])

def wmean(w, x):
    ok = ~np.isnan(x); return (w[ok] * x[ok]).sum() / w[ok].sum() if ok.any() else np.nan
def evaluate(sigs, gdef="any", weight="pip", metric="rho", filt=None, unit="signal", recs=None):
    out = []
    for s in sigs:
        rec = (REC if recs is None else recs).get((s, gdef))
        if rec is None: continue
        m = ~np.isnan(rec[metric])
        if filt is not None: m &= filt(rec)
        if not m.any(): continue
        w = rec["pip"][m] if weight == "pip" else np.ones(int(m.sum())); x = rec[metric][m]
        xs = rec["pool_" + metric][rec["draws"][m]]
        okx = ~np.isnan(xs); num = np.where(okx, w[:, None] * xs, 0.0).sum(0); den = (w[:, None] * okx).sum(0)
        out.append(dict(signal=s, locus=rec["locus"], Ts=wmean(w, x), null=np.where(den > 0, num / np.where(den > 0, den, 1), np.nan), n=int(m.sum())))
    if not out: return None
    R = pd.DataFrame([{k: v for k, v in o.items() if k != "null"} for o in out]); NUL = np.vstack([o["null"] for o in out]); ts = R["Ts"].to_numpy()
    if unit == "locus":
        grp = R.groupby("locus").indices; Tv = np.array([ts[ix].mean() for ix in grp.values()]); Nv = np.vstack([np.nanmean(NUL[ix], 0) for ix in grp.values()])
    else: Tv, Nv = ts, NUL
    T = float(np.nanmean(Tv)); nb = np.nanmean(Nv, 0)
    R["null_mean"] = np.nanmean(NUL, 1); R["null95"] = np.nanquantile(NUL, .95, axis=1); R["p"] = [(1 + np.nansum(NUL[i] >= ts[i])) / (NPERM + 1) for i in range(len(R))]
    return dict(T=T, null_mean=float(nb.mean()), null95=float(np.quantile(nb, .95)), p=float((1 + (nb >= T).sum()) / (len(nb) + 1)), n_units=int(len(Tv)), n_signals=int(len(R)), n_members=int(R.n.sum()), table=R)
def show(tag, res, key):
    if res is None: P(f"  {tag:46s} 계산할 수 있는 신호 없음"); J[key] = None; return
    P(f"  {tag:46s} 단위 {res['n_units']:2d} (신호 {res['n_signals']:2d}, 구성원 {res['n_members']:4d}) | 평균 {res['T']:+.4f} vs 귀무 {res['null_mean']:+.4f} (95% {res['null95']:+.4f}) | 단측 P {res['p']:.4f}")
    J[key] = {k: v for k, v in res.items() if k != "table"}

P("\n=== D 주 검정: n_eff ≥ 2 신호, PIP 가중, 표적 유전자 = 기준 변이의 최대 효과 유전자(종류 무관), 단측 α 0.05 ===")
main = evaluate(S56); show("주 검정", main, "main")
P(f"  → {'P < 0.05: 한 신호의 후보들이 거리 맞춤 변이보다 방향 프로파일을 더 공유한다' if main['p'] < 0.05 else 'P ≥ 0.05: 검출되지 않았다'}")
P("\n=== 민감도 (모두 보고, 하나의 결과로 결론을 바꾸지 않는다) ===")
show("1 단순 평균(무게 없음)", evaluate(S56, weight="uniform"), "s1_unweighted")
show("2 구성원이 둘 이상인 신호 전체", evaluate(S64), "s2_all64")
show("3 표적 유전자 = 단백질 암호화 예측 유전자", evaluate(S56, gdef="pc"), "s3_pc_gene")
show("4 지표 = 부호 일치율", evaluate(S56, metric="sc"), "s4_sign_concordance")
show("5 기준 변이와 r² ≥ 0.8인 구성원만", evaluate(S56, filt=lambda r: np.nan_to_num(r["r2"], nan=-1) >= .8), "s5_r2_08")
show("6 L006·L028 제외", evaluate([s for s in S56 if SG.locus[s] not in LDFLAG]), "s6_noflag")
show("7 좌위 단위(좌위 안 신호를 먼저 평균)", evaluate(S56, unit="locus"), "s7_locus")
show("8 거리 비 0.5–2 안에 무작위 변이 3개 이상", evaluate(S56, filt=lambda r: r["n_in"] >= 3), "s8_matched")
show("9 기준 변이 = 선도가 후보이면 선도", evaluate(S56, recs=RECL), "s9_lead_first")
P("  (참고) 단순 평균 + 구성원 둘 이상 전체:"); show("  1+2", evaluate(S64, weight="uniform"), "s12_unweighted_all64")

P("\n=== 기술 ===")
R = main["table"].copy(); R["locus_name"] = R.locus.map(NM); R["cs"] = R.signal.str.split("|").str[1]
R["gene"] = [REC[(s, "any")]["gene"] for s in R.signal]; R["rep"] = [REC[(s, "any")]["rep"] for s in R.signal]; R["n_cs"] = [REC[(s, "any")]["n_cs"] for s in R.signal]
R["neff"] = R.signal.map(SG.neff); R["cls"] = R.signal.map(SG.cls); R["rep_rsid"] = [REC[(s, "any")]["rep_rsid"] for s in R.signal]
pc = evaluate(S56, gdef="pc")["table"].set_index("signal"); R["Ts_pc_gene"] = R.signal.map(pc["Ts"]); R["gene_pc"] = [REC[(s, "pc")]["gene"] if (s, "pc") in REC else None for s in R.signal]
un = evaluate(S56, weight="uniform")["table"].set_index("signal"); R["Ts_unweighted"] = R.signal.map(un["Ts"])
R.to_csv(OUT/"k02_signals.csv", index=False)
k = int((R.p < 0.05).sum()); kb = int((R.p > 0.95).sum())
P(f"  신호별 귀무 대비 P < 0.05인 신호 {k}/{len(R)} (우연 기대 {0.05 * len(R):.1f}; 정확 이항 단측 P {stats.binomtest(k, len(R), 0.05, alternative='greater').pvalue:.3f}); P > 0.95인 신호 {kb}")
for r in R[R.p < 0.05].sort_values("p").itertuples(): P(f"    {r.locus_name:16s} {r.cs} {r.rep_rsid:12s} 표적 {r.gene:18s} T_s {r.Ts:+.3f} (귀무 {r.null_mean:+.3f}, 95% {r.null95:+.3f}) P {r.p:.3f} | 구성원 {r.n}")
P(f"  신호별 T_s: 중앙 {R.Ts.median():+.3f}, 사분위 {R.Ts.quantile(.25):+.3f} ~ {R.Ts.quantile(.75):+.3f}; T_s > 0인 신호 {int((R.Ts > 0).sum())}/{len(R)}; 표적 유전자가 단백질 암호화 예측 유전자와 같은 신호 {int((R.gene == R.gene_pc).sum())}/{len(R)}")
mm = MEM[(MEM.gene_def == "any") & (MEM.ref_def == "pipmax") & MEM.signal.isin(S56)]
P(f"  구성원 {len(mm):,}개: 기준 변이까지 거리 중앙 {mm.dist.median():,.0f} bp; 귀무 후보 변이의 거리 중앙(구성원별 중앙의 중앙) {mm.pool_dist_median.median():,.0f} bp; 거리 비 0.5–2 안에 무작위 변이가 3개 이상인 구성원 {np.mean(mm.n_in >= 3):.1%}; r² ≥ 0.8 {np.mean(mm.r2 >= .8):.1%}")
J["descriptive"] = dict(n_sig_p05=k, n_sig_p95=kb, n_sig=int(len(R)), median_Ts=float(R.Ts.median()), n_Ts_pos=int((R.Ts > 0).sum()), member_dist_median=float(mm.dist.median()), pool_dist_median=float(mm.pool_dist_median.median()),
                        frac_matched=float(np.mean(mm.n_in >= 3)), frac_r2_08=float(np.mean(mm.r2 >= .8)), n_same_gene_pc=int((R.gene == R.gene_pc).sum()))
P("  좌위 단위 값(독립 신호를 합친 값)은 e11의 출력에 있다")
(OUT/"k02_direction.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"k02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
