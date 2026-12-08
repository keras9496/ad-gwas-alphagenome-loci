"""Comparison with microglial eQTLs: allele orientation check, predicted class, gene and direction of the
candidates shared with microglial eQTL credible sets (single-nucleus and sorted microglia).
Reads:  results/h01_candidates.csv, h01_fungen_matches.csv, h00_locus_names.csv; exp1e/results/e12_gtex/;
        <data>/exp1e/ct/, exp1e/signed/, work/ld/
Writes: results/h02_shared.csv, h02_clusters.csv, h02_microglia.txt, h02_numbers.json
Run:    python h02_microglia.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, re
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"
E1E = Path(__file__).resolve().parents[2]/"exp1e"
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e")
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
rng = np.random.default_rng(20261108)
CA = pd.read_csv(OUT/"h01_candidates.csv"); FM = pd.read_csv(OUT/"h01_fungen_matches.csv")
NM = pd.read_csv(OUT/"h00_locus_names.csv").set_index("locus").locus_name
src = (E1E/"scripts"/"e07_celltype_tests.py").read_text(encoding="utf-8"); g = {"re": re}; exec(src[src.index("CLASS_RULES = ["):src.index("TR = pd.read_csv")], g)
TR = pd.read_csv(X/"ct"/"tracks_RNA_SEQ.csv"); TR["cls"] = TR.biosample_name.astype(str).map(g["cls"]); MY = (TR.cls == "골수계").to_numpy()
P(f"골수계 트랙 {int(MY.sum())}개: " + ", ".join(TR.biosample_name[MY].astype(str)))
GT = pd.read_csv(E1E/"results"/"e12_gtex"/"gtex_v8_cs_pip0.1_long.csv")
K = ["atlas_variant", "variant_id", "ref", "alt", "effect_allele", "beta", "locus"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]]).drop_duplicates("atlas_variant")
A["s_risk"] = np.where(A.effect_allele == A.alt, np.sign(A.beta), np.where(A.effect_allele == A.ref, -np.sign(A.beta), np.nan))

ge = GT[GT.qtl_type == "eQTL"].groupby(["atlas_variant", "gene_symbol"]).nes.apply(lambda s: np.sign(np.sign(s).sum())).rename("gtex_sign").reset_index()
ge = ge[ge.gtex_sign != 0]
oc = FM.merge(ge, left_on=["atlas_variant", "egene"], right_on=["atlas_variant", "gene_symbol"])
oc = oc[np.sign(oc.effect_alt_ad) != 0]
conc = float((np.sign(oc.effect_alt_ad) == oc.gtex_sign).mean()) if len(oc) else np.nan
up = oc.drop_duplicates(["atlas_variant", "egene"]); conc_u = float((np.sign(up.effect_alt_ad) == up.gtex_sign).mean()) if len(up) else np.nan
P(f"\n=== 0. 방향 기준 점검: FunGen 효과(AD ALT 기준) 대 GTEx NES(ALT) — 행 {len(oc)}개 일치 {conc:.2f}; 고유 변이–유전자 {len(up)}쌍 일치 {conc_u:.2f}")
P("  " + ", ".join(f"{k} {v:.2f} (n {n})" for (k, v), n in zip(oc.groupby('dataset').apply(lambda d: (np.sign(d.effect_alt_ad) == d.gtex_sign).mean()).items(), oc.groupby('dataset').size())))
FLIP = bool(conc < 0.5)
if FLIP: FM["effect_alt_ad"] = -FM.effect_alt_ad; P("  일치율 < 0.5 → FunGen 효과를 REF 기준으로 보고 부호를 뒤집었다.")
else: P("  일치율 ≥ 0.5 → FunGen 효과를 ALT 기준으로 둔다(뒤집지 않음).")
J["orientation"] = dict(n_rows=int(len(oc)), concordance=conc, n_pairs=int(len(up)), concordance_pairs=conc_u, flipped=FLIP)

FC = FM[FM.in_ad_cs].copy()
mic_f = set(FC[(FC.dataset == "Fujita") & (FC.context == "mic")].atlas_variant)
oth_f = set(FC[(FC.dataset == "Fujita") & (FC.context != "mic")].atlas_variant) - mic_f
mic_m = set(FC[FC.dataset == "MiGA"].atlas_variant)
CA["grp_fujita"] = np.where(CA.atlas_variant.isin(mic_f), "M", np.where(CA.atlas_variant.isin(oth_f), "O", ""))
CA["in_miga"] = CA.atlas_variant.isin(mic_m)
CA["myeloid"] = (CA.label == "골수계").astype(float); CA["immune"] = CA.label.isin(["골수계", "혈액·면역 혼합"]).astype(float)
CA["locus_name"] = CA.locus.map(NM)
CA.to_csv(OUT/"h02_shared.csv", index=False)
def desc(mask, tag):
    d = CA[mask]; P(f"  {tag:34s} 후보 {len(d):4d}, 신호 {d.signal.nunique():3d}, 좌위 {d.locus.nunique():3d} | 골수계 몫 {np.average(d.myeloid, weights=d.w) if len(d) else np.nan:.3f}, 골수계∪혈액·면역 {np.average(d.immune, weights=d.w) if len(d) else np.nan:.3f}")
P("\n=== 1. 집단(AD CS 후보, 가중치 = AD 신호 안 w) ===")
desc(CA.grp_fujita == "M", "M: Fujita 미세아교 CS 공유"); desc(CA.grp_fujita == "O", "O: Fujita 다른 5세포형만 공유"); desc(CA.grp_fujita == "", "Fujita CS 미공유")
desc(CA.in_miga, "MiGA 미세아교 CS 공유"); desc(~CA.in_miga, "MiGA 미공유"); desc(CA.index == CA.index, "AD 후보 전체(기준값)")
P("  M 좌위: " + ", ".join(sorted(CA[CA.grp_fujita == 'M'].locus.map(NM).unique())))
P("  MiGA 좌위: " + ", ".join(sorted(CA[CA.in_miga].locus.map(NM).unique())))
J["groups"] = {k: dict(n_cand=int(m.sum()), n_signal=int(CA[m].signal.nunique()), n_locus=int(CA[m].locus.nunique()))
               for k, m in [("fujita_M", CA.grp_fujita == "M"), ("fujita_O", CA.grp_fujita == "O"), ("miga", CA.in_miga)]}

def boot_diff(a_mask, b_mask, col, nb=10000):
    agg = []
    for lc, d in CA.groupby("locus"):
        a, b = d[a_mask.loc[d.index]], d[b_mask.loc[d.index]]
        agg.append(((a.w * a[col]).sum(), a.w.sum(), (b.w * b[col]).sum(), b.w.sum()))
    Ag = np.array(agg); Ag = Ag[(Ag[:, 1] > 0) | (Ag[:, 3] > 0)]
    est = Ag[:, 0].sum() / Ag[:, 1].sum() - Ag[:, 2].sum() / Ag[:, 3].sum()
    bs = []
    for _ in range(nb):
        s = Ag[rng.integers(0, len(Ag), len(Ag))]
        if s[:, 1].sum() > 0 and s[:, 3].sum() > 0: bs.append(s[:, 0].sum() / s[:, 1].sum() - s[:, 2].sum() / s[:, 3].sum())
    lo, hi = np.quantile(bs, [.025, .975]); return float(est), float(lo), float(hi), int(len(Ag)), float(Ag[:, 0].sum() / Ag[:, 1].sum()), float(Ag[:, 2].sum() / Ag[:, 3].sum())
P("\n=== 2. Q1 세포: 골수계 이름표 몫의 차이 (좌위 재표집 10,000회) ===")
Q1 = {}
for tag, a, b in [("주: Fujita M − O", CA.grp_fujita == "M", CA.grp_fujita == "O"),
                  ("부: Fujita M − Fujita 미공유", CA.grp_fujita == "M", CA.grp_fujita != "M"),
                  ("재현: MiGA 공유 − MiGA 미공유", CA.in_miga, ~CA.in_miga)]:
    for col in ["myeloid", "immune"]:
        e, lo, hi, nl, sa, sb = boot_diff(a, b, col); Q1[f"{tag}|{col}"] = dict(diff=e, lo=lo, hi=hi, n_loci=nl, share_a=sa, share_b=sb)
        P(f"  {tag:30s} {('골수계' if col == 'myeloid' else '골수계∪혈액·면역'):14s} {sa:.3f} vs {sb:.3f} → Δ {e:+.3f} (95% CI {lo:+.3f} ~ {hi:+.3f}; 좌위 {nl})")
J["Q1"] = Q1

need = set(FC.atlas_variant) | set(A[A.variant_id == "rs4714447"].atlas_variant)
Qs, vv, gg = [], [], []
for f in sorted((X/"signed").glob("part_*.npz")):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(need)); Qs.append(z["Q"][keep].astype(np.float32)); vv.append(z["variant"][keep]); gg.append(z["gene"][keep])
Q = np.vstack(Qs); vv = np.concatenate(vv); gg = np.concatenate(gg)
IDX = pd.Series(np.arange(len(vv)), index=pd.MultiIndex.from_arrays([vv, gg])); IDX = IDX[~IDX.index.duplicated()]
def clusters(ds):
    d = FC[(FC.dataset == ds) & ((FC.context == "mic") if ds == "Fujita" else True)].copy()
    rows = []
    for (sig, ge_), dd in d.groupby(["signal", "egene"]):
        dd = dd.sort_values(["ad_pip", "eqtl_pip"], ascending=False); r = dd.iloc[0]; v = r.atlas_variant
        rows_v = IDX.xs(v, level=0) if v in IDX.index.get_level_values(0) else None
        rk_all = rk_my = ngen = np.nan; qmy = np.nan
        if rows_v is not None and len(rows_v):
            genes = rows_v.index.to_numpy(); qq = Q[rows_v.to_numpy()]; ngen = len(genes)
            a_all = np.abs(qq).max(1); a_my = np.abs(qq[:, MY]).max(1)
            if ge_ in set(genes):
                k = int(np.where(genes == ge_)[0][0]); rk_all = int((a_all > a_all[k]).sum() + 1); rk_my = int((a_my > a_my[k]).sum() + 1); qmy = float(qq[k, MY].mean())
        obs = float(np.sign(r.effect_alt_ad)); pred = float(np.sign(qmy)) if qmy == qmy else np.nan
        rows.append(dict(dataset=ds, signal=sig, locus=r.locus, locus_name=NM.get(r.locus, r.locus), egene=ge_, rep=v, rep_rsid=r.variant_id, ad_pip=r.ad_pip, eqtl_pip=r.eqtl_pip,
                         context=r.context, label=r.label, n_genes=ngen, rank_all=rk_all, rank_my=rk_my, q_my_mean=qmy, obs_sign=obs, pred_sign=pred,
                         concordant=(obs == pred) if (pred == pred and pred != 0 and obs != 0) else np.nan))
    return pd.DataFrame(rows)
CL_ = pd.concat([clusters("Fujita"), clusters("MiGA")], ignore_index=True); CL_.to_csv(OUT/"h02_clusters.csv", index=False)
P("\n=== 3. Q2 유전자 / Q3 방향: (AD 신호, 미세아교 eGene) 묶음 ===")
for ds in ["Fujita", "MiGA"]:
    c = CL_[CL_.dataset == ds]; cp = c[c.rank_all.notna()]
    if len(c) == 0: P(f"  {ds}: 묶음 없음"); continue
    exp1 = float((1 / c.n_genes.dropna()).mean()) if c.n_genes.notna().any() else np.nan
    P(f"  [{ds}] 묶음 {len(c)} (신호 {c.signal.nunique()}, 좌위 {c.locus.nunique()}), eGene이 예측 유전자에 있음 {len(cp)}")
    if len(cp):
        P(f"    Q2: 1위(371트랙) {int((cp.rank_all == 1).sum())}/{len(cp)} ({(cp.rank_all == 1).mean():.0%}), 1위(골수계 6트랙) {int((cp.rank_my == 1).sum())}/{len(cp)}, 상위 3 {int((cp.rank_all <= 3).sum())}/{len(cp)}, "
          f"중앙 순위 {cp.rank_all.median():.0f} (유전자 수 중앙 {cp.n_genes.median():.0f}; 무작위 1위 기대 {exp1:.0%})")
    cc = c[c.concordant.notna()]; k = int(cc.concordant.sum()); n = len(cc)
    pb = float(stats.binomtest(k, n, 0.5, alternative="greater").pvalue) if n else np.nan
    cs_ = cc[cc.q_my_mean.abs() >= 0.5]; ks = int(cs_.concordant.sum()); ns = len(cs_); pbs = float(stats.binomtest(ks, ns, 0.5, alternative="greater").pvalue) if ns else np.nan
    P(f"    Q3: 방향 일치 {k}/{n} ({k / n if n else np.nan:.0%}; 단측 이항 P {pb:.3f}) | |골수계 평균 q| ≥ 0.5: {ks}/{ns} (P {pbs:.3f})")
    J[f"Q2Q3_{ds}"] = dict(n_clusters=int(len(c)), n_signals=int(c.signal.nunique()), n_loci=int(c.locus.nunique()), n_pred=int(len(cp)),
                           top1_all=int((cp.rank_all == 1).sum()), top1_my=int((cp.rank_my == 1).sum()), top3_all=int((cp.rank_all <= 3).sum()),
                           median_rank=float(cp.rank_all.median()) if len(cp) else np.nan, median_ngenes=float(cp.n_genes.median()) if len(cp) else np.nan, exp_top1=exp1,
                           conc_k=k, conc_n=n, conc_p=pb, strong_k=ks, strong_n=ns, strong_p=pbs)
    for r in c.sort_values(["locus", "egene"]).itertuples():
        P(f"      {r.locus_name:20s} {r.egene:12s} {r.rep_rsid:12s} AD PIP {r.ad_pip:.2f} eQTL PIP {r.eqtl_pip:.2f} | 이름표 {r.label} | 순위 {r.rank_all if r.rank_all == r.rank_all else '-'}/{r.n_genes if r.n_genes == r.n_genes else '-'} | "
          f"골수계 q {r.q_my_mean:+.2f} | 관측 {'+' if r.obs_sign > 0 else '−'} | {'일치' if r.concordant == 1 else ('불일치' if r.concordant == 0 else '-')}")

P("\n=== 4. TREM2 단일 점검: rs4714447 ===")
tv = A[A.variant_id == "rs4714447"]
if len(tv) == 0: P("  rs4714447이 분석 SNV에 없음"); J["TREM2"] = dict(found=False)
else:
    tv = tv.iloc[0]; z = np.load(W/"ld"/f"{tv.locus}.npz", allow_pickle=True); vid = pd.Index(z["variant"].astype(str)); R = z["R"].astype(np.float32)
    key = tv.atlas_variant if tv.atlas_variant in vid else tv.variant_id
    prox = set()
    if key in vid:
        i = vid.get_loc(key); prox = set(vid[(R[i] ** 2) >= 0.8])
    prox |= {tv.atlas_variant}
    prox_av = set(A[A.atlas_variant.isin(prox) | A.variant_id.isin(prox)].atlas_variant)
    hits = FM[FM.atlas_variant.isin(prox_av) & (FM.egene == "TREM2") & (((FM.dataset == "Fujita") & (FM.context == "mic")) | (FM.dataset == "MiGA"))]
    loc_mic = FM[(FM.locus == tv.locus) & (((FM.dataset == "Fujita") & (FM.context == "mic")) | (FM.dataset == "MiGA"))]
    P(f"  rs4714447 ({tv.atlas_variant}); r² ≥ 0.8 변이 {len(prox_av)}개(자신 포함)")
    P(f"  TREM2 좌위의 미세아교 eQTL CS 행: " + (", ".join(f"{d}:{c}:{e}" for (d, c, e), _ in loc_mic.groupby(['dataset', 'context', 'egene'])) if len(loc_mic) else "없음"))
    pred = np.nan
    if (tv.atlas_variant, "TREM2") in IDX.index: pred = float(Q[IDX[(tv.atlas_variant, "TREM2")]][MY].mean() * tv.s_risk)
    P(f"  예측(위험 대립유전자 기준, 골수계 6트랙 평균 q): {pred:+.2f}")
    if len(hits):
        for r in hits.itertuples():
            rs = A.set_index("atlas_variant").s_risk.get(r.atlas_variant, np.nan)
            P(f"  관측: {r.dataset}:{r.context} {r.variant_id} eQTL PIP {r.eqtl_pip:.2f}, 위험 대립유전자 효과 {r.effect_alt_ad * rs:+.3f} → 예측과 {'같은' if np.sign(r.effect_alt_ad * rs) == np.sign(pred) else '반대'} 방향")
        J["TREM2"] = dict(found=True, pred_risk_myeloid=pred, hits=[dict(dataset=r.dataset, context=r.context, variant=r.variant_id, eqtl_pip=float(r.eqtl_pip)) for r in hits.itertuples()])
    else:
        P("  관측: rs4714447과 그 r² ≥ 0.8 변이는 Fujita·MiGA 미세아교 CS에서 TREM2 eGene을 갖지 않는다.")
        J["TREM2"] = dict(found=False, pred_risk_myeloid=pred, n_proxies=len(prox_av))
(OUT/"h02_microglia.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"h02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
