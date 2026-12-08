"""Comparisons among pairs that meet the shared-variant criterion: nearest gene against top-ranked gene
(microglia; all brain cell types by unique signal-gene pair; with the variant of the largest product),
the myeloid class, signals at which all lines of evidence give one gene, and the observed direction.
Reads:  results/j01_pairs.csv, j01_variants.csv; exp1h/results; exp1i/results; <data>/exp1e/signed/
Writes: results/j02_pair_hits.csv, j02_unit_hits.csv, j02_converging_signals.csv, j02_tests.txt, j02_numbers.json
Run:    python j02_clpp_tests.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"
H1 = HERE.parent/"exp1h"/"results"; I1 = HERE.parent/"exp1i"/"results"; X = Path("D:/AD_GWAS_Atlas_data/exp1e")
LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def fp(p): return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"
def mcnemar(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool); b1 = int((a & ~b).sum()); c1 = int((~a & b).sum())
    return (stats.binomtest(min(b1, c1), b1 + c1, 0.5).pvalue if b1 + c1 > 0 else 1.0), b1, c1
rng = np.random.default_rng(20261115)
PR = pd.read_csv(OUT/"j01_pairs.csv"); CV = pd.read_csv(OUT/"j01_variants.csv")
CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal")
CI = pd.read_csv(I1/"i01_candidates.csv"); MC = pd.read_csv(I1/"i01_pairs_microglia.csv")
JI = json.load(open(I1/"i01_numbers.json", encoding="utf-8")); JH = json.load(open(H1/"h02_numbers.json", encoding="utf-8"))
near = CI.drop_duplicates("atlas_variant").set_index("atlas_variant")[["near_tss", "near_body"]]

need = set(CV.atlas_variant) | set(MC.rep_av.dropna())
Qs, vv, gg = [], [], []
for f in sorted((X/"signed").glob("part_*.npz")):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(need)); Qs.append(np.abs(z["Q"][keep].astype(np.float32)).max(1)); vv.append(z["variant"][keep]); gg.append(z["gene"][keep])
QM = pd.DataFrame({"v": np.concatenate(vv), "gene": np.concatenate(gg), "mx": np.concatenate(Qs)}).drop_duplicates(["v", "gene"], keep="first")
BYV = {v: d for v, d in QM.groupby("v")}
def rank_of(v, ge):
    d = BYV.get(v)
    if d is None: return np.nan, np.nan
    k = d[d.gene == ge]
    if len(k) == 0: return np.nan, len(d)
    return int((d.mx > k.mx.iat[0]).sum() + 1), len(d)
chk = [rank_of(r.rep_av, r.egene)[0] for r in MC.itertuples()]
assert all((a == b) or (a != a and b != b) for a, b in zip(chk, MC.rank_all)), list(zip(chk, MC.rank_all))
P("구현 점검: 미세아교 19쌍의 eGene 예측 순위가 exp1h·1i 값과 같다.")

def hits(d, how):
    d = d.sort_values(["ad_pip", "eqtl_pip", "atlas_variant"], ascending=[False, False, True]) if how == "old" else d.sort_values(["c", "ad_pip", "eqtl_pip", "atlas_variant"], ascending=[False, False, False, True])
    r = d.iloc[0]; rk, ng = rank_of(r.atlas_variant, r.egene)
    nb = near.near_body.get(r.atlas_variant); nt = near.near_tss.get(r.atlas_variant)
    return dict(rep=r.atlas_variant, rep_rsid=r.variant_id, rep_ad_pip=r.ad_pip, rep_eqtl_pip=r.eqtl_pip, rank_all=rk, n_genes=ng, near_body=nb, near_tss=nt,
                has_pred=rk == rk, hit_pred=rk == 1, hit_body=nb == r.egene, hit_tss=nt == r.egene)
rows = []
for (sig, ecs), d in CV.groupby(["signal", "eqtl_cs"], sort=True):
    p = PR[(PR.signal == sig) & (PR.eqtl_cs == ecs)].iloc[0]; o = hits(d, "old"); t = hits(d, "top")
    rows.append(dict(signal=sig, locus_name=p.locus_name, dataset=p.dataset, celltype=p.celltype, egene=p.egene, clpp_max=p.clpp_max, clpp_sum=p.clpp_sum, pass_max=p.pass_max, pass_sum=p.pass_sum,
                     **o, **{f"top_{k}": v for k, v in t.items()}))
PH = pd.DataFrame(rows); PH.to_csv(OUT/"j02_pair_hits.csv", index=False)
urows = []
for (sig, ge), d in CV.groupby(["signal", "egene"], sort=True):
    p = PR[(PR.signal == sig) & (PR.egene == ge)]; o = hits(d, "old"); t = hits(d, "top")
    urows.append(dict(signal=sig, locus_name=p.locus_name.iat[0], egene=ge, celltypes=", ".join(sorted(set(p.celltype))), pass_celltypes=", ".join(sorted(set(p[p.pass_max].celltype))),
                      clpp_max=float(p.clpp_max.max()), pass_max=bool(p.pass_max.any()), pass_sum=bool(p.pass_sum.any()), **o, **{f"top_{k}": v for k, v in t.items()}))
UH = pd.DataFrame(urows); UH.to_csv(OUT/"j02_unit_hits.csv", index=False)

P("\n=== A2a. 미세아교 쌍: eGene = 예측 1위 대 eGene = 가장 가까운 유전자 (exp1i 적중 값, 정확 McNemar 양측) ===")
key = PR[PR.celltype.isin(["mic", "mic_sorted"])][["dataset", "signal", "egene", "clpp_max", "clpp_sum", "pass_max", "pass_sum"]]
MC = MC.merge(key, on=["dataset", "signal", "egene"], how="left"); assert MC.pass_max.notna().all() and len(MC) == 19
def t4(x, tag, jk):
    pb, b2, c2 = mcnemar(x.hit_pred, x.hit_body); pt, b1, c1 = mcnemar(x.hit_pred, x.hit_tss)
    P(f"  {tag:34s} n {len(x):2d} | 예측 1위 {int(x.hit_pred.sum()):2d}, 가장 가까운(본체) {int(x.hit_body.sum()):2d}, (TSS) {int(x.hit_tss.sum()):2d} | McNemar 대 본체 P {fp(pb)} ({b2}:{c2}), 대 TSS P {fp(pt)} ({b1}:{c1})")
    J[jk] = dict(n=int(len(x)), pred=int(x.hit_pred.sum()), body=int(x.hit_body.sum()), tss=int(x.hit_tss.sum()), p_body=pb, p_tss=pt, both=int((x.hit_pred & x.hit_body).sum()))
has = MC.rank_all.notna(); fj = MC.dataset == "Fujita"
t4(MC[has], "전체 17쌍 (기존)", "A2a_all17"); t4(MC[has & fj], "단일핵 12쌍 (기존)", "A2a_fujita12")
assert J["A2a_all17"]["pred"] == JI["T4c_Fujita+MiGA 17쌍"]["pred"] and J["A2a_all17"]["body"] == JI["T4c_Fujita+MiGA 17쌍"]["body"]
for crit, nm in [("pass_max", "주 기준 통과"), ("pass_sum", "부 기준 통과")]:
    t4(MC[has & MC[crit]], f"{nm} (17쌍 중)", f"A2a_all_{crit}"); t4(MC[has & fj & MC[crit]], f"{nm} (단일핵 12쌍 중)", f"A2a_fujita_{crit}")
t4(MC[has & ~MC.pass_max], "주 기준 못 미침 (17쌍 중)", "A2a_all_fail")
P("  쌍별: " + "; ".join(f"{r.locus_name}/{r.egene}[{'단일핵' if r.dataset == 'Fujita' else '분류'}] CLPP {r.clpp_max:.3f}{'*' if r.pass_max else ''} 예측{'○' if r.hit_pred else '×'} 가까운 {r.near_body}{'○' if r.hit_body else '×'}" for r in MC[has].sort_values('clpp_max', ascending=False).itertuples()))
P("  (*: 주 기준 통과; eGene이 예측 유전자 목록에 없는 2쌍은 빠짐: " + ", ".join(f"{r.locus_name}/{r.egene}" for r in MC[~has].itertuples()) + ")")

P("\n=== A2b. 뇌 세포형 전체(새 값, 기술): 고유 (신호, eGene) 단위 ===")
P(f"  단위 {len(UH)}개 (신호 {UH.signal.nunique()}), eGene이 예측 유전자 목록에 있는 단위 {int(UH.has_pred.sum())}, 주 기준 통과 단위 {int(UH.pass_max.sum())} (예측 있음 {int((UH.pass_max & UH.has_pred).sum())})")
U = UH[UH.has_pred]
t4(U, "전체 단위", "A2b_all"); t4(U[U.pass_max], "주 기준 통과 단위", "A2b_pass_max"); t4(U[U.pass_sum], "부 기준 통과 단위", "A2b_pass_sum"); t4(U[~U.pass_max], "주 기준 못 미친 단위", "A2b_fail")
nm_ = U[~U.locus_name.eq("MAPT")]; t4(nm_, "전체 단위(MAPT 좌위 제외, 참고)", "A2b_all_noMAPT")
P("  세포형별 쌍 단위(쌍 = 신호 × eQTL CS; 예측 있음만): ")
for ct in ["mic", "exc", "inh", "ast", "oli", "opc", "mic_sorted"]:
    x = PH[(PH.celltype == ct) & PH.has_pred]; y = x[x.pass_max]
    P(f"    {ct:10s} 전체 {len(x):2d}: 예측 {int(x.hit_pred.sum()):2d}, 가까운(본체) {int(x.hit_body.sum()):2d} | 통과 {len(y):2d}: 예측 {int(y.hit_pred.sum()):2d}, 가까운 {int(y.hit_body.sum()):2d}")
    J[f"A2b_pairs_{ct}"] = dict(n=int(len(x)), pred=int(x.hit_pred.sum()), body=int(x.hit_body.sum()), n_pass=int(len(y)), pred_pass=int(y.hit_pred.sum()), body_pass=int(y.hit_body.sum()))
P("  통과 단위: " + "; ".join(f"{r.locus_name}/{r.egene}[{r.pass_celltypes}] 예측{'○' if r.hit_pred else ('×' if r.has_pred else '-')} 가까운 {r.near_body}{'○' if r.hit_body else '×'}" for r in UH[UH.pass_max].sort_values('clpp_max', ascending=False).itertuples()))

P("\n=== A2c. 점검: 대표 변이를 곱 최대 변이로 바꾸면 ===")
for nm, T in [("쌍 68개", PH), ("미세아교 19쌍", PH[PH.celltype.isin(["mic", "mic_sorted"])]), ("통과 쌍 19개", PH[PH.pass_max]), ("단위", UH), ("통과 단위", UH[UH.pass_max])]:
    chg_v = int((T.rep != T.top_rep).sum()); chg_p = int((T.hit_pred != T.top_hit_pred).sum()); chg_b = int((T.hit_body != T.top_hit_body).sum()); chg_h = int((T.has_pred != T.top_has_pred).sum())
    P(f"  {nm:14s} {len(T):2d}: 대표 변이가 달라짐 {chg_v}, 예측 적중이 달라짐 {chg_p}, 가까운 유전자 적중이 달라짐 {chg_b}, 예측 유무가 달라짐 {chg_h}")
    J[f"A2c_{nm}"] = dict(n=int(len(T)), rep_changed=chg_v, pred_changed=chg_p, body_changed=chg_b, haspred_changed=chg_h)
x = PH[PH.celltype.isin(["mic", "mic_sorted"]) & PH.top_has_pred]; t4(x.assign(hit_pred=x.top_hit_pred, hit_body=x.top_hit_body, hit_tss=x.top_hit_tss), "미세아교 쌍(곱 최대 변이)", "A2c_mic_top")
x = x[x.pass_max]; t4(x.assign(hit_pred=x.top_hit_pred, hit_body=x.top_hit_body, hit_tss=x.top_hit_tss), "미세아교 통과 쌍(곱 최대 변이)", "A2c_mic_top_pass")

P("\n=== A3. 골수계 이름표 몫 (가중치 = AD 신호 안 w, 좌위 재표집 10,000회) ===")
CA["myeloid"] = (CA.label == "골수계").astype(float); CA["immune"] = CA.label.isin(["골수계", "혈액·면역 혼합"]).astype(float)
def boot_diff(a_mask, b_mask, col, nb=10000):
    agg = []
    for lc, d in CA.groupby("locus"):
        a, b = d[a_mask.loc[d.index]], d[b_mask.loc[d.index]]; agg.append(((a.w * a[col]).sum(), a.w.sum(), (b.w * b[col]).sum(), b.w.sum()))
    Ag = np.array(agg); Ag = Ag[(Ag[:, 1] > 0) | (Ag[:, 3] > 0)]
    est = Ag[:, 0].sum() / Ag[:, 1].sum() - Ag[:, 2].sum() / Ag[:, 3].sum(); bs = []
    for _ in range(nb):
        s = Ag[rng.integers(0, len(Ag), len(Ag))]
        if s[:, 1].sum() > 0 and s[:, 3].sum() > 0: bs.append(s[:, 0].sum() / s[:, 1].sum() - s[:, 2].sum() / s[:, 3].sum())
    lo, hi = np.quantile(bs, [.025, .975]); return float(est), float(lo), float(hi), int(len(Ag)), float(Ag[:, 0].sum() / Ag[:, 1].sum()), float(Ag[:, 2].sum() / Ag[:, 3].sum())
def vset(mask): return set(CV[mask].atlas_variant)
fmic = (CV.dataset == "Fujita") & (CV.context == "mic"); foth = (CV.dataset == "Fujita") & (CV.context != "mic"); mg = CV.dataset == "MiGA"
passing = {c: set(map(tuple, PR[PR[c]][["signal", "eqtl_cs"]].to_numpy())) for c in ["pass_max", "pass_sum"]}
def inpass(c): return pd.Series([(s, e) in passing[c] for s, e in zip(CV.signal, CV.eqtl_cs)], index=CV.index)
M0 = vset(fmic); O0 = vset(foth) - M0
e0 = boot_diff(CA.atlas_variant.isin(M0), CA.atlas_variant.isin(O0), "myeloid")
assert abs(e0[0] - JH["Q1"]["주: Fujita M − O|myeloid"]["diff"]) < 1e-12 and len(M0) == JH["groups"]["fujita_M"]["n_cand"] and len(O0) == JH["groups"]["fujita_O"]["n_cand"]
P(f"  구현 점검: 기존 Q1(통과 여부와 무관) 재계산 Δ {e0[0]:+.4f} = exp1h 값 (M {len(M0)} 후보, O {len(O0)} 후보)")
Q = {}
def q1(tag, a, b, jk):
    for col in ["myeloid", "immune"]:
        e, lo, hi, nl, sa, sb = boot_diff(a, b, col); Q[f"{jk}|{col}"] = dict(diff=e, lo=lo, hi=hi, n_loci=nl, share_a=sa, share_b=sb, n_a=int(a.sum()), n_b=int(b.sum()), sig_a=int(CA[a].signal.nunique()), sig_b=int(CA[b].signal.nunique()))
        P(f"  {tag:40s} {('골수계' if col == 'myeloid' else '골수계∪혈액·면역'):14s} {sa:.3f} vs {sb:.3f} → Δ {e:+.3f} (95% CI {lo:+.3f} ~ {hi:+.3f}) | 후보 {int(a.sum())} (신호 {CA[a].signal.nunique()}) 대 {int(b.sum())} (신호 {CA[b].signal.nunique()}), 좌위 {nl}")
q1("기존: 단일핵 미세아교 M − 다른 세포형 O", CA.atlas_variant.isin(M0), CA.atlas_variant.isin(O0), "orig_M_O")
for c, nm in [("pass_max", "주 기준"), ("pass_sum", "부 기준")]:
    ip = inpass(c); Mp = vset(fmic & ip); Op = vset(foth & ip) - Mp; Gp = vset(mg & ip)
    q1(f"{nm} 통과: M′ − O′", CA.atlas_variant.isin(Mp), CA.atlas_variant.isin(Op), f"{c}_M_O")
    q1(f"{nm} 통과: M′ − 나머지 AD 후보", CA.atlas_variant.isin(Mp), ~CA.atlas_variant.isin(Mp), f"{c}_M_rest")
    q1(f"{nm} 통과: 분류 미세아교 − 나머지", CA.atlas_variant.isin(Gp), ~CA.atlas_variant.isin(Gp), f"{c}_miga_rest")
J["A3"] = Q
P("  보조(기술): 통과한 미세아교 쌍에서 곱 c로 가중한 이름표")
lab = CA.drop_duplicates("atlas_variant").set_index("atlas_variant").label; CV["label_c"] = CV.atlas_variant.map(lab)
aux = []
for r in PR[PR.celltype.isin(["mic", "mic_sorted"]) & PR.pass_max].sort_values("clpp_max", ascending=False).itertuples():
    d = CV[(CV.signal == r.signal) & (CV.eqtl_cs == r.eqtl_cs)]; sh = d.groupby("label_c").c.sum() / d.c.sum(); my = float(sh.get("골수계", 0.0))
    aux.append(dict(locus_name=r.locus_name, egene=r.egene, celltype=r.celltype, myeloid_c_share=my, top_label=lab.get(r.top_variant), modal_label=sh.idxmax(), modal_share=float(sh.max())))
    P(f"    {r.locus_name:16s} {r.egene:10s} {r.celltype:10s} 골수계 몫(c 가중) {my:.2f} | 곱 최대 변이의 이름표 {lab.get(r.top_variant)} | c 가중 최빈 {sh.idxmax()} {sh.max():.2f}")
AX = pd.DataFrame(aux); J["A3_aux"] = dict(n_pairs=int(len(AX)), mean_myeloid_c_share=float(AX.myeloid_c_share.mean()), n_top_myeloid=int((AX.top_label == "골수계").sum()), n_modal_myeloid=int((AX.modal_label == "골수계").sum()),
                                           baseline_all_candidates=float(np.average(CA.myeloid, weights=CA.w)))
P(f"    통과한 미세아교 쌍 {len(AX)}개: c 가중 골수계 몫 평균 {AX.myeloid_c_share.mean():.3f}, 곱 최대 변이의 이름표가 골수계인 쌍 {int((AX.top_label == '골수계').sum())} (AD 후보 전체의 골수계 몫 {np.average(CA.myeloid, weights=CA.w):.3f})")

P("\n=== A4. 한 유전자로 모이는 신호 (규칙: 수렴 좌위의 A 분류 + CLPP_max ≥ 0.01 eGene = 가장 가까운 유전자(본체, 몫 > 0.5) = 예측 유전자(몫 > 0.5)) ===")
LT = pd.read_csv(H1/"h01_loci.csv"); prim = set(LT.primary_signal.dropna()); crow = []
for sig in sorted(PR[PR.pass_max].signal.unique()):
    s = SG.loc[sig]; cc = CI[CI.signal == sig]; ns = cc.groupby("near_body").w.sum() / cc.w.sum(); gn, sn = ns.idxmax(), float(ns.max())
    pp = PR[(PR.signal == sig) & PR.pass_max]
    for ge, d in pp.groupby("egene"):
        c1 = (s.cls == "A") and (s.locus not in LDFLAG); c3n = (gn == ge) and sn > 0.5; c3p = (s.pred_gene == ge) and (s.pred_gene_share > 0.5)
        crow.append(dict(signal=sig, locus_name=pp.locus_name.iat[0], signal_cls=s.cls, is_primary=sig in prim, ld_flag=s.locus in LDFLAG, egene=ge, celltypes=", ".join(sorted(d.celltype)), clpp_max=float(d.clpp_max.max()),
                         rep_rsid=s.rep_rsid, rep_coding=bool(s.rep_coding), rep_msc=s.rep_msc, nearest_body=gn, nearest_share=sn, pred_gene=s.pred_gene, pred_gene_share=float(s.pred_gene_share), modal_label_en=s.modal_label_en,
                         cond_classA_converged=bool(c1), cond_nearest=bool(c3n), cond_predicted=bool(c3p), converging=bool(c1 and c3n and c3p)))
CG = pd.DataFrame(crow); CG.to_csv(OUT/"j02_converging_signals.csv", index=False)
cv = CG[CG.converging]
P(f"  통과 쌍이 있는 (신호, eGene) {len(CG)}개 가운데 규칙을 모두 채운 것 {len(cv)}개 (신호 {cv.signal.nunique()}, 좌위 {cv.locus_name.nunique()})")
for r in cv.itertuples(): P(f"    ○ {r.locus_name:16s} {r.signal.split('|')[1]} {'주 신호' if r.is_primary else '이차 신호'} {r.rep_rsid}{' (코딩: ' + str(r.rep_msc) + ')' if r.rep_coding else ''} → {r.egene} [{r.celltypes}] CLPP {r.clpp_max:.2f} | 예측 이름표 {r.modal_label_en}")
for r in CG[~CG.converging].itertuples():
    why = [w for w, ok in [("A 분류·수렴 아님", r.cond_classA_converged), (f"가장 가까운 유전자 {r.nearest_body}({r.nearest_share:.2f})", r.cond_nearest), (f"예측 유전자 {r.pred_gene}({r.pred_gene_share:.2f})", r.cond_predicted)] if not ok]
    P(f"    × {r.locus_name:16s} {r.signal.split('|')[1]} {r.signal_cls} → {r.egene} [{r.celltypes}] CLPP {r.clpp_max:.2f} | 걸린 조건: {'; '.join(why)}")
J["A4"] = dict(n_units=int(len(CG)), n_converging=int(len(cv)), n_signals=int(cv.signal.nunique()), list=[f"{r.locus_name}|{r.signal.split('|')[1]}|{r.egene}|{r.celltypes}" for r in cv.itertuples()])

P("\n=== A5. 관측 방향(기술): 통과 쌍의 곱 최대 변이, AD 위험 대립유전자 기준 ===")
D5 = PR[PR.pass_max].copy(); ok = D5.top_sign_agree == True
P(f"  통과 쌍 {len(D5)}개: 조건부 효과와 주변 효과(qtl_beta)의 부호가 같음 {int(ok.sum())}, 다름 {int((D5.top_sign_agree == False).sum())}, 주변 효과 없음 {int(D5.top_sign_agree.isna().sum())}")
for r in D5.sort_values("clpp_max", ascending=False).itertuples():
    arrow = ("↑" if r.top_risk_effect_sign > 0 else "↓") if (r.top_sign_agree == True and r.top_risk_effect_sign == r.top_risk_effect_sign and r.top_risk_effect_sign != 0) else "(비움)"
    P(f"    {r.locus_name:16s} {r.egene:10s} {r.celltype:10s} {r.top_rsid:12s} 위험 대립유전자가 eGene을 {arrow} | 조건부 {r.top_cond_effect_file:+.3f}, 주변 {r.top_qtl_beta_file:+.3f}")
J["A5"] = dict(n=int(len(D5)), sign_agree=int(ok.sum()), sign_disagree=int((D5.top_sign_agree == False).sum()), no_marginal=int(D5.top_sign_agree.isna().sum()),
               up=int((ok & (D5.top_risk_effect_sign > 0)).sum()), down=int((ok & (D5.top_risk_effect_sign < 0)).sum()))

P("\n=== 예측 부호 대 관측 부호: 통과 쌍 ===")
for nm, x in [("단일핵 12쌍(기존)", MC[fj]), ("단일핵 주 기준 통과", MC[fj & MC.pass_max]), ("단일핵+분류 주 기준 통과", MC[MC.pass_max])]:
    cc = x[x.concordant.notna()]; k = int((cc.concordant == True).sum()); n = len(cc); pb = stats.binomtest(k, n, 0.5, alternative="greater").pvalue if n else np.nan
    P(f"  {nm:26s} 방향 일치 {k}/{n} (단측 이항 P {fp(pb) if n else '-'})"); J[f"Q3_{nm}"] = dict(k=k, n=n, p=pb)
(OUT/"j02_tests.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
