"""Runs the within-locus analysis of e05 with the same seed and adds: the 95th percentile of the null for the
position-adjusted correlation, a reference value of the correlation from hypothetical scores, the GTEx
analysis for further classes, the AUC of attribution-based class scores, and the values of a missense
control variant.
Reads:  the inputs of exp1e/scripts/e05_tests_1e2.py; exp1e/results
Writes: results/a01_numbers.json, a01_*.csv, a01_*.txt
Run:    python a01_matrix_oracle.py
"""
import warnings; warnings.filterwarnings("ignore")
import json
import numpy as np, pandas as pd, statsmodels.api as sm
from pathlib import Path
from scipy import stats
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"/"results"
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e")
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
K = ["atlas_variant", "variant_id", "locus", "pos", "chi2", "maf", "ldscore", "tss_dist"]
D = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]], ignore_index=True)
MF = pd.concat([pd.read_parquet(f) for f in sorted((X/"mf").glob("part_*.parquet"))]).drop_duplicates("atlas_variant")
D = D.merge(MF, on="atlas_variant").merge(pd.read_parquet(X/"annot"/"vep.parquet"), on="atlas_variant", how="left").merge(pd.read_parquet(X/"annot"/"exon_dist.parquet"), on="atlas_variant", how="left")
D = D.sort_values(["locus", "pos"]).reset_index(drop=True); D["log_tss"] = np.log10(D.tss_dist + 1); D["log_exon"] = np.log10(D.exon_dist.fillna(1e6) + 1)
pct = lambda v: pd.Series(v).rank(pct=True).to_numpy()
F = {}
for f in ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION", "DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"]: F[f] = pct(D[f"mf_MAX_ABS_{f}"].astype(float).abs().fillna(0))
for f in ["MERGED_SPLICING", "ALPHAMISSENSE"]: F[f] = pct(D[f"mf_{f}"].astype(float).abs().fillna(0))
for f in ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]: F[f] = pct(D[f"mf_{f}"].astype(float).fillna(D[f"mf_{f}"].min()))
for f in ["PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"]: F[f] = (D[f"mf_{f}"].astype(float).fillna(0) > 0).astype(float).to_numpy()
CLS = {"발현": ["RNA_SEQ", "CAGE", "PROCAP", "POLYADENYLATION"], "조절": ["DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CONTACT_MAPS"], "스플라이싱": ["MERGED_SPLICING"],
       "단백질": ["ALPHAMISSENSE", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST"], "보존": ["CACTUS_241_WAY", "PHASTCONS_470_WAY"]}
CN = list(CLS)
for c in CN: D[f"S_{c}"] = np.max(np.column_stack([F[f] for f in CLS[c]]), 1)
P(f"SNV {len(D):,} (좌위 {D.locus.nunique()})")
rng = np.random.default_rng(20260927)
def rres(v, Z):
    rv = stats.rankdata(v); Zr = np.column_stack([np.ones(len(v))] + [stats.rankdata(z) for z in Z.T]); return rv - Zr @ np.linalg.lstsq(Zr, rv, rcond=None)[0]
def rho_bar(col, conf, nperm=1000):
    obs, nul = [], []
    for lc, g in D.groupby("locus", sort=False):
        Z = g[conf].to_numpy(float); Z = Z[:, Z.std(0) > 0]; y = rres(g.chi2.to_numpy(), Z); s = g[col].to_numpy(float); n = len(s)
        obs.append(np.corrcoef(rres(s, Z), y)[0, 1]); sh = rng.integers(max(1, n // 20), n - max(1, n // 20), nperm); nul.append([np.corrcoef(rres(np.roll(s, k), Z), y)[0, 1] for k in sh])
    o, N = np.array(obs), np.array(nul); nb = N.mean(0); return o.mean(), nb, (1 + (nb >= o.mean()).sum()) / (len(nb) + 1), np.mean(o > 0)
BASE = ["ldscore", "maf", "log_tss"]
P("\n=== 재현: E5a (원래 시드 20260927) ===")
J["e5a"] = {}
for c in CN:
    rb, nb, p, fp = rho_bar(f"S_{c}", BASE); J["e5a"][c] = dict(rho=rb, null95=float(np.quantile(nb, .95)), p=p)
    P(f"  {c:6s} ρ̄ {rb:+.4f} (귀무 95 % {np.quantile(nb, .95):+.4f}) 단측 p {p:.4f}")
CS = pd.read_csv(E1E/"e05_cs.csv"); J["e5b"] = {}
for c in CN:
    d = CS[f"d_{c}"].to_numpy(); o = d.mean(); nl = np.array([(d * rng.choice([-1, 1], len(d))).mean() for _ in range(10000)]); p = (1 + (nl >= o).sum()) / (len(nl) + 1)
    J["e5b"][c] = dict(delta=o, p=p, n=len(d), frac_pos=float(np.mean(d > 0)))
    P(f"  E5b {c:6s} Δ {o:+.4f} 단측 p {p:.4f} (CS {len(d)})")
grp = {"coding": ["missense_variant", "synonymous_variant", "stop_gained", "stop_lost", "start_lost", "coding_sequence_variant", "inframe_insertion", "inframe_deletion", "stop_retained_variant", "incomplete_terminal_codon_variant"],
       "utr": ["5_prime_UTR_variant", "3_prime_UTR_variant"], "splice": sorted({"splice_donor_variant", "splice_acceptor_variant", "splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"}),
       "intron": ["intron_variant"], "flank": ["upstream_gene_variant", "downstream_gene_variant"], "nc": ["non_coding_transcript_exon_variant", "mature_miRNA_variant"]}
D["cat"] = "other"
for k, vs in grp.items(): D.loc[D.msc.isin(vs), "cat"] = k
D.loc[D.msc == "intergenic_variant", "cat"] = "intergenic"
dm = pd.get_dummies(D.cat, prefix="cat", dtype=float); D = pd.concat([D, dm], axis=1); CONF6 = BASE + ["log_exon"] + [c for c in dm.columns if c != "cat_intergenic"]
P("\n=== 재현: E6 (위치 보정) + 귀무 95번째 백분위 ===")
J["e6"] = {}
for c in CN:
    rb, nb, p, fp = rho_bar(f"S_{c}", CONF6); J["e6"][c] = dict(rho=rb, null95=float(np.quantile(nb, .95)), p=p)
    P(f"  {c:6s} ρ̄ {rb:+.4f} (귀무 95 % {np.quantile(nb, .95):+.4f}) 단측 p {p:.4f}")
# ---------- 오라클 ρ̄ (분석 E) ----------
P("\n=== 오라클 ρ̄ (기준점; 75개 좌위, 같은 공변량, 1,000회) ===")
PIP = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_pip.csv")])
ro = np.random.default_rng(20261107)
prep = []
for lc, g in D.groupby("locus", sort=False):
    Z = g[BASE].to_numpy(float); Z = Z[:, Z.std(0) > 0]; Zr = np.column_stack([np.ones(len(g))] + [stats.rankdata(z) for z in Z.T]); Zp = np.linalg.pinv(Zr)
    y = rres(g.chi2.to_numpy(), Z); y = y / np.linalg.norm(y)
    ix = pd.Series(np.arange(len(g)), index=g.atlas_variant.to_numpy())
    pp = PIP[(PIP.locus == lc) & PIP.cs.notna() & PIP.atlas_variant.isin(ix.index)]
    top = pp.sort_values("pip").groupby("cs").tail(1)
    prep.append(dict(lc=lc, n=len(g), Zr=Zr, Zp=Zp, y=y, i_top=ix.loc[top.atlas_variant].to_numpy(), w_top=top.pip.to_numpy(), i_cs=ix.loc[pp.atlas_variant].to_numpy(), w_cs=pp.pip.to_numpy()))
def rho_fast(s, d):
    r = stats.rankdata(s); r = r - d["Zr"] @ (d["Zp"] @ r); return float(r @ d["y"] / (np.linalg.norm(r) + 1e-12))
chk = np.mean([rho_fast(D.loc[D.locus == d["lc"], "S_발현"].to_numpy(), d) for d in prep]); P(f"  확인: 빠른 계산의 발현 ρ̄ {chk:+.4f} (위 E5a와 같아야 함)")
res = {"O1": [], "O2": []}
for r_ in range(1000):
    a1, a2 = [], []
    for d in prep:
        s = ro.random(d["n"]); s1 = s.copy(); s1[d["i_top"]] = 1 + d["w_top"]; a1.append(rho_fast(s1, d))
        s2 = s.copy(); s2[d["i_cs"]] = 1 + d["w_cs"]; a2.append(rho_fast(s2, d))
    res["O1"].append(np.mean(a1)); res["O2"].append(np.mean(a2))
J["oracle"] = {}
for k, lab in [("O1", "CS마다 PIP 최대 변이를 맨 위"), ("O2", "CS 구성원 전부를 PIP 순서로 맨 위")]:
    v = np.array(res[k]); J["oracle"][k] = dict(mean=float(v.mean()), lo=float(np.quantile(v, .025)), hi=float(np.quantile(v, .975)))
    P(f"  {k} ({lab}): ρ̄ 평균 {v.mean():+.4f} (95 % {np.quantile(v, .025):+.4f} ~ {np.quantile(v, .975):+.4f})")
J["oracle"]["n_cs_top"] = int(sum(len(d["i_top"]) for d in prep)); J["oracle"]["n_cs_members"] = int(sum(len(d["i_cs"]) for d in prep)); J["oracle"]["n_loci_with_cs"] = int(sum(len(d["i_top"]) > 0 for d in prep))
P(f"  CS 대표 {J['oracle']['n_cs_top']}개, CS 구성원 {J['oracle']['n_cs_members']}개, CS 있는 좌위 {J['oracle']['n_loci_with_cs']}")
# ---------- GTEx 확장 (분석 F, 기술) ----------
P("\n=== GTEx 확장: 원래 결합 모형(발현 + 스플라이싱 + MAF + log TSS)에 한 종류씩 더함 ===")
G = pd.read_parquet(X/"annot"/"gtex.parquet").merge(D[["atlas_variant"] + [f"S_{c}" for c in CN] + ["maf", "log_tss"]], on="atlas_variant")
G["Ye"], G["Ys"] = (G.n_eqtl > 0).astype(float), (G.n_sqtl > 0).astype(float); J["gtex"] = {"n": int(len(G))}
def fit(y, cols):
    Z = G[cols].apply(lambda v: (v - v.mean()) / v.std()); f = sm.Logit(G[y], sm.add_constant(Z)).fit(disp=0); ci = f.conf_int(); return f, ci
for y in ["Ye", "Ys"]:
    f, ci = fit(y, ["S_스플라이싱", "S_발현", "maf", "log_tss"])
    for c in ["발현", "스플라이싱"]:
        k = f"S_{c}"; J["gtex"][f"{y}|{c}|joint"] = dict(OR=float(np.exp(f.params[k])), lo=float(np.exp(ci.loc[k, 0])), hi=float(np.exp(ci.loc[k, 1])), p_one=float(stats.norm.sf(f.tvalues[k])), p_two=float(f.pvalues[k]))
    for c in ["조절", "단백질", "보존"]:
        k = f"S_{c}"; f2, ci2 = fit(y, ["S_스플라이싱", "S_발현", k, "maf", "log_tss"])
        J["gtex"][f"{y}|{c}|added"] = dict(OR=float(np.exp(f2.params[k])), lo=float(np.exp(ci2.loc[k, 0])), hi=float(np.exp(ci2.loc[k, 1])), p_one=float(stats.norm.sf(f2.tvalues[k])), p_two=float(f2.pvalues[k]))
    P(f"  {y}: " + " | ".join(f"{c} OR {J['gtex'][kk]['OR']:.2f} ({J['gtex'][kk]['lo']:.2f}–{J['gtex'][kk]['hi']:.2f}) 양측 p {J['gtex'][kk]['p_two']:.3f}"
                          for c in CN for kk in [f"{y}|{c}|joint", f"{y}|{c}|added"] if kk in J["gtex"]))
P("\n=== 기여도(attribution) 기반 종류 점수 vs 원 특성 종류 점수: 양성 대조 AUC ===")
A = pd.concat([pd.read_parquet(f) for f in sorted(X.glob("part_*.parquet"))], ignore_index=True).drop_duplicates("atlas_variant")
col = lambda f: f"fi_{f}" if f in ("MERGED_SPLICING", "ALPHAMISSENSE", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST", "CACTUS_241_WAY", "PHASTCONS_470_WAY") else f"fi_MAX_ABS_{f}"
Kab = np.column_stack([sum(np.abs(A[col(x)].astype(float).fillna(0)) for x in CLS[c]) for c in CN]); tot = Kab.sum(1)
SH = np.divide(Kab, tot[:, None], out=np.zeros_like(Kab), where=tot[:, None] > 0)
Aa = pd.DataFrame({"atlas_variant": A.atlas_variant.to_numpy(), "avi": A.avi.astype(float).to_numpy(), **{f"K_{c}": Kab[:, j] for j, c in enumerate(CN)}, **{f"SH_{c}": SH[:, j] for j, c in enumerate(CN)}})
D = D.merge(Aa, on="atlas_variant", how="left")
def auc(pos, neg): u = stats.mannwhitneyu(pos, neg, alternative="greater"); return float(u.statistic / (len(pos) * len(neg)))
ms = D.missense == 1; hasv = D.msc.notna()
genic = hasv & ~D.msc.isin(["intergenic_variant", "upstream_gene_variant", "downstream_gene_variant", "regulatory_region_variant", "TF_binding_site_variant"]); sp = genic & (D.splice == 1)
J["auc"] = dict(missense_raw=auc(D.loc[ms, "S_단백질"], D.loc[~ms & hasv, "S_단백질"]), missense_attr=auc(D.loc[ms, "K_단백질"], D.loc[~ms & hasv, "K_단백질"]),
                missense_attr_share=auc(D.loc[ms, "SH_단백질"], D.loc[~ms & hasv, "SH_단백질"]),
                splice_raw=auc(D.loc[sp, "S_스플라이싱"], D.loc[genic & (D.splice == 0), "S_스플라이싱"]), splice_attr=auc(D.loc[sp, "K_스플라이싱"], D.loc[genic & (D.splice == 0), "K_스플라이싱"]),
                splice_attr_share=auc(D.loc[sp, "SH_스플라이싱"], D.loc[genic & (D.splice == 0), "SH_스플라이싱"]), n_missense=int(ms.sum()), n_splice=int(sp.sum()))
P("  " + ", ".join(f"{k} {v:.3f}" if isinstance(v, float) else f"{k} {v}" for k, v in J["auc"].items()))
J["missense_protein_share"] = dict(median=float(D.loc[ms, "SH_단백질"].median()), q25=float(D.loc[ms, "SH_단백질"].quantile(.25)), q75=float(D.loc[ms, "SH_단백질"].quantile(.75)),
                                   frac_below_10=float((D.loc[ms, "SH_단백질"] < .10).mean()), frac_dom=float((D.loc[ms, [f"SH_{c}" for c in CN]].to_numpy().argmax(1) == CN.index("단백질")).mean()))
P(f"  미스센스 {int(ms.sum())}개에서 단백질 종류의 기여도 몫: 중앙 {J['missense_protein_share']['median']:.3f} (사분위 {J['missense_protein_share']['q25']:.3f}–{J['missense_protein_share']['q75']:.3f}); "
  f"10 % 미만 {J['missense_protein_share']['frac_below_10']:.0%}; 단백질이 최대 몫인 비율 {J['missense_protein_share']['frac_dom']:.0%}")
D["avi_pct"] = D.avi.rank(pct=True)
pr = D[D.variant_id == "rs1859788"].iloc[0]
J["pilra"] = dict(avi_pct=float(pr.avi_pct), share={c: float(pr[f"SH_{c}"]) for c in CN}, raw_pct={c: float(pr[f"S_{c}"]) for c in CN}, alphamissense=float(pr["mf_ALPHAMISSENSE"]))
P(f"  PILRA rs1859788: AVI 백분위 {pr.avi_pct:.3f}; 기여도 몫 " + ", ".join(f"{c} {pr[f'SH_{c}']:.3f}" for c in CN) + "; 원 특성 백분위 " + ", ".join(f"{c} {pr[f'S_{c}']:.3f}" for c in CN))
J["attr_share_mean"] = {c: float(D[f"SH_{c}"].mean()) for c in CN}
P("  평균 기여도 몫: " + ", ".join(f"{c} {v:.3f}" for c, v in J["attr_share_mean"].items()))
(OUT/"a01_matrix_oracle.txt").write_text("\n".join(log), encoding="utf-8")
(OUT/"a01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
print("완료")
