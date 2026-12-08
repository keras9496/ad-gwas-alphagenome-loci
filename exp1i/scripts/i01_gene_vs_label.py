"""Agreement among the candidates of a signal on the predicted gene and on the predicted class, against
position-matched sets, with alternative definitions; comparison of the nearest and the top-ranked gene with
microglial eQTL genes and GTEx eQTL genes. Runs the preparation part of e08.
Reads:  exp1e/scripts/e08_entropy.py and its inputs; exp1h/results; <data>/exp1e/signed/, ref/
Writes: results/i01_signals.csv, i01_candidates.csv, i01_pairs_gtex.csv, i01_pairs_microglia.csv,
        i01_summary.txt, i01_numbers.json, i01_fig_gene_vs_label.png
Run:    python i01_gene_vs_label.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, sys, json, gzip, re, contextlib
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"
H1 = Path(__file__).resolve().parents[2]/"exp1h"/"results"
X = Path("D:/AD_GWAS_Atlas_data/exp1e")
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def fp(p): return f"{p:.3g}" if p >= 0.001 else f"{p:.1e}"

src = (E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e08_entropy.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== G1')], g)
D, CL, NC, TR, RAW, QD = g["D"], g["CL"], g["NC"], g["TR"], g["RAW"], g["Q"]
D = D.reset_index(drop=True)
TRC = TR.cls.map({c: i for i, c in enumerate(CL)}).to_numpy()
P(f"SNV {len(D):,}, 부류 {NC}개, 트랙 {len(TRC)}개")
CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv"); LN = pd.read_csv(H1/"h01_loci.csv")[["locus", "locus_name"]]
SG = SG.merge(LN, on="locus", how="left")
CA["lab_i"] = CA.label.map({c: i for i, c in enumerate(CL)}).astype(int)
S56 = SG[SG.neff >= 2].sort_values("signal").reset_index(drop=True)
P(f"신호 {len(SG)}개, n_eff ≥ 2 신호 {len(S56)}개 (B {int((S56.cls == 'B').sum())}, C {int((S56.cls == 'C').sum())}), 좌위 {S56.locus.nunique()}개")
J["n_signals_neff2"] = len(S56)

row_of = pd.Series(D.index.to_numpy(), index=D.atlas_variant.to_numpy())
LOC = {}
for lc, gd in D.groupby("locus", sort=False):
    LOC[lc] = dict(rows=gd.index.to_numpy(), pos=gd.pos.to_numpy(), ix=pd.Series(np.arange(len(gd)), index=gd.atlas_variant.to_numpy()))
def map_nodup(pos, newp):
    n = len(pos); used = np.zeros(n, bool); out = np.empty(len(newp), int); m = len(newp) + 2
    for j in np.argsort(newp, kind="stable"):
        x = newp[j]; i = np.searchsorted(pos, x); lo, hi = max(0, i - m), min(n, i + m)
        cand = np.arange(lo, hi); cand = cand[np.argsort(np.abs(pos[cand] - x), kind="stable")]; k = cand[~used[cand]][0]; used[k] = True; out[j] = k
    return out
def translate(pos, sel, R):
    span = pos[-1] - pos[0] + 1; base = sel.min(); rel = pos[sel] - pos[base]; off = R.integers(1, span)
    return map_nodup(pos, pos[0] + (pos[base] - pos[0] + off + rel) % span)
def modal(codes, w): return float(np.bincount(codes, weights=w).max())
def entropy(codes, w):
    p = np.bincount(codes, weights=w); p = p[p > 0] / p.sum(); return float(-(p * np.log(p)).sum())
def pair_agree(codes, w):
    s2 = float((w ** 2).sum()); W = np.bincount(codes, weights=w); return float(((W ** 2).sum() - s2) / (1 - s2))
def modal_frac(F, w): return float((w[:, None] * F).sum(0).max())

gtype, GREC, id2name = {}, [], {}
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if "\tgene\t" not in line: continue
        a = line.split("\t", 9)
        if a[2] != "gene": continue
        nm = re.search(r'gene_name "([^"]+)"', a[8]).group(1); gt = re.search(r'gene_type "([^"]+)"', a[8]).group(1); gid = re.search(r'gene_id "([^".]+)', a[8]).group(1)
        id2name[gid] = nm
        for key in (nm, gid):
            if gtype.get(key) != "protein_coding": gtype[key] = gt
        if gt == "protein_coding": GREC.append((a[0], int(a[3]), int(a[4]), a[6], nm))
G = pd.DataFrame(GREC, columns=["chrom", "start", "end", "strand", "name"]); G["tss"] = np.where(G.strand == "+", G.start, G.end)
P(f"GENCODE v46 단백질 암호화 유전자 기록 {len(G):,}개")
GBY = {c: d.reset_index(drop=True) for c, d in G.groupby("chrom")}
def nearest(chrom, pos):
    d = GBY[chrom]; dt = np.abs(d.tss.to_numpy() - pos)
    db = np.where((d.start.to_numpy() <= pos) & (pos <= d.end.to_numpy()), 0, np.minimum(np.abs(d.start.to_numpy() - pos), np.abs(d.end.to_numpy() - pos)))
    o_t = np.lexsort((d.name.to_numpy(), dt)); o_b = np.lexsort((d.name.to_numpy(), dt, db))
    return d.name.iat[o_t[0]], d.name.iat[o_b[0]]
W250 = 250_000; DENS = np.zeros(len(D))
for c, d in GBY.items():
    m = (D.atlas_variant.str.split(":").str[0] == c).to_numpy()
    if not m.any(): continue
    st, en = np.sort(d.start.to_numpy()), np.sort(d.end.to_numpy()); p = D.pos.to_numpy()[m]
    DENS[m] = np.searchsorted(st, p + W250, "right") - np.searchsorted(en, p - W250, "left")
P(f"유전자 밀도 지표(±250 kb 단백질 암호화 유전자 수): SNV 중앙 {np.median(DENS):.0f}")

M6 = pd.concat([pd.read_parquet(f) for f in sorted((X/"ct").glob("rna_meta_*.parquet"))]).drop_duplicates("atlas_variant").set_index("atlas_variant")
gany = M6.gene.reindex(D.atlas_variant).to_numpy().astype(object)
miss = pd.isna(gany); P(f"종류 무관 최대 효과 유전자: SNV {len(D):,} 중 없음 {int(miss.sum())}")
GCODE = np.empty(len(D), int); KG = {}
for lc, L in LOC.items():
    r = L["rows"]; gg = gany[r]; codes, uniq = pd.factorize(pd.Series(gg).fillna("__none__"))
    codes = codes.astype(int); none_ix = np.where(pd.isna(gg))[0]
    if len(none_ix): codes[none_ix] = codes.max() + 1 + np.arange(len(none_ix))
    GCODE[r] = codes; KG[lc] = int(pd.Series(gg).dropna().nunique())
LAB = D.lab.to_numpy().astype(int); KL = {lc: int(len(np.unique(LAB[L["rows"]]))) for lc, L in LOC.items()}
need = set(CA.atlas_variant); Qs, vv, gg = [], [], []
for f in sorted((X/"signed").glob("part_*.npz")):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(need))
    Qs.append(np.abs(z["Q"][keep].astype(np.float32))); vv.append(z["variant"][keep]); gg.append(z["gene"][keep])
SQ = np.vstack(Qs); SV = np.concatenate(vv); SGN = np.concatenate(gg)
P(f"부호 있는 예측: 후보 {len(set(SV)):,}/{len(need):,}, 변이–유전자 행 {len(SV):,}")
chk = pd.DataFrame(SQ).groupby(SV).max(); rr = row_of.loc[chk.index].to_numpy()
eq = np.isclose(chk.to_numpy(), QD[rr], atol=1e-3); P(f"트랙 순서 점검: (후보, 트랙) 일치율 {eq.mean():.4f}")
J["track_order_match"] = float(eq.mean())
if eq.mean() < 0.99: raise SystemExit("트랙 순서 불일치 — 멈춤")
pcmask = np.array([gtype.get(x) == "protein_coding" for x in SGN]); mx = SQ.max(1)
SDF = pd.DataFrame({"v": SV, "gene": SGN, "mx": mx, "pc": pcmask, "row": np.arange(len(SV))})
pcdf = SDF[SDF.pc]; top = pcdf.groupby("v").mx.transform("max"); tied = pcdf[pcdf.mx == top]
TIES = tied.groupby("v").gene.apply(lambda s: sorted(set(s))).to_dict()
CA["n_tied"] = CA.atlas_variant.map(lambda v: len(TIES.get(v, [])))
CA["pred_in_tied"] = [p in TIES.get(v, []) for v, p in zip(CA.atlas_variant, CA.pred_gene)]
P(f"동률(단백질 암호화 최대 효과 유전자 2개 이상): 후보 {(CA.n_tied >= 2).mean():.3f}; h01 예측 유전자가 동률 집합 안: {CA.pred_in_tied.mean():.3f}")
REF = [np.sort(RAW[:, k]) for k in range(NC)]; NREF = RAW.shape[0]
key_row = SDF.sort_values("mx").drop_duplicates(["v", "gene"], keep="last").set_index(["v", "gene"]).row.to_dict()
lab_gf = np.full(len(CA), -1)
for i, (v, gn) in enumerate(zip(CA.atlas_variant, CA.pred_gene)):
    rw = key_row.get((v, gn))
    if rw is None: continue
    rw = int(rw)
    c = np.array([SQ[rw, TRC == k].max() if (TRC == k).any() else 0.0 for k in range(NC)])
    pk = np.array([np.searchsorted(REF[k], c[k], "right") / NREF for k in range(NC)])
    cand = np.where(pk >= pk.max() - 1e-12, c, -np.inf); lab_gf[i] = int(cand.argmax())
CA["lab_gf"] = lab_gf; P(f"유전자 고정 이름표: 후보 {int((lab_gf >= 0).sum())}/{len(CA)}")
RAWLAB = np.zeros((len(CA), NC))
for i, v in enumerate(CA.atlas_variant):
    q = QD[row_of[v]]; t = np.where(q >= q.max() - 1e-9)[0]; RAWLAB[i] = np.bincount(TRC[t], minlength=NC) / len(t)
CA["raw_tied_tracks"] = [int(np.sum(QD[row_of[v]] >= QD[row_of[v]].max() - 1e-9)) for v in CA.atlas_variant]
CA["gene_any"] = M6.gene.reindex(CA.atlas_variant).to_numpy()
NT, NB = [], []
for v in CA.atlas_variant:
    ch, ps = v.split(":")[0], int(v.split(":")[1]); a, b = nearest(ch, ps); NT.append(a); NB.append(b)
CA["near_tss"], CA["near_body"] = NT, NB
ga_pc = CA.gene_any.map(lambda x: gtype.get(x) == "protein_coding")
P(f"후보: 종류 무관 최대 유전자 = h01 단백질 암호화 유전자 {(CA.gene_any == CA.pred_gene).mean():.3f}; 종류 무관 유전자가 단백질 암호화 {ga_pc.mean():.3f}")
J["frac_any_eq_pc"] = float((CA.gene_any == CA.pred_gene).mean())

rngN = np.random.default_rng(20261108); NPERM = 1000
rows, NUL = [], {}
for s in S56.itertuples():
    cc = CA[CA.signal == s.signal].reset_index(drop=True); L = LOC[s.locus]; sel = L["ix"].loc[cc.atlas_variant].to_numpy(); w = cc.w.to_numpy() / cc.w.sum()
    lab = LAB[L["rows"]]; gco = GCODE[L["rows"]]; den = DENS[L["rows"]]
    pc_codes = pd.factorize(cc.pred_gene.fillna("__none__"))[0]; lab_obs = lab[sel]
    o = dict(signal=s.signal, locus=s.locus, locus_name=s.locus_name, cls=s.cls, n_cand=len(cc), neff=s.neff,
             m_label=modal(lab_obs, w), m_gene_pc=modal(pc_codes, w), m_label_h01=s.m, m_gene_h01=s.pred_gene_share,
             m_gene_any=modal(gco[sel], w), PA_label=pair_agree(lab_obs, w), PA_gene_pc=pair_agree(pc_codes, w),
             H_label=entropy(lab_obs, w), H_gene_any=entropy(gco[sel], w), K_label=KL[s.locus], K_gene=KG[s.locus], dens_obs=float((w * den[sel]).sum()))
    genes = sorted({x for v in cc.atlas_variant for x in TIES.get(v, [])}); gi = {x: k for k, x in enumerate(genes)}
    F = np.zeros((len(cc), max(1, len(genes))))
    for i, v in enumerate(cc.atlas_variant):
        t = TIES.get(v, [])
        for x in t: F[i, gi[x]] = 1 / len(t)
    o["m_gene_tie"] = modal_frac(F, w)
    ci = CA.index[CA.signal == s.signal].to_numpy()
    o["m_label_raw"] = modal_frac(RAWLAB[ci], w); o["m_label_rawhard"] = modal(D.lab_raw.to_numpy()[L["rows"]][sel].astype(int), w)
    lg = CA.lab_gf.to_numpy()[ci]; ok = lg >= 0; o["m_label_gf"] = modal(lg[ok], w[ok] / w[ok].sum()) if ok.any() else np.nan
    o["m_near_tss"] = modal(pd.factorize(cc.near_tss)[0], w); o["m_near_body"] = modal(pd.factorize(cc.near_body)[0], w)
    o["m_gene_any_cand"] = modal(pd.factorize(cc.gene_any.fillna("__none__"))[0], w)
    Wm = np.outer(w, w); np.fill_diagonal(Wm, 0); same = pc_codes[:, None] == pc_codes[None, :]
    al = lab_obs[:, None] == lab_obs[None, :]; agf = (lg[:, None] == lg[None, :]) & ok[:, None] & ok[None, :]
    o["w_same_gene_pairs"] = float(Wm[same].sum()); o["w_diff_gene_pairs"] = float(Wm[~same].sum())
    o["agree_label_same_gene"] = float(Wm[same & al].sum() / Wm[same].sum()) if Wm[same].sum() > 0 else np.nan
    o["agree_label_diff_gene"] = float(Wm[~same & al].sum() / Wm[~same].sum()) if Wm[~same].sum() > 0 else np.nan
    o["agree_gf_same_gene"] = float(Wm[same & agf].sum() / Wm[same].sum()) if Wm[same].sum() > 0 else np.nan
    o["S_same_al"], o["S_same"], o["S_diff_al"], o["S_diff"], o["S_same_gf"] = float(Wm[same & al].sum()), float(Wm[same].sum()), float(Wm[~same & al].sum()), float(Wm[~same].sum()), float(Wm[same & agf].sum())
    mg, ml, hg, hl, dn = (np.empty(NPERM) for _ in range(5))
    for r in range(NPERM):
        s2 = translate(L["pos"], sel, rngN)
        mg[r] = modal(gco[s2], w); ml[r] = modal(lab[s2], w); hg[r] = entropy(gco[s2], w); hl[r] = entropy(lab[s2], w); dn[r] = float((w * den[s2]).sum())
    NUL[s.signal] = dict(mg=mg, ml=ml, hg=hg, hl=hl, dn=dn)
    o.update(null_m_gene_any=mg.mean(), sd_m_gene_any=mg.std(), null_m_label=ml.mean(), sd_m_label=ml.std(), null_H_gene=hg.mean(), null_H_label=hl.mean(), dens_null=dn.mean(),
             p_gene_any=(1 + (mg >= o["m_gene_any"]).sum()) / (NPERM + 1), p_label=(1 + (ml >= o["m_label"]).sum()) / (NPERM + 1))
    rows.append(o)
R = pd.DataFrame(rows)
R["d"] = R.m_gene_pc - R.m_label
R["z_gene"] = np.where(R.sd_m_gene_any > 0, (R.m_gene_any - R.null_m_gene_any) / R.sd_m_gene_any.replace(0, np.nan), np.nan)
R["z_label"] = np.where(R.sd_m_label > 0, (R.m_label - R.null_m_label) / R.sd_m_label.replace(0, np.nan), np.nan)
R["dH_gene"] = R.H_gene_any - R.null_H_gene; R["dH_label"] = R.H_label - R.null_H_label
R["dHn_gene"] = np.where(R.K_gene >= 2, R.dH_gene / np.log(R.K_gene.clip(lower=2)), np.nan); R["dHn_label"] = np.where(R.K_label >= 2, R.dH_label / np.log(R.K_label.clip(lower=2)), np.nan)
chk1 = np.allclose(R.m_label, R.m_label_h01) and np.allclose(R.m_gene_pc, R.m_gene_h01)
P(f"h01 값 재현(이름표 몫·유전자 몫): {chk1}"); J["h01_reproduced"] = bool(chk1)

P("\n=== T1 제목 검정: 유전자 몫(단백질 암호화) − 이름표 몫, n_eff ≥ 2 신호 ===")
w1 = stats.wilcoxon(R.d, alternative="greater"); Lm = R.groupby("locus").d.mean(); w1L = stats.wilcoxon(Lm, alternative="greater")
rngB = np.random.default_rng(20261110); locs = R.locus.unique(); byl = {l: R.d[R.locus == l].to_numpy() for l in locs}
bm = np.array([np.concatenate([byl[l] for l in rngB.choice(locs, len(locs))]).mean() for _ in range(10000)])
P(f"  신호 {len(R)}: 유전자 몫 중앙 {R.m_gene_pc.median():.3f}, 이름표 몫 중앙 {R.m_label.median():.3f}, d 중앙 {R.d.median():+.3f}, 평균 {R.d.mean():+.3f} (95% CI {np.percentile(bm, 2.5):+.3f} ~ {np.percentile(bm, 97.5):+.3f}, 좌위 재표집)")
P(f"  d > 0 신호 {int((R.d > 0).sum())}/{len(R)}; Wilcoxon 단측 P {fp(w1.pvalue)} | 좌위 {len(Lm)}개 평균 d > 0 {int((Lm > 0).sum())}, Wilcoxon 단측 P {fp(w1L.pvalue)}")
for c in ["B", "C"]:
    x = R[R.cls == c]; P(f"  {c} {len(x)}: 유전자 몫 중앙 {x.m_gene_pc.median():.3f}, 이름표 몫 중앙 {x.m_label.median():.3f}, d > 0 {int((x.d > 0).sum())}/{len(x)}")
R1 = (w1.pvalue < 0.05) and (w1L.pvalue < 0.05); P(f"  R1 (두 단위 모두 P < 0.05): {'충족' if R1 else '미충족'}")
J.update(T1_median_gene=R.m_gene_pc.median(), T1_median_label=R.m_label.median(), T1_median_d=R.d.median(), T1_mean_d=R.d.mean(), T1_ci=[np.percentile(bm, 2.5), np.percentile(bm, 97.5)],
         T1_n_pos=int((R.d > 0).sum()), T1_p_signal=w1.pvalue, T1_n_loci=len(Lm), T1_n_loci_pos=int((Lm > 0).sum()), T1_p_locus=w1L.pvalue, R1=bool(R1))

P("\n=== T2 위치 맞춤 귀무 (종류 무관 최대 효과 유전자, 1,000회, 유전자·이름표 같은 이동) ===")
mg = np.vstack([NUL[s]["mg"] for s in R.signal]); ml = np.vstack([NUL[s]["ml"] for s in R.signal])
def t2(mg, ml, label=""):
    og, ol = R.m_gene_any.mean(), R.m_label.mean(); ng, nl = mg.mean(0), ml.mean(0); G0 = (R.m_gene_any - R.m_label).mean(); Gn = (mg - ml).mean(0)
    pa = (1 + (ng >= og).sum()) / (len(ng) + 1); pb = (1 + (nl >= ol).sum()) / (len(nl) + 1); pc = (1 + (Gn >= G0).sum()) / (len(Gn) + 1)
    P(f"  {label}T2a 유전자: 관측 평균 {og:.3f} vs 귀무 {ng.mean():.3f}, P {fp(pa)} | T2b 이름표: {ol:.3f} vs {nl.mean():.3f}, P {fp(pb)} | T2c 간격: {G0:+.3f} vs {Gn.mean():+.3f}, P {fp(pc)}")
    return dict(obs_gene=og, null_gene=float(ng.mean()), p_gene=pa, obs_label=ol, null_label=float(nl.mean()), p_label=pb, gap=G0, null_gap=float(Gn.mean()), p_gap=pc)
T2 = t2(mg, ml); J["T2"] = T2
P(f"  신호별 위치 P < 0.05: 유전자 {int((R.p_gene_any < 0.05).sum())}/{len(R)}, 이름표 {int((R.p_label < 0.05).sum())}/{len(R)} (우연 기대 {0.05 * len(R):.1f})")
P(f"  중앙: 유전자 몫 관측 {R.m_gene_any.median():.3f} / 귀무 {R.null_m_gene_any.median():.3f}; 이름표 몫 관측 {R.m_label.median():.3f} / 귀무 {R.null_m_label.median():.3f}")
zz = R.dropna(subset=["z_gene", "z_label"]); wz = stats.wilcoxon(zz.z_gene, zz.z_label)
P(f"  (i) z 중앙: 유전자 {zz.z_gene.median():+.2f}, 이름표 {zz.z_label.median():+.2f} (신호 {len(zz)}; Wilcoxon 양측 P {fp(wz.pvalue)})")
hh = R.dropna(subset=["dHn_gene", "dHn_label"]); wh = stats.wilcoxon(hh.dHn_gene, hh.dHn_label); wh0 = stats.wilcoxon(R.dH_gene, R.dH_label)
P(f"  (ii) 엔트로피 초과 ΔH 중앙: 유전자 {R.dH_gene.median():+.3f}, 이름표 {R.dH_label.median():+.3f} (P {fp(wh0.pvalue)}); 정규화 ΔH/logK: {hh.dHn_gene.median():+.3f} vs {hh.dHn_label.median():+.3f} (P {fp(wh.pvalue)}); K 중앙 유전자 {R.K_gene.median():.0f}, 이름표 {R.K_label.median():.0f}")
ratio = R.dens_obs / R.dens_null; P(f"  (iii) 밀도 지표 관측/귀무 비 중앙 {ratio.median():.2f} (사분위 {ratio.quantile(.25):.2f}–{ratio.quantile(.75):.2f}); 관측 중앙 {R.dens_obs.median():.1f}, 귀무 중앙 {R.dens_null.median():.1f}")
dn = np.vstack([NUL[s]["dn"] for s in R.signal]); MK = 200
selk = np.sort(np.argsort(np.abs(dn - R.dens_obs.to_numpy()[:, None]), axis=1)[:, :MK], axis=1)
mgm = np.take_along_axis(mg, selk, 1); mlm = np.take_along_axis(ml, selk, 1); dnm = np.take_along_axis(dn, selk, 1)
pos_d = R.dens_obs.to_numpy() > 0
P(f"  (iv) 밀도 맞춤 귀무(신호마다 200회): 맞춘 귀무 밀도/관측 비 중앙 {np.median(dnm.mean(1)[pos_d] / R.dens_obs.to_numpy()[pos_d]):.2f} (관측 밀도 0인 신호 {int((~pos_d).sum())}개 제외: 맞춘 귀무 밀도 평균 {dnm.mean(1)[~pos_d].mean() if (~pos_d).any() else float('nan'):.2f})")
T2m = t2(mgm, mlm, "밀도 맞춤 "); J["T2_density_matched"] = T2m
J.update(T2_z_median_gene=zz.z_gene.median(), T2_z_median_label=zz.z_label.median(), T2_z_p=wz.pvalue, T2_dH_gene=R.dH_gene.median(), T2_dH_label=R.dH_label.median(), T2_dH_p=wh0.pvalue,
         T2_dHn_gene=hh.dHn_gene.median(), T2_dHn_label=hh.dHn_label.median(), T2_dHn_p=wh.pvalue, T2_density_ratio=ratio.median())
R2 = "위치 수준" if T2["p_gene"] >= 0.05 else "위치 이상"; R2c = "후보 고유 아님" if T2["p_gap"] >= 0.05 else "후보에서 더 큼"
P(f"  R2: 예측 유전자 일관성 = {R2}; R2c: 유전자–이름표 간격 = {R2c}"); J["R2"], J["R2c"] = R2, R2c

P("\n=== T3 측정 민감도 (n_eff ≥ 2 신호) ===")
def cmp(a, b, name):
    d = R[a] - R[b]; t = stats.wilcoxon(d.dropna(), alternative="greater")
    P(f"  {name}: {R[a].median():.3f} vs {R[b].median():.3f} | 중앙 d {d.median():+.3f}, d > 0 {int((d > 0).sum())}/{int(d.notna().sum())}, Wilcoxon 단측 P {fp(t.pvalue)}")
    return dict(gene=R[a].median(), label=R[b].median(), d=d.median(), n_pos=int((d > 0).sum()), p=t.pvalue)
J["T3a_pairwise"] = cmp("PA_gene_pc", "PA_label", "T3a 짝 일치 (유전자 대 이름표)")
J["T3b_tie_split"] = cmp("m_gene_tie", "m_label", "T3b 동률 분할 유전자 몫 대 이름표 몫")
J["T3c_uncalibrated"] = cmp("m_gene_pc", "m_label_raw", "T3c 유전자 몫 대 보정 없는 이름표 몫(동률 분할)")
P(f"     (참고) 보정 없는 이름표, 첫 트랙 동률 처리: 중앙 {R.m_label_rawhard.median():.3f}; 후보 중 최대 트랙 동률(2개 이상) {(CA.raw_tied_tracks >= 2).mean():.3f}")
J["T3e_any_type"] = cmp("m_gene_any", "m_label", "T3e 종류 무관 유전자 몫 대 이름표 몫")
J["T3d_gene_fixed"] = cmp("m_gene_pc", "m_label_gf", "T3d 유전자 몫 대 유전자 고정 이름표 몫")
P(f"     유전자 고정 이름표 몫 중앙 {R.m_label_gf.median():.3f} (주 이름표 {R.m_label.median():.3f}); 후보에서 유전자 고정 이름표 = 주 이름표 {(CA.lab_gf == CA.lab_i).mean():.3f}")
sa, sn = R.S_same.sum(), R.S_diff.sum()
P(f"  T3d 같은 예측 유전자 짝의 이름표 일치(PIP 가중 합산): 주 이름표 {R.S_same_al.sum() / sa:.3f}, 유전자 고정 이름표 {R.S_same_gf.sum() / sa:.3f} | 다른 유전자 짝: 주 이름표 {R.S_diff_al.sum() / sn:.3f}")
both = R.dropna(subset=["agree_label_same_gene", "agree_label_diff_gene"]); wsd = stats.wilcoxon(both.agree_label_same_gene, both.agree_label_diff_gene)
P(f"     신호별 중앙(두 짝 모두 있는 {len(both)}개): 같은 유전자 {both.agree_label_same_gene.median():.3f} vs 다른 유전자 {both.agree_label_diff_gene.median():.3f} (Wilcoxon 양측 P {fp(wsd.pvalue)}); 같은 유전자 짝의 가중치 비중 {sa / (sa + sn):.3f}")
J.update(T3d_same_gene_label_agree=R.S_same_al.sum() / sa, T3d_same_gene_gf_agree=R.S_same_gf.sum() / sa, T3d_diff_gene_label_agree=R.S_diff_al.sum() / sn,
         T3d_signal_median_same=both.agree_label_same_gene.median(), T3d_signal_median_diff=both.agree_label_diff_gene.median(), T3d_p=wsd.pvalue, T3d_n=len(both), T3d_same_weight_share=sa / (sa + sn))
dirs = {k: bool(J[k]["d"] > 0) for k in ["T3a_pairwise", "T3b_tie_split", "T3c_uncalibrated", "T3e_any_type"]}
R3 = all(dirs.values()); P(f"  R3 (T3a–c, e 모두 중앙 d > 0): {'충족' if R3 else '미충족'} {dirs}"); J["R3"] = bool(R3)

P("\n=== T4 가장 가까운 단백질 암호화 유전자 기준선 ===")
c56 = CA.signal.isin(R.signal); rep = CA.is_rep
for nm, msk in [("모든 후보", np.ones(len(CA), bool)), ("n_eff ≥ 2 신호의 후보", c56.to_numpy()), ("대표 변이(95개 신호)", rep.to_numpy())]:
    x = CA[msk]; P(f"  T4a {nm} {len(x):,}: 예측 유전자 = 가장 가까운(TSS) {(x.pred_gene == x.near_tss).mean():.3f}, (본체) {(x.pred_gene == x.near_body).mean():.3f}")
J["T4a_rep_tss"] = float((CA[rep].pred_gene == CA[rep].near_tss).mean()); J["T4a_rep_body"] = float((CA[rep].pred_gene == CA[rep].near_body).mean())
J["T4a_all_tss"] = float((CA.pred_gene == CA.near_tss).mean()); J["T4a_all_body"] = float((CA.pred_gene == CA.near_body).mean())
for k in ["m_near_tss", "m_near_body"]:
    t = stats.wilcoxon(R.m_gene_pc, R[k]); P(f"  T4b 최빈 몫: 예측 유전자 {R.m_gene_pc.median():.3f} vs {k} {R[k].median():.3f} (Wilcoxon 양측 P {fp(t.pvalue)})"); J[f"T4b_{k}"] = dict(median=R[k].median(), p=t.pvalue)
def mcnemar(a, b):
    b1 = int((a & ~b).sum()); c1 = int((~a & b).sum()); return (stats.binomtest(min(b1, c1), b1 + c1, 0.5).pvalue if b1 + c1 > 0 else 1.0), b1, c1
MC = pd.read_csv(H1/"h02_clusters.csv")
rep_av = CA.drop_duplicates("variant_id").set_index("variant_id").atlas_variant
MC["rep_av"] = MC.rep.astype(str) if MC.rep.astype(str).str.startswith("chr").all() else MC.rep_rsid.map(rep_av)
P(f"  미세아교 묶음 {len(MC)}행, 공유 후보 식별 {int(MC.rep_av.notna().sum())}")
MC["near_tss"], MC["near_body"] = zip(*[nearest(v.split(":")[0], int(v.split(":")[1])) if isinstance(v, str) else (None, None) for v in MC.rep_av])
MC["hit_pred"] = MC.rank_all == 1; MC["hit_tss"] = MC.near_tss == MC.egene; MC["hit_body"] = MC.near_body == MC.egene
MC.to_csv(OUT/"i01_pairs_microglia.csv", index=False)
for nm, x in [("Fujita 12쌍", MC[(MC.dataset == "Fujita") & MC.rank_all.notna()]), ("Fujita+MiGA 17쌍", MC[MC.rank_all.notna()]), ("19쌍 전체", MC)]:
    pt, b1, c1 = mcnemar(x.hit_pred.to_numpy(), x.hit_tss.to_numpy()); pb, b2, c2 = mcnemar(x.hit_pred.to_numpy(), x.hit_body.to_numpy())
    P(f"  T4c {nm}: 예측 1위 {int(x.hit_pred.sum())}, 가장 가까운 TSS {int(x.hit_tss.sum())}, 본체 {int(x.hit_body.sum())} | McNemar 예측 대 TSS P {fp(pt)} ({b1}:{c1}), 대 본체 P {fp(pb)} ({b2}:{c2})")
    J[f"T4c_{nm}"] = dict(n=len(x), pred=int(x.hit_pred.sum()), tss=int(x.hit_tss.sum()), body=int(x.hit_body.sum()), p_tss=pt, p_body=pb)
P("     " + "; ".join(f"{r.locus_name}/{r.egene}: 예측 {'○' if r.hit_pred else '×'} TSS {r.near_tss}{'○' if r.hit_tss else ''} 본체 {r.near_body}{'○' if r.hit_body else ''}" for r in MC[MC.rank_all.notna()].itertuples()))
GT = pd.read_csv(E1E/"results"/"e12_gtex"/"gtex_v8_cs_pip0.1_long.csv"); GT = GT[GT.qtl_type == "eQTL"].copy()
GT["gid"] = GT.gencode_id.astype(str).str.split(".").str[0]
GT["pc"] = [(gtype.get(i) == "protein_coding") or (gtype.get(s) == "protein_coding") for i, s in zip(GT.gid, GT.gene_symbol)]
GT = GT[GT.pc].copy(); GT["brain"] = GT.tissue.str.startswith("Brain_")
GT["gene_symbol"] = [id2name.get(i, s) for i, s in zip(GT.gid, GT.gene_symbol)]
P(f"  GTEx 단백질 암호화 eQTL 행 {len(GT):,} (뇌 {int(GT.brain.sum()):,}), 변이 {GT.atlas_variant.nunique()}")
SGc = SG.set_index("signal")
prs = []
for tis, gt in [("전 조직", GT), ("뇌 13부위", GT[GT.brain])]:
    eg = gt.groupby("atlas_variant").gene_symbol.apply(set)
    x = CA[CA.atlas_variant.isin(eg.index)].copy(); x["egenes"] = x.atlas_variant.map(eg)
    x["hit_pred"] = [p in e for p, e in zip(x.pred_gene, x.egenes)]; x["hit_tss"] = [p in e for p, e in zip(x.near_tss, x.egenes)]; x["hit_body"] = [p in e for p, e in zip(x.near_body, x.egenes)]
    x["neff"] = x.signal.map(SGc.neff); x["cls"] = x.signal.map(SGc.cls); x["tissue_set"] = tis
    prs.append(x.assign(egenes=x.egenes.map(lambda s: "; ".join(sorted(s)))))
    for unit in ["후보", "신호당 하나"]:
        y = x if unit == "후보" else x.sort_values("pip", ascending=False).drop_duplicates("signal")
        for nm, msk in [("95개 신호", np.ones(len(y), bool)), ("n_eff ≥ 2", (y.neff >= 2).to_numpy()), ("A 분류", (y.neff < 2).to_numpy())]:
            z = y[msk]
            if len(z) == 0: continue
            pt, b1, c1 = mcnemar(z.hit_pred.to_numpy(), z.hit_tss.to_numpy()); pb, b2, c2 = mcnemar(z.hit_pred.to_numpy(), z.hit_body.to_numpy())
            P(f"  T4d {tis} | {unit} | {nm} {len(z)}: 예측 {z.hit_pred.mean():.2f} ({int(z.hit_pred.sum())}), TSS {z.hit_tss.mean():.2f} ({int(z.hit_tss.sum())}), 본체 {z.hit_body.mean():.2f} ({int(z.hit_body.sum())}) | McNemar 대 TSS P {fp(pt)} ({b1}:{c1}), 대 본체 P {fp(pb)} ({b2}:{c2})")
            J[f"T4d_{tis}_{unit}_{nm}"] = dict(n=len(z), pred=int(z.hit_pred.sum()), tss=int(z.hit_tss.sum()), body=int(z.hit_body.sum()), p_tss=pt, p_body=pb)
pd.concat(prs).drop(columns=[]).to_csv(OUT/"i01_pairs_gtex.csv", index=False)
b = CA[CA.variant_id == "rs6733839"].iloc[0]
P(f"  BIN1 rs6733839: 예측 유전자 {b.pred_gene}, 가장 가까운(TSS) {b.near_tss}, (본체) {b.near_body}, 종류 무관 최대 {b.gene_any}")
J["BIN1"] = dict(pred=b.pred_gene, near_tss=b.near_tss, near_body=b.near_body, any=b.gene_any)
gx = J["T4d_전 조직_신호당 하나_95개 신호"]; mc = J["T4c_Fujita+MiGA 17쌍"]
def r4(d):
    best = max(d["tss"], d["body"]); pmin = d["p_tss"] if d["tss"] >= d["body"] else d["p_body"]
    if d["pred"] <= best: return "예측 ≤ 가장 가까운 유전자"
    return "예측 > 가장 가까운 유전자 (P < 0.05)" if pmin < 0.05 else "예측이 높지만 P ≥ 0.05 (비슷)"
P(f"  R4: GTEx 전 조직·신호당 하나 → {r4(gx)}; 미세아교 17쌍 → {r4(mc)}"); J["R4_gtex"], J["R4_microglia"] = r4(gx), r4(mc)

R.to_csv(OUT/"i01_signals.csv", index=False)
CA.drop(columns=[]).to_csv(OUT/"i01_candidates.csv", index=False)
(OUT/"i01_summary.txt").write_text("\n".join(log), encoding="utf-8")
(OUT/"i01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
col = {"B": "#0072B2", "C": "#E69F00"}
for c in ["B", "C"]:
    x = R[R.cls == c]; ax[0].scatter(x.m_label, x.m_gene_pc, s=14, color=col[c], label=f"class {c} ({len(x)})", edgecolor="white", linewidth=0.5)
ax[0].plot([0, 1], [0, 1], color="#888", lw=0.8, ls=":"); ax[0].set_xlim(0, 1.02); ax[0].set_ylim(0, 1.02)
ax[0].set_xlabel("Most-common predicted label share"); ax[0].set_ylabel("Most-common predicted gene share"); ax[0].legend(frameon=False, loc="lower right")
ax[0].set_title(f"a  {int((R.d > 0).sum())}/{len(R)} signals above the diagonal", loc="left", fontsize=8)
dg = R.m_gene_any - R.null_m_gene_any; dl = R.m_label - R.null_m_label
for i in range(len(R)): ax[1].plot([0, 1], [dl.iat[i], dg.iat[i]], color="#bbb", lw=0.5)
ax[1].scatter(np.zeros(len(R)), dl, s=10, color="#555"); ax[1].scatter(np.ones(len(R)), dg, s=10, color="#555")
ax[1].axhline(0, color="#888", lw=0.8, ls=":"); ax[1].set_xticks([0, 1]); ax[1].set_xticklabels(["Label", "Gene (any biotype)"]); ax[1].set_xlim(-0.4, 1.4)
ax[1].set_ylabel("Observed − position-matched share"); ax[1].set_title("b  Excess over position-matched sets", loc="left", fontsize=8)
fig.tight_layout(); fig.savefig(OUT/"i01_fig_gene_vs_label.png", dpi=200)
P("\n완료")
