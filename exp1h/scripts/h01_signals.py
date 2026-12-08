"""Signal-level table (one row for each 95% credible set): candidates, posterior weights, effective number of
candidates, representative variant, predicted classes and their weights against position-matched sets,
top-ranked gene, GTEx genes; and the overlap of candidates with fine-mapped brain cell-type eQTL credible
sets. Runs the preparation part of e08.
Reads:  exp1e/scripts/e08_entropy.py and its inputs; exp1e/results/e12_gtex/, e13_loci_s3/;
        results/h00_locus_names.csv; <data>/exp1e/signed/, exp1e/annot/vep.parquet, exp3s/raw/, ref/
Writes: results/h01_candidates.csv, h01_fungen_matches.csv, h01_signals.csv, h01_loci.csv, h01_summary.txt,
        h01_numbers.json
Run:    python h01_signals.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, sys, json, gzip, re, contextlib, glob
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e"); FG = Path("D:/AD_GWAS_Atlas_data/exp3s/raw/ADSP_FunGen_xQTL/v1")
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
src = (E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e08_entropy.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== G1')], g)
D, PIP, CL, NC, TR = g["D"], g["PIP"], g["CL"], g["NC"], g["TR"]
EN = {"뇌 조직": "brain tissue", "신경세포": "neurons", "교세포": "glia", "골수계": "myeloid", "림프계": "lymphoid", "혈액·면역 혼합": "mixed blood/immune",
      "간": "liver", "대사·내분비": "metabolic/endocrine", "혈관": "vascular", "근육·심장": "muscle/heart", "섬유아·중간엽": "fibroblast/mesenchymal", "상피·기타 장기": "epithelial/other"}
assert set(CL) == set(EN), CL
P(f"SNV {len(D):,}, 부류 {NC}개, CS 변이(중복 제거) {len(PIP):,}")
rng = np.random.default_rng(20261107)

K = ["atlas_variant", "variant_id", "ref", "alt", "effect_allele", "beta"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]]).drop_duplicates("atlas_variant").set_index("atlas_variant")
D = D.merge(A[["variant_id", "ref", "alt"]], left_on="atlas_variant", right_index=True, how="left")
VEP = pd.read_parquet(X/"annot"/"vep.parquet").set_index("atlas_variant")
CODING = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "splice_acceptor_variant", "splice_donor_variant"}
REG = pd.read_csv(OUT/"h00_locus_names.csv")
S1 = pd.read_csv(E1E/"results"/"e13_loci_s3"/"loci75_table_S3.csv")[["locus", "window_hg38"]]
REG = REG.merge(S1, on="locus")
GT = pd.read_csv(E1E/"results"/"e12_gtex"/"gtex_v8_cs_pip0.1_long.csv")

PIPd = PIP.merge(D[["atlas_variant", "locus"]].rename(columns={"locus": "locus_D"}), on="atlas_variant")
PIPd = PIPd[PIPd.locus == PIPd.locus_D].drop(columns="locus_D")
P(f"Atlas에 있는 CS 후보 {len(PIPd):,}개 (CS 변이 중 Atlas에 없는 것 {len(PIP) - len(PIPd)}개 제외)")
lab_of = D.set_index("atlas_variant")["lab"]; chi_of = D.set_index("atlas_variant")["chi2"]
LOC = {}
for lc, gd in D.groupby("locus", sort=False):
    LOC[lc] = dict(pos=gd.pos.to_numpy(), av=gd.atlas_variant.to_numpy(), lab=gd.lab.to_numpy().astype(int), ix=pd.Series(np.arange(len(gd)), index=gd.atlas_variant.to_numpy()),
                   lead=gd.atlas_variant.iat[int(np.argmax(gd.chi2.to_numpy()))])
def map_nodup(pos, newp):
    n = len(pos); used = np.zeros(n, bool); out = np.empty(len(newp), int); m = len(newp) + 2
    for j in np.argsort(newp, kind="stable"):
        x = newp[j]; i = np.searchsorted(pos, x); lo, hi = max(0, i - m), min(n, i + m)
        cand = np.arange(lo, hi); cand = cand[np.argsort(np.abs(pos[cand] - x), kind="stable")]; k = cand[~used[cand]][0]; used[k] = True; out[j] = k
    return out
def translate(pos, sel, R):
    span = pos[-1] - pos[0] + 1; base = sel.min(); rel = pos[sel] - pos[base]; off = R.integers(1, span)
    return map_nodup(pos, pos[0] + (pos[base] - pos[0] + off + rel) % span)
NPERM = 1000
sig_rows, cand_rows, null_S = [], [], {}
for (lc, cs), pp in PIPd.groupby(["locus", "cs"], sort=True):
    L = LOC[lc]; sel = L["ix"].loc[pp.atlas_variant].to_numpy(); w = pp.pip.to_numpy() / pp.pip.sum(); neff = 1 / (w ** 2).sum()
    lab = L["lab"][sel]; pi = np.bincount(lab, weights=w, minlength=NC); mk = int(pi.argmax()); m = float(pi.max())
    rep = L["lead"] if L["lead"] in set(pp.atlas_variant) else pp.atlas_variant.iat[int(np.argmax(pp.pip.to_numpy()))]
    k_rep = int(np.where(pp.atlas_variant.to_numpy() == rep)[0][0]); S = float(w[lab == lab[k_rep]].sum())
    cls = "A" if neff < 2 else ("B" if m >= 0.5 else "C")
    p_m = np.nan; S_null = None
    if neff >= 2:
        mn, sn = np.empty(NPERM), np.empty(NPERM)
        for r in range(NPERM):
            s2 = translate(L["pos"], sel, rng); l2 = L["lab"][s2]; pi2 = np.bincount(l2, weights=w, minlength=NC)
            mn[r] = pi2.max(); sn[r] = w[l2 == l2[k_rep]].sum()
        p_m = float((1 + (mn >= m).sum()) / (NPERM + 1)); null_S[(lc, cs)] = sn
    sid = f"{lc}|CS{int(cs)}"
    sig_rows.append(dict(signal=sid, locus=lc, cs=int(cs), n_cand=len(pp), neff=neff, max_pip=float(pp.pip.max()), rep=rep, rep_is_lead=rep == L["lead"],
                         rep_pip=float(pp.pip.iat[k_rep]), rep_label=CL[lab[k_rep]], modal_label=CL[mk], m=m, S_sig=S, cls=cls, p_pos_m=p_m,
                         labels_ge01="; ".join(f"{EN[CL[c]]} {pi[c]:.2f}" for c in np.argsort(-pi) if pi[c] >= 0.1),
                         max_chi2=float(chi_of.loc[pp.atlas_variant].max())))
    for j, v in enumerate(pp.atlas_variant): cand_rows.append(dict(signal=sid, locus=lc, cs=int(cs), atlas_variant=v, pip=float(pp.pip.iat[j]), w=float(w[j]), label=CL[lab[j]], is_rep=v == rep))
SG = pd.DataFrame(sig_rows); CA = pd.DataFrame(cand_rows)
CA = CA.merge(D[["atlas_variant", "variant_id", "chi2", "ref", "alt"]], on="atlas_variant", how="left")
P(f"신호 {len(SG)}개 (좌위 {SG.locus.nunique()}개), 후보 {len(CA):,}개; 분류 " + ", ".join(f"{k} {v}" for k, v in SG.cls.value_counts().sort_index().items()))

gtype = {}
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if "\tgene\t" not in line: continue
        a = line.split("\t", 9)
        if a[2] != "gene": continue
        nm = re.search(r'gene_name "([^"]+)"', a[8]).group(1); gt = re.search(r'gene_type "([^"]+)"', a[8]).group(1); gid = re.search(r'gene_id "([^".]+)', a[8]).group(1)
        for key in (nm, gid):
            if gtype.get(key) != "protein_coding": gtype[key] = gt
P(f"GENCODE v46 유전자 이름·ID {len(gtype):,}개")
need = set(CA.atlas_variant)
Qs, vv, gg = [], [], []
for f in sorted((X/"signed").glob("part_*.npz")):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(need))
    Qs.append(z["Q"][keep].astype(np.float32)); vv.append(z["variant"][keep]); gg.append(z["gene"][keep])
Q = np.vstack(Qs); vv = np.concatenate(vv); gg = np.concatenate(gg); mx = np.abs(Q).max(1)
G = pd.DataFrame({"atlas_variant": vv, "gene": gg, "maxabs": mx}); G["pc"] = G.gene.map(lambda x: gtype.get(x) == "protein_coding")
P(f"부호 있는 예측: 후보 {G.atlas_variant.nunique():,}/{len(need):,}개, 변이–유전자 쌍 {len(G):,}")
top_pc = G[G.pc].sort_values("maxabs", ascending=False).drop_duplicates("atlas_variant").set_index("atlas_variant")
CA["pred_gene"] = CA.atlas_variant.map(top_pc.gene); CA["pred_gene_maxabs"] = CA.atlas_variant.map(top_pc.maxabs)
pg = []
for sid, cc in CA.groupby("signal", sort=False):
    c2 = cc.dropna(subset=["pred_gene"])
    if len(c2) == 0: pg.append((sid, None, np.nan)); continue
    s = c2.groupby("pred_gene").w.sum() / cc.w.sum(); pg.append((sid, s.idxmax(), float(s.max())))
SG = SG.merge(pd.DataFrame(pg, columns=["signal", "pred_gene", "pred_gene_share"]), on="signal", how="left")

def gt_genes(avs, typ, k):
    d = GT[(GT.atlas_variant.isin(avs)) & (GT.qtl_type == typ)]
    if len(d) == 0: return ""
    c = d.groupby("gene_symbol").tissue.nunique().sort_values(ascending=False); return ", ".join(c.index[:k])
SG["gtex_eqtl_genes"] = [gt_genes(set(CA[CA.signal == s].atlas_variant), "eQTL", 3) for s in SG.signal]
SG["gtex_sqtl_genes"] = [gt_genes(set(CA[CA.signal == s].atlas_variant), "sQTL", 2) for s in SG.signal]
SG["gtex_queried"] = [bool((CA[CA.signal == s].pip >= 0.1).any()) for s in SG.signal]

SG["rep_rsid"] = SG.rep.map(A.variant_id); SG["rep_msc"] = SG.rep.map(VEP.msc); SG["rep_coding"] = SG.rep_msc.isin(CODING)

win = {}
for r in REG.itertuples():
    c, ab = r.window_hg38.split(":"); a, b = ab.split("-"); win.setdefault(c, []).append((int(a), int(b), r.locus))
COLS = ["#chrom", "chromEnd", "variant_id", "PIP", "ref", "alt", "target_gene_symbol", "target_ensembl_id", "conditional_effect", "cs_95", "non_ref_af"]
def load(pattern_dir, prefix, ctx, dataset):
    rows = []
    for c, ws in win.items():
        fs = glob.glob(str(pattern_dir/f"{prefix}.{ctx}.NGFGXQTL*_v1_{c[3:]}_snp_scfmAll.*.bed.gz"))
        assert len(fs) == 1, (ctx, c, fs)
        d = pd.read_csv(fs[0], sep="\t", usecols=COLS, dtype={"cs_95": str})
        d = d[d.cs_95.astype(str) != "0"]
        if len(d) == 0: continue
        keep = np.zeros(len(d), bool)
        for a, b, _ in ws: keep |= (d.chromEnd.to_numpy() >= a) & (d.chromEnd.to_numpy() <= b)
        rows.append(d[keep])
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=COLS)
    out["dataset"] = dataset; out["context"] = ctx; return out
FJ = FG/"ROSMAP_CUIMC1"/"snuc-eQTL"/"single_context_finemapping_all"/"bed3plus17_qtl"/"hg38"
MG = FG/"MiGA"/"eQTL"/"single_context_finemapping_all"/"bed3plus17_qtl"/"hg38"
F = pd.concat([load(FJ, "FunGenADv1.ROSMAP_CUIMC1.snuc-eQTL", ct, "Fujita") for ct in ["mic", "exc", "inh", "ast", "oli", "opc"]]
              + [load(MG, "FunGenADv1.MiGA.eQTL", f"mic_{rg}", "MiGA") for rg in ["MFG", "STG", "SVZ", "THA"]], ignore_index=True)
F["eqtl_cs"] = F.dataset + "|" + F.context + "|" + F.target_gene_symbol.astype(str) + "|" + F.cs_95.astype(str)
P(f"FunGen 95% CS 행(AD 창 안): " + ", ".join(f"{k} {v:,}" for k, v in F.groupby(["dataset", "context"]).size().items()))
Dk = D[["atlas_variant", "locus", "variant_id", "ref", "alt"]].copy(); Dk["chrom"] = Dk.atlas_variant.str.split(":").str[0]; Dk["pos1"] = Dk.atlas_variant.str.split(":").str[1].astype(int)
M = F.merge(Dk, left_on=["#chrom", "chromEnd"], right_on=["chrom", "pos1"], suffixes=("_fg", ""))
same = (M.ref_fg == M.ref) & (M.alt_fg == M.alt); swap = (M.ref_fg == M.alt) & (M.alt_fg == M.ref)
P(f"AD SNV와 위치가 같은 행 {len(M):,}: 대립유전자 같음 {int(same.sum()):,}, 뒤바뀜 {int(swap.sum()):,}, 불일치(제외) {int((~same & ~swap).sum()):,}")
M = M[same | swap].copy(); M["effect_alt_ad"] = np.where(same[same | swap], M.conditional_effect, -M.conditional_effect)
M = M.merge(CA[["atlas_variant", "signal", "pip", "w", "label"]], on="atlas_variant", how="left")
M["in_ad_cs"] = M.signal.notna()
M[["atlas_variant", "variant_id", "locus", "signal", "pip", "w", "label", "in_ad_cs", "dataset", "context", "target_gene_symbol", "target_ensembl_id", "eqtl_cs", "PIP",
   "conditional_effect", "effect_alt_ad", "non_ref_af"]].rename(columns={"PIP": "eqtl_pip", "pip": "ad_pip", "target_gene_symbol": "egene"}).to_csv(OUT/"h01_fungen_matches.csv", index=False)
Mc = M[M.in_ad_cs]
def eg(sig, ds, ctx_pred):
    d = Mc[(Mc.signal == sig) & (Mc.dataset == ds) & Mc.context.map(ctx_pred)]
    return ", ".join(d.sort_values("PIP", ascending=False).target_gene_symbol.astype(str).drop_duplicates()[:4])
SG["fujita_mic_egenes"] = [eg(s, "Fujita", lambda c: c == "mic") for s in SG.signal]
SG["fujita_other_egenes"] = [eg(s, "Fujita", lambda c: c != "mic") for s in SG.signal]
SG["miga_mic_egenes"] = [eg(s, "MiGA", lambda c: True) for s in SG.signal]
SG["n_cand_fujita_mic"] = [int(Mc[(Mc.signal == s) & (Mc.dataset == "Fujita") & (Mc.context == "mic")].atlas_variant.nunique()) for s in SG.signal]
P(f"Fujita 미세아교 CS와 후보를 공유하는 AD 신호 {int((SG.fujita_mic_egenes != '').sum())}개(좌위 {SG[SG.fujita_mic_egenes != ''].locus.nunique()}개); "
  f"MiGA {int((SG.miga_mic_egenes != '').sum())}개(좌위 {SG[SG.miga_mic_egenes != ''].locus.nunique()}개); Fujita 다른 세포형 {int((SG.fujita_other_egenes != '').sum())}개")

prim = SG.sort_values("max_chi2", ascending=False).drop_duplicates("locus").set_index("locus")
rows = []
for r in REG.itertuples():
    base = dict(locus=r.locus, locus_name=r.locus_name, name_source=r.name_source, name_flag_outside_window=r.any_entry_outside_window, set=r.set, index_rsid=r.index_rsid)
    if r.locus not in prim.index:
        rows.append({**base, "n_signals": 0, "cls": "D", "main_table": False}); continue
    p = prim.loc[r.locus]; others = SG[(SG.locus == r.locus) & (SG.signal != p.signal)]
    mic_any = bool((SG[SG.locus == r.locus].fujita_mic_egenes != "").any())
    rows.append({**base, "n_signals": int((SG.locus == r.locus).sum()), "cls": p.cls, "primary_signal": p.signal, "rep_rsid": p.rep_rsid, "rep_is_lead": p.rep_is_lead, "rep_pip": p.rep_pip,
                 "n_cand": p.n_cand, "neff": p.neff, "rep_msc": p.rep_msc, "rep_coding": p.rep_coding, "modal_label": EN[p.modal_label], "m": p.m, "rep_label": EN[p.rep_label], "S_sig": p.S_sig,
                 "p_pos_m": p.p_pos_m, "labels_ge01": p.labels_ge01, "pred_gene": p.pred_gene, "pred_gene_share": p.pred_gene_share,
                 "gtex_eqtl_genes": p.gtex_eqtl_genes, "gtex_sqtl_genes": p.gtex_sqtl_genes, "gtex_queried": p.gtex_queried,
                 "fujita_mic_egenes_locus": "; ".join(x for x in SG[SG.locus == r.locus].fujita_mic_egenes if x),
                 "miga_mic_egenes_locus": "; ".join(x for x in SG[SG.locus == r.locus].miga_mic_egenes if x),
                 "other_signals": ", ".join(sorted(others.cls)) if len(others) else "",
                 "main_table": bool(p.cls in ("A", "B") or mic_any)})
LT = pd.DataFrame(rows)
SG["modal_label_en"] = SG.modal_label.map(EN); SG["rep_label_en"] = SG.rep_label.map(EN)
CA["label_en"] = CA.label.map(EN)
CA.to_csv(OUT/"h01_candidates.csv", index=False); SG.to_csv(OUT/"h01_signals.csv", index=False); LT.to_csv(OUT/"h01_loci.csv", index=False)

P("\n=== 분류 ===")
P("  주 신호(좌위 75): " + ", ".join(f"{k} {v}" for k, v in LT.cls.value_counts().sort_index().items()))
P("  모든 신호: " + ", ".join(f"{k} {v}" for k, v in SG.cls.value_counts().sort_index().items()))
P(f"  main_table 좌위 {int(LT.main_table.sum())}개 (주 신호 A·B {int(LT.cls.isin(['A', 'B']).sum())}, 미세아교 공유 {int(LT.fujita_mic_egenes_locus.fillna('').ne('').sum())})")
J["cls_primary"] = LT.cls.value_counts().to_dict(); J["cls_all"] = SG.cls.value_counts().to_dict(); J["n_main_table"] = int(LT.main_table.sum())
P("\n=== 신호 단위 선도 지지 (neff ≥ 2, 위치 맞춤 1,000회, 대표를 함께 이동) ===")
ncs = SG.groupby("locus").size()
def sup(sub, tag):
    keys = [(r.locus, r.cs) for r in sub.itertuples()]; ob = 1 - sub.S_sig.to_numpy(); nul = 1 - np.vstack([null_S[k] for k in keys])
    T, Tn = ob.mean(), nul.mean(0); p = (1 + (Tn <= T).sum()) / (NPERM + 1); fr, frn = (ob >= 0.5).mean(), (nul >= 0.5).mean(0).mean()
    P(f"  {tag:28s} 신호 {len(sub):3d} | 다른 이름표 가중치 평균 {T:.3f} (위치 맞춤 {Tn.mean():.3f}; 단측 P {p:.3f}) | 절반 이상 {int((ob >= .5).sum())}/{len(sub)} ({fr:.0%}; 위치 맞춤 {frn:.0%})")
    return dict(n=len(sub), mean_other=float(T), null_mean=float(Tn.mean()), p_greater_support=float(p), n_half=int((ob >= .5).sum()), frac_half=float(fr), null_frac_half=float(frn))
S2 = SG[SG.neff >= 2]
J["support_all"] = sup(S2, "모든 neff ≥ 2 신호")
J["support_single_cs_loci"] = sup(S2[S2.locus.map(ncs) == 1], "CS 하나인 좌위의 신호")
J["support_multi_cs_loci"] = sup(S2[S2.locus.map(ncs) > 1], "CS 여럿인 좌위의 신호")
J["support_primary"] = sup(S2[S2.signal.isin(LT.primary_signal.dropna())], "주 신호")
n2 = len(S2); k = int((S2.p_pos_m < 0.05).sum())
P(f"\n  위치 맞춤 P(m) < 0.05: {k}/{n2} (우연 기대 {0.05 * n2:.1f}); B 중 {int(((S2.cls == 'B') & (S2.p_pos_m < 0.05)).sum())}/{int((S2.cls == 'B').sum())}")
J["n_p05"] = k; J["n_neff2"] = n2; J["exp_p05"] = 0.05 * n2
P(f"  예측 유전자 몫 중앙 {S2.pred_gene_share.median():.2f} vs 이름표 몫 m 중앙 {S2.m.median():.2f} (neff ≥ 2 신호, 기술)")
J["median_pred_gene_share"] = float(S2.pred_gene_share.median()); J["median_m"] = float(S2.m.median())
P("\n=== 좌위 표(주 신호) ===")
for r in LT.itertuples():
    if r.cls == "D": P(f"  {r.locus:20s} {r.locus_name:22s} D"); continue
    P(f"  {r.locus:20s} {r.locus_name:22s} {r.cls} | {r.rep_rsid} PIP {r.rep_pip:.2f}{' (lead)' if r.rep_is_lead else ''} | 후보 {r.n_cand} neff {r.neff:.1f} | {r.modal_label} {r.m:.2f} | P {r.p_pos_m if r.p_pos_m == r.p_pos_m else float('nan'):.3f} | 예측 {r.pred_gene} | GTEx e {r.gtex_eqtl_genes} s {r.gtex_sqtl_genes} | mic {r.fujita_mic_egenes_locus} | MiGA {r.miga_mic_egenes_locus} | 다른 {r.other_signals} | {'main_table' if r.main_table else ''}")
(OUT/"h01_summary.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"h01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
