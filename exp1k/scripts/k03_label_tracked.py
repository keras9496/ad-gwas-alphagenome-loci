"""Predicted classes of AD candidates shared with eQTL credible sets of cell types that have RNA-seq tracks
(neurons, astrocytes): weighted share of the matching class among candidates shared with the cell type,
candidates shared only with other cell types and all other candidates, for all overlaps and for those
meeting the shared-variant criterion, with resampling of loci.
Reads:  exp1j/results/j01_pairs.csv, j01_variants.csv, j02_numbers.json; exp1h/results;
        exp1e/scripts/e07_celltype_tests.py (class rules); <data>/exp1e/ct/tracks_RNA_SEQ.csv
Writes: results/k03_labels.txt, k03_confusion.csv, k03_numbers.json
Run:    python k03_label_tracked.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, re
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent
H1 = ROOT/"exp1h"/"results"; J1 = ROOT/"exp1j"/"results"; E1E = ROOT/"exp1e"; X = Path("D:/AD_GWAS_Atlas_data/exp1e")
SEED = 20261116; NB = 10000
EN = {"간": "liver", "골수계": "myeloid", "교세포": "astrocyte/glioma", "근육·심장": "muscle/heart", "뇌 조직": "brain tissue", "대사·내분비": "metabolic/endocrine", "림프계": "lymphoid",
      "상피·기타 장기": "epithelial/other", "섬유아·중간엽": "fibroblast/mesenchymal", "신경세포": "neurons", "혈관": "vascular", "혈액·면역 혼합": "mixed blood/immune"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
rng = np.random.default_rng(SEED)
PR = pd.read_csv(J1/"j01_pairs.csv"); CV = pd.read_csv(J1/"j01_variants.csv"); CA = pd.read_csv(H1/"h01_candidates.csv"); NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name
JH = json.load(open(H1/"h02_numbers.json", encoding="utf-8")); J2 = json.load(open(J1/"j02_numbers.json", encoding="utf-8"))
assert set(CA.label) <= set(EN), set(CA.label) - set(EN)

src = (E1E/"scripts"/"e07_celltype_tests.py").read_text(encoding="utf-8"); g = {"re": re}; exec(src[src.index("CLASS_RULES = ["):src.index("TR = pd.read_csv")], g)
TR = pd.read_csv(X/"ct"/"tracks_RNA_SEQ.csv"); TR["cls"] = TR.biosample_name.astype(str).map(g["cls"])
P("=== 트랙 부류(RNA-seq 371트랙) ===")
for c in ["신경세포", "교세포", "뇌 조직", "골수계"]:
    t = TR[TR.cls == c]; P(f"  {EN[c]:18s} 트랙 {len(t):3d}개, 생체 시료 {t.biosample_name.nunique():3d}종: " + ", ".join(sorted(t.biosample_name.astype(str).unique())[:14]) + (" …" if t.biosample_name.nunique() > 14 else ""))
J["tracks"] = {EN[c]: int((TR.cls == c).sum()) for c in EN}

passing = set(map(tuple, PR[PR.pass_max][["signal", "eqtl_cs"]].to_numpy()))
CV["passing"] = [(s, e) in passing for s, e in zip(CV.signal, CV.eqtl_cs)]
fj = CV.dataset == "Fujita"
def vset(mask): return set(CV[mask].atlas_variant)
for c in EN: CA[f"is_{c}"] = (CA.label == c).astype(float)
def boot_diff(a_mask, b_mask, col):
    agg = []
    for lc, d in CA.groupby("locus"):
        a, b = d[a_mask.loc[d.index]], d[b_mask.loc[d.index]]; agg.append(((a.w * a[col]).sum(), a.w.sum(), (b.w * b[col]).sum(), b.w.sum()))
    Ag = np.array(agg); Ag = Ag[(Ag[:, 1] > 0) | (Ag[:, 3] > 0)]
    if Ag[:, 1].sum() == 0 or Ag[:, 3].sum() == 0: return None
    est = Ag[:, 0].sum() / Ag[:, 1].sum() - Ag[:, 2].sum() / Ag[:, 3].sum(); bs = []
    for _ in range(NB):
        s = Ag[rng.integers(0, len(Ag), len(Ag))]
        if s[:, 1].sum() > 0 and s[:, 3].sum() > 0: bs.append(s[:, 0].sum() / s[:, 1].sum() - s[:, 2].sum() / s[:, 3].sum())
    lo, hi = np.quantile(bs, [.025, .975]); return dict(diff=float(est), lo=float(lo), hi=float(hi), n_loci=int(len(Ag)), share_a=float(Ag[:, 0].sum() / Ag[:, 1].sum()), share_b=float(Ag[:, 2].sum() / Ag[:, 3].sum()),
                                                        n_a=int(a_mask.sum()), n_b=int(b_mask.sum()), sig_a=int(CA[a_mask].signal.nunique()), sig_b=int(CA[b_mask].signal.nunique()), loci_a=int(CA[a_mask].locus.nunique()))

P("\n=== 구현 점검: 같은 함수로 미세아교 ↔ 골수계 ===")
M0 = vset(fj & (CV.context == "mic")); O0 = vset(fj & (CV.context != "mic")) - M0
e0 = boot_diff(CA.atlas_variant.isin(M0), CA.atlas_variant.isin(O0), "is_골수계")
assert abs(e0["diff"] - JH["Q1"]["주: Fujita M − O|myeloid"]["diff"]) < 1e-12, (e0["diff"], JH["Q1"]["주: Fujita M − O|myeloid"]["diff"])
Mp = vset(fj & (CV.context == "mic") & CV.passing); e1 = boot_diff(CA.atlas_variant.isin(Mp), ~CA.atlas_variant.isin(Mp), "is_골수계"); ref = J2["A3"]["pass_max_M_rest|myeloid"]
assert abs(e1["diff"] - ref["diff"]) < 1e-12 and e1["n_a"] == ref["n_a"], (e1, ref)
P(f"  모든 겹침 M − O: {e0['share_a']:.3f} 대 {e0['share_b']:.3f} (Δ {e0['diff']:+.4f}) = exp1h Q1 | 기준 통과 M′ − 나머지: {e1['share_a']:.3f} 대 {e1['share_b']:.3f} (Δ {e1['diff']:+.4f}, 후보 {e1['n_a']}) = exp1j A3. 통과.")

TARGETS = [("뉴런", ["exc", "inh"], "신경세포"), ("성상세포", ["ast"], "교세포")]
RES = {}
P("\n=== L. 맞는 이름표의 몫 (무게 = AD 신호 안 w; 차이의 95% 구간은 좌위 재표집 10,000회) ===")
for xname, ctx, lab in TARGETS:
    CA["strict"] = CA[f"is_{lab}"]; CA["broad"] = CA[f"is_{lab}"] + CA["is_뇌 조직"]
    npair = PR[(PR.dataset == "Fujita") & PR.context.isin(ctx)]
    P(f"\n  [{xname} eQTL ↔ {EN[lab]}] 쌍 {len(npair)}개(신호 {npair.signal.nunique()}), 기준 통과 {int(npair.pass_max.sum())}쌍(신호 {npair[npair.pass_max].signal.nunique()})")
    for sname, sel in [("모든 겹침", np.ones(len(CV), bool)), ("기준 통과", CV.passing.to_numpy())]:
        F = vset(fj & CV.context.isin(ctx) & sel); O = vset(fj & ~CV.context.isin(ctx) & sel) - F
        fm = CA.atlas_variant.isin(F); om = CA.atlas_variant.isin(O)
        for cname, a, b in [("F − O", fm, om), ("F − 나머지", fm, ~fm)]:
            for crit, cn in [("strict", "엄격"), ("broad", "넓음")]:
                r = boot_diff(a, b, crit); RES[f"{xname}|{sname}|{cname}|{crit}"] = r
                if r is None: P(f"    {sname:6s} {cname:8s} {cn}: 한쪽 집합이 비어 계산할 수 없음 (F {int(a.sum())}, 비교 {int(b.sum())})"); continue
                P(f"    {sname:6s} {cname:8s} {cn}: {r['share_a']:.3f} 대 {r['share_b']:.3f} → Δ {r['diff']:+.3f} (95% 구간 {r['lo']:+.3f} ~ {r['hi']:+.3f}) | 후보 {r['n_a']} (신호 {r['sig_a']}, 좌위 {r['loci_a']}) 대 {r['n_b']} (신호 {r['sig_b']})")
J["L"] = RES

P("\n=== 기술 1. eQTL 세포형 × 예측 이름표의 w 가중 분포(%) ===")
labs = list(EN); rows = []
def dist(mask, tag, sname):
    d = CA[mask]
    if len(d) == 0: rows.append(dict(set=sname, celltype=tag, n_cand=0, n_signal=0)); return
    sh = d.groupby("label").w.sum() / d.w.sum(); rows.append(dict(set=sname, celltype=tag, n_cand=int(len(d)), n_signal=int(d.signal.nunique()), **{EN[c]: float(sh.get(c, 0.0)) for c in labs}))
for sname, sel in [("모든 겹침", np.ones(len(CV), bool)), ("기준 통과", CV.passing.to_numpy())]:
    for ct in ["mic", "exc", "inh", "ast", "oli", "opc", "mic_sorted"]: dist(CA.atlas_variant.isin(vset((CV.celltype == ct) & sel)), ct, sname)
    dist(CA.atlas_variant.isin(vset(fj & CV.context.isin(["exc", "inh"]) & sel)), "뉴런(exc+inh)", sname)
dist(np.ones(len(CA), bool), "AD 후보 전체", "기준값")
CF = pd.DataFrame(rows); CF.to_csv(OUT/"k03_confusion.csv", index=False)
show = ["neurons", "astrocyte/glioma", "brain tissue", "myeloid", "lymphoid", "mixed blood/immune", "liver"]
P("  " + f"{'집합':8s} {'세포형':14s} {'후보':>5s} {'신호':>4s} | " + " ".join(f"{c[:12]:>12s}" for c in show))
for r in CF.itertuples():
    vals = " ".join((f"{100 * CF.loc[r.Index, c]:12.1f}" if r.n_cand else f"{'-':>12s}") for c in show)
    P(f"  {r.set:8s} {r.celltype:14s} {r.n_cand:5d} {r.n_signal:4d} | {vals}")
P("  (열두 이름표 전체는 k03_confusion.csv)")

P("\n=== 기술 2. 기준을 넘은 뉴런·성상세포 쌍: 곱 최대 변이의 이름표와 곱 가중 최빈 이름표 ===")
lab = CA.drop_duplicates("atlas_variant").set_index("atlas_variant").label; CV["label_c"] = CV.atlas_variant.map(lab); aux = []
for xname, ctx, tl in TARGETS:
    for r in PR[(PR.dataset == "Fujita") & PR.context.isin(ctx) & PR.pass_max].sort_values("clpp_max", ascending=False).itertuples():
        d = CV[(CV.signal == r.signal) & (CV.eqtl_cs == r.eqtl_cs)]; sh = d.groupby("label_c").c.sum() / d.c.sum(); tlab = lab.get(r.top_variant)
        aux.append(dict(target=xname, locus_name=r.locus_name, egene=r.egene, context=r.context, clpp_max=float(r.clpp_max), n_shared=int(len(d)), top_rsid=r.top_rsid, top_label=EN.get(tlab, tlab),
                        modal_label=EN[sh.idxmax()], modal_share=float(sh.max()), strict_c_share=float(sh.get(tl, 0.0)), broad_c_share=float(sh.get(tl, 0.0) + sh.get("뇌 조직", 0.0)),
                        top_strict=bool(tlab == tl), top_broad=bool(tlab in (tl, "뇌 조직"))))
        P(f"  {xname:4s} {r.locus_name:16s} {r.egene:10s} {r.context:4s} CLPP {r.clpp_max:.2f} 공유 {len(d):2d} | 곱 최대 변이 {r.top_rsid:12s} 이름표 {EN.get(tlab, tlab):22s} | 곱 가중 최빈 {EN[sh.idxmax()]} {sh.max():.2f} | 맞는 이름표 몫(곱 가중) 엄격 {sh.get(tl, 0.0):.2f}, 넓음 {sh.get(tl, 0.0) + sh.get('뇌 조직', 0.0):.2f}")
AX = pd.DataFrame(aux)
for xname, _, tl in TARGETS:
    a = AX[AX.target == xname]
    P(f"  {xname}: 통과 쌍 {len(a)}개 가운데 곱 최대 변이의 이름표가 맞는 쌍 엄격 {int(a.top_strict.sum())}, 넓음 {int(a.top_broad.sum())}")
    J[f"aux_{xname}"] = dict(n_pairs=int(len(a)), top_strict=int(a.top_strict.sum()), top_broad=int(a.top_broad.sum()), pairs=a.drop(columns=["target"]).to_dict("records"))
base = CF[CF.set == "기준값"].iloc[0]; J["baseline"] = {c: float(base[c]) for c in EN.values()}
P(f"  기준값(AD 후보 전체, w 가중): neurons {base['neurons']:.3f}, astrocyte/glioma {base['astrocyte/glioma']:.3f}, brain tissue {base['brain tissue']:.3f}, myeloid {base['myeloid']:.3f}")
(OUT/"k03_labels.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"k03_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
