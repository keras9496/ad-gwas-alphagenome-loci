"""Observed direction of eQTL effects against the predicted direction: microglia (myeloid tracks), excitatory
and inhibitory neurons (neuron tracks), astrocytes (astrocyte/glioma tracks). Unit = signal, eQTL gene and
data set; variant = shared candidate with the largest AD PIP; predicted value = mean risk-allele-oriented
quantile of the gene over the tracks of the class.
Reads:  exp1h/results/h01_fungen_matches.csv, h02_clusters.csv, h01_loci.csv; exp1j/results/j01_pairs.csv;
        <data>/exp1e/signed/, exp1e/ct/tracks_RNA_SEQ.csv, work/*annot.parquet
Writes: results/part2/m07_direction_pairs.csv, m07_direction.txt, m07_numbers.json
Run:    python m07_direction_observed.py
"""
import sys, json, re
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}; P2 = RES/"part2"
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 200)
W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e"); E1E = ROOT/"exp1e"
src = (E1E/"scripts"/"e07_celltype_tests.py").read_text(encoding="utf-8"); g = {"re": re}; exec(src[src.index("CLASS_RULES = ["):src.index("TR = pd.read_csv")], g)
TR = pd.read_csv(X/"ct"/"tracks_RNA_SEQ.csv"); TR["cls"] = TR.biosample_name.astype(str).map(g["cls"])
MASK = {"myeloid": (TR.cls == "골수계").to_numpy(), "neurons": (TR.cls == "신경세포").to_numpy(), "astrocyte/glioma": (TR.cls == "교세포").to_numpy()}
P("트랙 수: " + ", ".join(f"{k} {int(v.sum())}" for k, v in MASK.items())); assert [int(v.sum()) for v in MASK.values()] == [6, 13, 5]
K = ["atlas_variant", "variant_id", "ref", "alt", "effect_allele", "beta"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]]).drop_duplicates("atlas_variant").set_index("atlas_variant")
A["s_risk"] = np.where(A.effect_allele == A.alt, np.sign(A.beta), np.where(A.effect_allele == A.ref, -np.sign(A.beta), np.nan))
FM = pd.read_csv(H1/"h01_fungen_matches.csv"); FC = FM[FM.in_ad_cs].copy(); NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name
PR = pd.read_csv(J1/"j01_pairs.csv"); passkey = set(zip(PR[PR.pass_max].signal, PR[PR.pass_max].egene, PR[PR.pass_max].celltype)); clpp = PR.groupby(["signal", "egene", "celltype"]).clpp_max.max().to_dict()
need = set(FC.atlas_variant) | {"chr11:86156833:A>G"}; Qs, vv, gg = [], [], []
import glob
for f in sorted(glob.glob(str(X/"signed"/"part_*.npz"))):
    z = np.load(f, allow_pickle=True); keep = np.isin(z["variant"], list(need)); Qs.append(z["Q"][keep].astype(np.float32)); vv.append(z["variant"][keep]); gg.append(z["gene"][keep])
Q = np.vstack(Qs); vv = np.concatenate(vv); gg = np.concatenate(gg)
IDX = pd.Series(np.arange(len(vv)), index=pd.MultiIndex.from_arrays([vv, gg])); IDX = IDX[~IDX.index.duplicated()]
DATA = [("microglia, single-nucleus", "Fujita", ["mic"], "mic", "myeloid", "myeloid proxy"), ("microglia, sorted", "MiGA", None, "mic_sorted", "myeloid", "myeloid proxy"),
        ("excitatory neurons", "Fujita", ["exc"], "exc", "neurons", "corresponding class"), ("inhibitory neurons", "Fujita", ["inh"], "inh", "neurons", "corresponding class"),
        ("astrocytes", "Fujita", ["ast"], "ast", "astrocyte/glioma", "corresponding class")]
rows = []
for name, ds, ctx, ct, cls, grp in DATA:
    d = FC[(FC.dataset == ds) & (FC.context.isin(ctx) if ctx else True)]
    for (sig, ge), dd in d.groupby(["signal", "egene"]):
        r = dd.sort_values(["ad_pip", "eqtl_pip"], ascending=False).iloc[0]; v = r.atlas_variant; s = A.s_risk.get(v, np.nan)
        q = float(Q[IDX[(v, ge)]][MASK[cls]].mean()) if (v, ge) in IDX.index else np.nan
        obs = float(np.sign(r.effect_alt_ad)); pred = float(np.sign(q)) if q == q else np.nan
        rows.append(dict(data=name, group=grp, celltype=ct, track_class=cls, signal=sig, locus=r.locus, locus_name=NM.get(r.locus, r.locus), egene=ge, rep=v, rep_rsid=r.variant_id, ad_pip=r.ad_pip, eqtl_pip=r.eqtl_pip,
                         passing=(sig, ge, ct) in passkey, clpp_max=clpp.get((sig, ge, ct), np.nan), q_alt=q, pred_risk=q * s if q == q else np.nan, obs_risk_sign=obs * s, concordant=(obs == pred) if (pred == pred and pred != 0 and obs != 0) else np.nan,
                         two_loci=r.locus in TWO))
D = pd.DataFrame(rows); D.to_csv(P2/"m07_direction_pairs.csv", index=False)
H = pd.read_csv(H1/"h02_clusters.csv"); m = D[D.group == "myeloid proxy"].merge(H[["dataset", "signal", "egene", "rep", "q_my_mean", "concordant"]].assign(data=lambda x: x.dataset.map({"Fujita": "microglia, single-nucleus", "MiGA": "microglia, sorted"})), on=["data", "signal", "egene"], suffixes=("", "_h02"))
ok = len(m) == len(H) and (m.rep == m.rep_h02).all() and np.allclose(m.q_alt.to_numpy(float), m.q_my_mean.to_numpy(float), atol=1e-6, equal_nan=True) and (m.concordant.fillna(-1).astype(float) == m.concordant_h02.fillna(-1).astype(float)).all()
P(f"점검: 미세아교 {len(m)}쌍의 변이, 골수계 평균값, 일치 여부가 exp1h(h02_clusters.csv)와 같음: {ok}"); J["reproduced_h02"] = bool(ok)
if not ok: raise SystemExit("미세아교의 저장값을 재현하지 못함 — 멈춤")
def cnt(d):
    d = d[d.concordant.notna()]; k, n = int(d.concordant.sum()), len(d); s = d[d.pred_risk.abs() >= 0.5]
    return dict(agree=k, n=n, p=(float(stats.binomtest(k, n, 0.5, alternative="greater").pvalue) if n else None), agree_strong=int(s.concordant.sum()), n_strong=len(s))
def fmt(o): return f"{o['agree']}/{o['n']}" + (f" (P {o['p']:.3f}; |예측값| ≥ 0.5인 쌍 {o['agree_strong']}/{o['n_strong']})" if o["n"] else "")
for basis, B in [("s83", D[~D.two_loci]), ("s95", D)]:
    P(f"\n=== [{basis}] 관측 방향과 예측 방향의 일치 (기준 통과 쌍 | 모든 겹침) ==="); O = {}
    for name in [x[0] for x in DATA]:
        d = B[B.data == name]; O[name] = dict(n_pairs=len(d), n_no_prediction=int(d.concordant.isna().sum()), passing=cnt(d[d.passing]), all=cnt(d))
        P(f"  {name:28s} 쌍 {len(d):2d} (예측 없음 {O[name]['n_no_prediction']}) | 통과 {fmt(O[name]['passing'])} | 전체 {fmt(O[name]['all'])}")
    for grp in ["myeloid proxy", "corresponding class"]:
        d = B[B.group == grp]; O[grp] = dict(passing=cnt(d[d.passing]), all=cnt(d)); P(f"  합 — {grp:22s} | 통과 {fmt(O[grp]['passing'])} | 전체 {fmt(O[grp]['all'])}")
    O["all data"] = dict(passing=cnt(B[B.passing]), all=cnt(B)); P(f"  합 — 모든 자료                  | 통과 {fmt(O['all data']['passing'])} | 전체 {fmt(O['all data']['all'])}")
    J[basis] = O
P("\n쌍별 값(위험 대립유전자 기준 예측값, 관측 방향):")
show = D[D.concordant.notna()].sort_values(["group", "data", "passing", "clpp_max"], ascending=[True, True, False, False])
P(show[["data", "locus_name", "egene", "rep_rsid", "passing", "clpp_max", "pred_risk", "obs_risk_sign", "concordant"]].round(3).to_string(index=False))
P("\nPICALM 신호의 두 후보(골수계 여섯 트랙, 위험 대립유전자 기준):")
pc = FC[(FC.signal == "L002_chr11_86156k|CS1") & (FC.egene == "PICALM") & (FC.dataset == "Fujita") & (FC.context == "mic")]; J["PICALM"] = {}
for r in pc.sort_values("ad_pip", ascending=False).itertuples():
    q = Q[IDX[(r.atlas_variant, "PICALM")]][MASK["myeloid"]] * A.s_risk[r.atlas_variant]; obs = np.sign(r.effect_alt_ad) * A.s_risk[r.atlas_variant]
    P(f"  {r.variant_id}: AD PIP {r.ad_pip:.4f}, eQTL PIP {r.eqtl_pip:.3f} | 예측 평균 {q.mean():+.3f} (트랙별 {', '.join(f'{x:+.2f}' for x in q)}) | 관측 {'높임' if obs > 0 else '낮춤'} | {'일치' if np.sign(q.mean()) == obs else '불일치'}")
    J["PICALM"][r.variant_id] = dict(ad_pip=float(r.ad_pip), eqtl_pip=float(r.eqtl_pip), pred_mean=float(q.mean()), n_negative_tracks=int((q < 0).sum()), obs_sign=float(obs))
P.save(P2/"m07_direction.txt"); (P2/"m07_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
