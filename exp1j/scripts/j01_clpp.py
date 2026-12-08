"""PIP product for each pair of an AD signal and a brain cell-type eQTL credible set: for each shared variant
the product of the AD PIP and the eQTL PIP, its maximum and sum over the pair (criterion 0.01), the same over
a wider set of variants, and the sign of the eQTL effect of the AD risk allele at the variant with the
largest product.
Reads:  exp1h/results/h01_fungen_matches.csv, h01_candidates.csv, h01_signals.csv, h01_loci.csv,
        h00_locus_names.csv; <data>/work/s2*/out_P0, exp3s/raw/
Writes: results/j01_variants.csv, j01_pairs.csv, j01_summary.txt, j01_numbers.json
Run:    python j01_clpp.py
"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, glob, re
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
H1 = HERE.parent/"exp1h"/"results"
W = Path("D:/AD_GWAS_Atlas_data/work"); FG = Path("D:/AD_GWAS_Atlas_data/exp3s/raw/ADSP_FunGen_xQTL/v1")
THR = 0.01
LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)

M = pd.read_csv(H1/"h01_fungen_matches.csv"); C = M[M.in_ad_cs].copy()
assert not C.duplicated(["signal", "eqtl_cs", "atlas_variant"]).any()
C["c"] = C.ad_pip * C.eqtl_pip
C["celltype"] = np.where(C.dataset == "Fujita", C.context, "mic_sorted")
C["cs95_id"] = C.eqtl_cs.str.split("|").str[3]
NM = pd.read_csv(H1/"h00_locus_names.csv").set_index("locus").locus_name
SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal"); LT = pd.read_csv(H1/"h01_loci.csv")
prim = set(LT.primary_signal.dropna())
P(f"공유 변이 행 {len(C):,} (변이 {C.atlas_variant.nunique():,}), 쌍 {C.groupby(['signal', 'eqtl_cs']).ngroups}, 신호 {C.signal.nunique()}, 좌위 {C.locus.nunique()}")
assert C.groupby(["signal", "eqtl_cs"]).ngroups == 68

K = ["atlas_variant", "variant_id", "ref", "alt", "effect_allele", "beta", "locus"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]]).drop_duplicates("atlas_variant")
A["chrom"] = A.atlas_variant.str.split(":").str[0]; A["pos1"] = A.atlas_variant.str.split(":").str[1].astype(int)
A["s_risk"] = np.where(A.effect_allele == A.alt, np.sign(A.beta), np.where(A.effect_allele == A.ref, -np.sign(A.beta), np.nan))
PIPall = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for d in [W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"] for f in d.glob("*_pip.csv")])
PIPall = PIPall.rename(columns={"pip": "ad_pip_all", "cs": "ad_cs"})[["locus", "atlas_variant", "ad_pip_all", "ad_cs"]]
assert not PIPall.duplicated(["locus", "atlas_variant"]).any()
AD = A.merge(PIPall, on=["locus", "atlas_variant"], how="inner")
s_risk = A.set_index("atlas_variant").s_risk

COLS = ["#chrom", "chromEnd", "PIP", "ref", "alt", "target_gene_symbol", "target_ensembl_id", "conditional_effect", "cs_95", "target_info"]
DIRS = {"Fujita": (FG/"ROSMAP_CUIMC1"/"snuc-eQTL"/"single_context_finemapping_all"/"bed3plus17_qtl"/"hg38", "FunGenADv1.ROSMAP_CUIMC1.snuc-eQTL"),
        "MiGA": (FG/"MiGA"/"eQTL"/"single_context_finemapping_all"/"bed3plus17_qtl"/"hg38", "FunGenADv1.MiGA.eQTL")}
cache = {}
def fg(dataset, context, chrom):
    k = (dataset, context, chrom)
    if k not in cache:
        d, pre = DIRS[dataset]; fs = glob.glob(str(d/f"{pre}.{context}.NGFGXQTL*_v1_{chrom[3:]}_snp_scfmAll.*.bed.gz"))
        assert len(fs) == 1, (k, fs)
        x = pd.read_csv(fs[0], sep="\t", usecols=COLS, dtype={"cs_95": str})
        x["qtl_beta"] = pd.to_numeric(x.target_info.str.extract(r"qtl_beta=([^;]+)")[0], errors="coerce")
        cache[k] = x.drop(columns="target_info")
    return cache[k]

rows = []
for (sig, ecs), d in C.groupby(["signal", "eqtl_cs"], sort=True):
    r0 = d.iloc[0]; lc = r0.locus; chrom = r0.atlas_variant.split(":")[0]; sig_cs = int(sig.split("|CS")[1])
    top = d.sort_values(["c", "ad_pip", "eqtl_pip", "atlas_variant"], ascending=[False, False, False, True]).iloc[0]
    old = d.sort_values(["ad_pip", "eqtl_pip", "atlas_variant"], ascending=[False, False, True]).iloc[0]
    f = fg(r0.dataset, r0.context, chrom); f = f[f.target_ensembl_id == r0.target_ensembl_id]
    m = f.merge(AD[AD.locus == lc], left_on=["#chrom", "chromEnd"], right_on=["chrom", "pos1"], suffixes=("_fg", ""))
    same = (m.ref_fg == m.ref) & (m.alt_fg == m.alt); swap = (m.ref_fg == m.alt) & (m.alt_fg == m.ref); m = m[same | swap].copy()
    in_e = m.cs_95 == r0.cs95_id; in_s = m.ad_cs == sig_cs
    core = m[in_e & in_s]
    chk = core.set_index("atlas_variant").eval("ad_pip_all * PIP").reindex(d.atlas_variant)
    assert chk.notna().all() and np.allclose(chk.to_numpy(), d.c.to_numpy(), rtol=1e-9, atol=1e-12), (sig, ecs)
    wide = m[((m.cs_95 == "0") | in_e) & (m.ad_cs.isna() | in_s)].copy(); wide["c"] = wide.ad_pip_all * wide.PIP
    wt = wide.sort_values("c", ascending=False).iloc[0]
    trow = core[core.atlas_variant == top.atlas_variant].iloc[0]
    sr = s_risk.get(top.atlas_variant, np.nan)
    rows.append(dict(signal=sig, locus=lc, locus_name=NM.get(lc, lc), signal_cls=SG.cls.get(sig), is_primary=sig in prim, ld_flag=lc in LDFLAG,
                     dataset=r0.dataset, context=r0.context, celltype=r0.celltype, egene=r0.egene, target_ensembl_id=r0.target_ensembl_id, eqtl_cs=ecs,
                     n_shared=len(d), n_ad_cs=int(SG.n_cand.get(sig)), clpp_max=float(d.c.max()), clpp_sum=float(d.c.sum()),
                     pass_max=bool(d.c.max() >= THR), pass_sum=bool(d.c.sum() >= THR),
                     top_variant=top.atlas_variant, top_rsid=top.variant_id, top_ad_pip=float(top.ad_pip), top_eqtl_pip=float(top.eqtl_pip),
                     rep_old=old.atlas_variant, rep_old_rsid=old.variant_id, rep_old_ad_pip=float(old.ad_pip), rep_old_eqtl_pip=float(old.eqtl_pip), top_is_rep_old=bool(top.atlas_variant == old.atlas_variant),
                     n_wide=len(wide), clpp_max_wide=float(wide.c.max()), clpp_sum_wide=float(wide.c.sum()), wide_top_variant=wt.atlas_variant, wide_top_in_core=bool(wt.atlas_variant in set(d.atlas_variant)),
                     pass_max_wide=bool(wide.c.max() >= THR), pass_sum_wide=bool(wide.c.sum() >= THR),
                     top_cond_effect_alt_ad=float(top.effect_alt_ad), top_s_risk=float(sr) if sr == sr else np.nan,
                     top_risk_effect_sign=float(np.sign(top.effect_alt_ad) * sr) if sr == sr else np.nan,
                     top_cond_effect_file=float(trow.conditional_effect), top_qtl_beta_file=float(trow.qtl_beta) if trow.qtl_beta == trow.qtl_beta else np.nan,
                     top_sign_agree=(bool(np.sign(trow.conditional_effect) == np.sign(trow.qtl_beta)) if trow.qtl_beta == trow.qtl_beta and trow.qtl_beta != 0 and trow.conditional_effect != 0 else np.nan)))
PR = pd.DataFrame(rows)
C.drop(columns=["cs95_id"]).to_csv(OUT/"j01_variants.csv", index=False); PR.to_csv(OUT/"j01_pairs.csv", index=False)
P("구현 점검: 파일에서 다시 만든 68쌍의 공유 변이 곱이 exp1h 표의 값과 모두 같다.")

P(f"\n=== A1. 기준 {THR}: 주 = CLPP_max, 부 = CLPP_sum ===")
P(f"  통과 쌍: 주 {int(PR.pass_max.sum())}/68, 부 {int(PR.pass_sum.sum())}/68 | 주만 통과 {int((PR.pass_max & ~PR.pass_sum).sum())}, 부만 통과 {int((~PR.pass_max & PR.pass_sum).sum())}")
order = ["mic", "exc", "inh", "ast", "oli", "opc", "mic_sorted"]
for ct in order:
    x = PR[PR.celltype == ct]
    P(f"  {ct:10s} 쌍 {len(x):2d} (신호 {x.signal.nunique():2d}, 좌위 {x.locus.nunique():2d}) | 주 통과 {int(x.pass_max.sum()):2d} (신호 {x[x.pass_max].signal.nunique():2d}, 좌위 {x[x.pass_max].locus.nunique():2d}) | 부 통과 {int(x.pass_sum.sum()):2d}")
pm = PR[PR.pass_max]; ps = PR[PR.pass_sum]
P(f"  통과 쌍이 있는 신호: 주 {pm.signal.nunique()}/30 (좌위 {pm.locus.nunique()}/29), 부 {ps.signal.nunique()}/30 (좌위 {ps.locus.nunique()}/29)")
sn = PR[PR.dataset == "Fujita"]; P(f"  단일핵만: 쌍 {len(sn)}, 주 통과 {int(sn.pass_max.sum())} (신호 {sn[sn.pass_max].signal.nunique()}/{sn.signal.nunique()}, 좌위 {sn[sn.pass_max].locus.nunique()}/{sn.locus.nunique()})")
P(f"  CLPP_max 분포: 중앙 {PR.clpp_max.median():.4f}, 사분위 {PR.clpp_max.quantile(.25):.4f}–{PR.clpp_max.quantile(.75):.4f}, ≥ 0.1 {int((PR.clpp_max >= .1).sum())}, ≥ 0.5 {int((PR.clpp_max >= .5).sum())}, < 0.001 {int((PR.clpp_max < .001).sum())}")
P(f"  곱 최대 변이 = 기존 대표 공유 변이(AD PIP 최대): {int(PR.top_is_rep_old.sum())}/68")
J["n_pairs"] = 68; J["pass_max"] = int(PR.pass_max.sum()); J["pass_sum"] = int(PR.pass_sum.sum())
J["by_celltype"] = {ct: dict(n=int((PR.celltype == ct).sum()), pass_max=int(PR[PR.celltype == ct].pass_max.sum()), pass_sum=int(PR[PR.celltype == ct].pass_sum.sum()),
                             signals=int(PR[PR.celltype == ct].signal.nunique()), signals_pass_max=int(PR[(PR.celltype == ct) & PR.pass_max].signal.nunique()),
                             loci=int(PR[PR.celltype == ct].locus.nunique()), loci_pass_max=int(PR[(PR.celltype == ct) & PR.pass_max].locus.nunique())) for ct in order}
J["signals_pass_max"] = int(pm.signal.nunique()); J["loci_pass_max"] = int(pm.locus.nunique()); J["signals_pass_sum"] = int(ps.signal.nunique()); J["loci_pass_sum"] = int(ps.locus.nunique())
J["top_is_rep_old"] = int(PR.top_is_rep_old.sum())
P("\n=== 넓은 집합 점검(신뢰 집합 밖 변이 포함) ===")
ch_m = PR[PR.pass_max != PR.pass_max_wide]; ch_s = PR[PR.pass_sum != PR.pass_sum_wide]
P(f"  주 기준 통과 여부가 바뀌는 쌍 {len(ch_m)}, 부 기준 {len(ch_s)} | 넓은 집합의 곱 최대 변이가 공유 집합 밖인 쌍 {int((~PR.wide_top_in_core).sum())}")
for r in pd.concat([ch_m, ch_s]).drop_duplicates(["signal", "eqtl_cs"]).itertuples():
    P(f"    {r.locus_name} {r.signal.split('|')[1]} {r.celltype} {r.egene}: 공유 max {r.clpp_max:.4f} sum {r.clpp_sum:.4f} → 넓은 max {r.clpp_max_wide:.4f} sum {r.clpp_sum_wide:.4f}")
J["wide_changes_max"] = int(len(ch_m)); J["wide_changes_sum"] = int(len(ch_s))
P("\n=== 68쌍 (CLPP_max 큰 순) ===")
for r in PR.sort_values("clpp_max", ascending=False).itertuples():
    flag = ("주" if r.pass_max else "  ") + ("부" if r.pass_sum else "  ")
    P(f"  {flag} {r.locus_name:18s} {r.signal.split('|')[1]:4s} {r.signal_cls} {'주신호' if r.is_primary else '이차  '} {r.celltype:10s} {r.egene:12s} 공유 {r.n_shared:4d}/{r.n_ad_cs:4d} | max {r.clpp_max:.4f} sum {r.clpp_sum:.4f} | {r.top_rsid} AD {r.top_ad_pip:.3f} eQTL {r.top_eqtl_pip:.3f}{' ‡' if r.ld_flag else ''}")
(OUT/"j01_summary.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
