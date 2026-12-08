"""Outcome of each signal in the fine-mapping of the larger GWAS: the credible set that contains the
representative variant or a variant with r2 >= 0.8 to it, its size, effective number of candidates and
highest-PIP variant, and the category of the outcome.
Reads:  <data>/exp1j/s2_noproxy*/out_P0, exp1j/rep_r2.parquet, noproxy_analysis_snvs.parquet, work/s2*/out_P0;
        exp1h/results/h01_signals.csv, h01_loci.csv
Writes: results/j05_signals.csv, j05_loci.csv, j05_summary.txt, j05_numbers.json
Run:    python j05_classA_consistency.py
"""
import sys, json, re
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; ROOT = HERE.parent; H1 = ROOT/"exp1h"/"results"
DATA = Path("D:/AD_GWAS_Atlas_data"); W = DATA/"work"; EX = DATA/"exp1j"
LDFLAG = {"L006_chr11_60254k", "L028_chr16_30010k"}
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
SG = pd.read_csv(H1/"h01_signals.csv"); LT = pd.read_csv(H1/"h01_loci.csv"); NM = LT.set_index("locus").locus_name; prim = set(LT.primary_signal.dropna())
R2 = pd.read_parquet(EX/"rep_r2.parquet"); NS = pd.read_parquet(EX/"noproxy_analysis_snvs.parquet")
znew = NS.set_index("atlas_variant").z; rs_new = NS.set_index("atlas_variant").rs_id
CAT = ["일관된 A", "유지되나 넓어짐", "담는 CS 없음", "미수렴", "평가 불가"]

def load_run(wd):
    pip = pd.concat([pd.read_csv(f).assign(locus=f.name.replace("_pip.csv", "")) for f in (wd/"out_P0").glob("*_pip.csv")], ignore_index=True)
    lg = {}
    for line in (wd/"susie_log.txt").read_text(encoding="utf-8").splitlines():
        m = re.match(r"P0 (\S+): p=(\d+), CS (\d+), lambda ([\d.]+), converged (\w+)", line)
        if m: lg[m.group(1)] = dict(p=int(m.group(2)), n_cs=int(m.group(3)), lam=float(m.group(4)), converged=m.group(5) == "TRUE")
    assert len(lg) == 75 and pip.locus.nunique() == 75, (len(lg), pip.locus.nunique())
    return pip, lg

def evaluate(wd):
    pip, lg = load_run(wd); rows = []
    for lc, pl in pip.groupby("locus"):
        css = {}
        for cs, d in pl[pl.cs.notna()].groupby("cs"):
            w = d.pip.to_numpy() / d.pip.sum(); css[int(cs)] = dict(members=set(d.atlas_variant), neff=float(1 / (w ** 2).sum()), size=len(d), top=d.atlas_variant.iat[int(np.argmax(d.pip.to_numpy()))], top_pip=float(d.pip.max()))
        pv = pl.set_index("atlas_variant").pip
        for sg in SG[SG.locus == lc].itertuples():
            r2 = R2[R2.signal == sg.signal].set_index("atlas_variant").r2; prox = r2[r2 >= 0.8]
            rep_in = sg.rep in pv.index; conv = lg[lc]["converged"]
            chosen = None
            if len(prox):
                hit = [(c, v) for c, d in css.items() for v in d["members"] if v in prox.index]
                if hit:
                    own = [c for c, v in hit if v == sg.rep]
                    chosen = own[0] if own else max(hit, key=lambda cv: (float(prox[cv[1]]), float(pv[cv[1]])))[0]
            if not conv: cat = "미수렴"
            elif len(prox) == 0: cat = "평가 불가"
            elif chosen is None: cat = "담는 CS 없음"
            else: cat = "일관된 A" if css[chosen]["neff"] < 2 else "유지되나 넓어짐"
            c = css.get(chosen) if chosen is not None else None
            rows.append(dict(signal=sg.signal, locus=lc, locus_name=NM.get(lc, lc), cls_old=sg.cls, is_primary=sg.signal in prim, ld_flag=lc in LDFLAG, rep=sg.rep, rep_rsid=sg.rep_rsid,
                             n_cand_old=int(sg.n_cand), neff_old=float(sg.neff), rep_pip_old=float(sg.rep_pip), converged=conv, lam=lg[lc]["lam"], n_cs_locus_new=len(css),
                             rep_in_new=rep_in, n_proxy=int(len(prox)), category=cat, cs_new=chosen, cs_new_size=c["size"] if c else np.nan, cs_new_neff=c["neff"] if c else np.nan,
                             cs_new_has_rep=(sg.rep in c["members"]) if c else np.nan, cs_new_top=c["top"] if c else None, cs_new_top_rsid=rs_new.get(c["top"]) if c else None, cs_new_top_pip=c["top_pip"] if c else np.nan,
                             r2_top_rep=float(r2.get(c["top"], np.nan)) if c else np.nan, rep_pip_new=float(pv[sg.rep]) if rep_in else np.nan, rep_z_new=float(znew[sg.rep]) if rep_in else np.nan,
                             rep_chi2_old=float(sg.max_chi2) if False else np.nan))
    return pd.DataFrame(rows).drop(columns=["rep_chi2_old"]), pip, lg

T, pip, lg = evaluate(EX/"s2_noproxy"); T.to_csv(OUT/"j05_signals.csv", index=False)
def tab(x): return {c: int((x.category == c).sum()) for c in CAT}
def show(x, tag, jk):
    t = tab(x); P(f"  {tag:40s} n {len(x):2d} | " + ", ".join(f"{k} {v}" for k, v in t.items())); J[jk] = dict(n=int(len(x)), **t)

P("=== B2. 주 결과: 주 신호가 A인 22개 좌위 ===")
A1 = T[T.is_primary & (T.cls_old == "A")]; assert len(A1) == 22
show(A1, "주 신호 A (22)", "primary_A"); show(A1[~A1.ld_flag], "  LD 불일치 표시 좌위 제외", "primary_A_noflag")
for c in CAT:
    x = A1[A1.category == c]
    if len(x): P(f"    {c}: " + ", ".join(f"{r.locus_name}{'‡' if r.ld_flag else ''}" for r in x.itertuples()))
P("  신호별:")
for r in A1.sort_values("category", key=lambda s: s.map({c: i for i, c in enumerate(CAT)})).itertuples():
    P(f"    {r.locus_name:16s} {r.rep_rsid:12s} 원래 후보 {r.n_cand_old} (n_eff {r.neff_old:.2f}, PIP {r.rep_pip_old:.2f}) → {r.category:10s} | 새 CS 크기 {r.cs_new_size if r.cs_new_size == r.cs_new_size else '-'}, n_eff {r.cs_new_neff:.2f} | 대표 변이 새 PIP {r.rep_pip_new:.2f}, z {r.rep_z_new:+.1f} | 새 CS 최대 {r.cs_new_top_rsid} (PIP {r.cs_new_top_pip:.2f}, r² {r.r2_top_rep:.2f}) | 좌위 CS {r.n_cs_locus_new}개{'' if r.converged else ', 미수렴'}{' , λ 0.001' if r.lam > 0 else ''}")
P("\n=== 부: A 분류 신호 39개 전체, 그리고 분류별 ===")
A2 = T[T.cls_old == "A"]; assert len(A2) == 39
show(A2, "A 분류 신호 (39)", "all_A"); show(A2[~A2.ld_flag], "  LD 불일치 표시 좌위 제외", "all_A_noflag"); show(A2[~A2.is_primary], "  이차 신호인 A", "secondary_A")
for k in ["B", "C"]: show(T[T.cls_old == k], f"{k} 분류 신호", f"all_{k}")
show(T, "신호 95개 전체", "all_signals")
bc = T[T.cls_old.isin(["B", "C"])]; nar = bc[bc.category == "일관된 A"]
P(f"  원래 B·C였다가 새 자료에서 n_eff < 2로 좁혀진 신호 {len(nar)}/{len(bc)}: " + ", ".join(f"{r.locus_name}({r.cls_old}, 후보 {r.n_cand_old}→{int(r.cs_new_size)})" for r in nar.itertuples()))
J["BC_narrowed"] = dict(n=int(len(nar)), of=int(len(bc)), list=[f"{r.locus_name}|{r.signal.split('|')[1]}" for r in nar.itertuples()])

P("\n=== 기술: 좌위 75개 ===")
def krig(d, lc):
    f = d/"out_P0"/f"{lc}_krig.csv"; return int(pd.read_csv(f).outlier.sum()) if f.exists() else np.nan
lrows = []
for r in LT.itertuples():
    lc = r.locus; old_dir = W/"s2" if lc.startswith("L") else W/"s2_rep25"; pl = pip[pip.locus == lc]; ncs = int(pl.cs.dropna().nunique())
    ne = [float(1 / ((d.pip / d.pip.sum()) ** 2).sum()) for _, d in pl[pl.cs.notna()].groupby("cs")]
    lrows.append(dict(locus=lc, locus_name=r.locus_name, cls_old=r.cls, n_cs_old=int(r.n_signals), n_cs_new=ncs, n_cs_new_neff_lt2=int(sum(x < 2 for x in ne)), converged=lg[lc]["converged"], lam=lg[lc]["lam"], p_new=lg[lc]["p"],
                      krig_old=krig(old_dir, lc), krig_new=krig(EX/"s2_noproxy", lc), ld_flag=lc in LDFLAG, max_abs_z_new=float(NS[NS.locus == lc].z.abs().max())))
LO = pd.DataFrame(lrows); LO.to_csv(OUT/"j05_loci.csv", index=False)
nc = LO[~LO.converged]; lam = LO[LO.lam > 0]
P(f"  미수렴 좌위 {len(nc)}개: " + (", ".join(f"{r.locus_name}" for r in nc.itertuples()) or "없음") + f" | λ 0.001을 쓴 좌위 {len(lam)}개: " + (", ".join(lam.locus_name) or "없음"))
P(f"  CS 수(좌위 합): Bellenguez {int(LO.n_cs_old.sum())} → 새 자료 {int(LO.n_cs_new.sum())}; CS가 있는 좌위 {int((LO.n_cs_old > 0).sum())} → {int((LO.n_cs_new > 0).sum())}")
P(f"  kriging 이상치(좌위 합): Bellenguez {int(LO.krig_old.sum())} → 새 자료 {int(LO.krig_new.sum())}; 이상치가 있는 좌위 {int((LO.krig_old > 0).sum())} → {int((LO.krig_new > 0).sum())}")
Dl = LO[LO.cls_old == "D"]; got = Dl[Dl.n_cs_new > 0]
P(f"  CS가 없던 D 분류 {len(Dl)}곳 가운데 새 자료에서 CS가 생긴 곳 {len(got)}: " + ", ".join(f"{r.locus_name}(CS {r.n_cs_new}, n_eff<2 {r.n_cs_new_neff_lt2})" for r in got.itertuples()))
lost = LO[(LO.n_cs_old > 0) & (LO.n_cs_new == 0)]; P(f"  CS가 있다가 없어진 좌위 {len(lost)}: " + ", ".join(lost.locus_name))
J["loci"] = dict(nonconverged=list(nc.locus_name), lam_used=list(lam.locus_name), n_cs_old=int(LO.n_cs_old.sum()), n_cs_new=int(LO.n_cs_new.sum()), loci_cs_old=int((LO.n_cs_old > 0).sum()), loci_cs_new=int((LO.n_cs_new > 0).sum()),
                 krig_old=int(LO.krig_old.sum()), krig_new=int(LO.krig_new.sum()), D_with_cs=list(got.locus_name), lost_cs=list(lost.locus_name))

P("\n=== 점검: n을 환자 + 대조 수의 중앙값으로 바꾸면 ===")
T2, _, lg2 = evaluate(EX/"s2_noproxy_rawN"); mg = T.merge(T2[["signal", "category", "cs_new_neff"]], on="signal", suffixes=("", "_rawN")); ch = mg[mg.category != mg.category_rawN]
P(f"  판정이 달라지는 신호 {len(ch)}/95 (주 신호 A 22개 가운데 {int((ch.is_primary & (ch.cls_old == 'A')).sum())}); 수렴 여부가 달라지는 좌위 {sum(lg[k]['converged'] != lg2[k]['converged'] for k in lg)}")
for r in ch.itertuples(): P(f"    {r.locus_name} {r.signal.split('|')[1]} ({r.cls_old}): {r.category} → {r.category_rawN}")
J["rawN_changes"] = dict(n=int(len(ch)), primary_A=int((ch.is_primary & (ch.cls_old == "A")).sum()))
(OUT/"j05_summary.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j05_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
