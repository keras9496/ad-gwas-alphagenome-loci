"""Counts from stored tables, for the 83 analysed signals and for all 95 credible sets: regions and convergence,
signals and candidates, effective numbers of candidates, eQTL overlaps, outcomes in the larger GWAS.
Reads:  exp1h/results/h01_signals.csv, h01_loci.csv; exp1j/results/j05_signals.csv, j01_pairs.csv;
        exp1k/results/k04_gtex_signals.csv; results/l01_fits.csv
Writes: results/part2/m04_counts.txt, m04_numbers.json
Run:    python m04_counts.py
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}; P2 = RES/"part2"; P2.mkdir(exist_ok=True)
SG = pd.read_csv(H1/"h01_signals.csv"); LT = pd.read_csv(H1/"h01_loci.csv"); F = pd.read_csv(RES/"l01_fits.csv")
prim = set(LT.primary_signal.dropna())
def two(s): return s.astype(str).str.startswith(tuple(x.split("_")[0] + "_" for x in TWO))

P("=== A. 신호, 후보, 영역 ===")
for tag, S in [("s83", SG[~SG.locus.isin(TWO)]), ("s95", SG)]:
    d = dict(n_signals=len(S), n_regions_with_signal=int(S.locus.nunique()), n_candidates=int(S.n_cand.sum()), n_lt2=int((S.neff < 2).sum()), n_ge2=int((S.neff >= 2).sum()),
             n_primary_lt2=int(((S.neff < 2) & S.signal.isin(prim)).sum()), n_primary_ge2=int(((S.neff >= 2) & S.signal.isin(prim)).sum()), n_secondary=int((~S.signal.isin(prim)).sum()),
             median_ncand_ge2=float(S[S.neff >= 2].n_cand.median()), median_neff_ge2=float(S[S.neff >= 2].neff.median()), n_single_candidate=int((S.n_cand == 1).sum()),
             n_rep_is_lead=int(S.rep_is_lead.sum()), n_loci_one_cs=int((S.groupby("locus").size() == 1).sum()), n_loci_multi_cs=int((S.groupby("locus").size() > 1).sum()),
             n_signals_in_multi_cs_loci=int(S.locus.map(S.groupby("locus").size()).gt(1).sum()), n_ge2_in_multi_cs_loci=int(((S.neff >= 2) & S.locus.map(S.groupby("locus").size()).gt(1)).sum()))
    J[tag] = d; P(f"[{tag}] " + ", ".join(f"{k} {v}" for k, v in d.items()))
P(f"영역 75개: 신뢰 집합 있음 {int((F.n_cs > 0).sum())}, 없음 {int((F.n_cs == 0).sum())}; 수렴하지 않음 {int((~F.converged).sum())} → 분석한 신호가 있는 영역 {J['s83']['n_regions_with_signal']}, 없는 영역 {75 - J['s83']['n_regions_with_signal']}")
J["regions"] = dict(n=75, with_cs=int((F.n_cs > 0).sum()), without_cs=int((F.n_cs == 0).sum()), not_converged=int((~F.converged).sum()), converged=int(F.converged.sum()),
                    niter_median=float(F[F.converged].niter.median()), niter_max=int(F[F.converged].niter.max()))
x = SG[SG.locus.isin(TWO)]; P(f"두 영역의 신호 {len(x)}개: 유효 후보 2 미만 {int((x.neff < 2).sum())}, 2 이상 {int((x.neff >= 2).sum())}, 후보 하나짜리 {int((x.n_cand == 1).sum())}, 주 신호 가운데 2 미만 {int(((x.neff < 2) & x.signal.isin(prim)).sum())}")

P("\n=== B. 더 큰 GWAS에서의 결과 분류 (j05) ===")
G = pd.read_csv(J1/"j05_signals.csv"); assert len(G) == 95
G["lt2"] = G.neff_old < 2
for tag, S in [("s83", G[~G.locus.isin(TWO)]), ("s95", G)]:
    o = {}
    for nm, d in [("ge2", S[~S.lt2]), ("lt2", S[S.lt2]), ("primary_lt2", S[S.lt2 & S.is_primary]), ("all", S)]:
        o[nm] = dict(n=len(d), **{str(k): int(v) for k, v in d.category.value_counts().items()})
        P(f"[{tag}] {nm:12s} n {len(d):3d} | " + ", ".join(f"{k} {v}" for k, v in d.category.value_counts().items()))
    J[f"larger_{tag}"] = o
P("  분류 이름: " + "; ".join(sorted(G.category.unique())))
P("  두 영역의 신호가 받은 분류: " + ", ".join(f"{k} {v}" for k, v in G[G.locus.isin(TWO)].category.value_counts().items()))

P("\n=== D. 뇌 세포형 eQTL 신뢰 집합과의 겹침 (j01) ===")
PR = pd.read_csv(J1/"j01_pairs.csv"); assert len(PR) == 68
for tag, S in [("s83", PR[~PR.locus.isin(TWO)]), ("s95", PR)]:
    b = pd.cut(S.clpp_max, [-1, 0.001, 0.01, 0.1, 2], right=False, labels=["<0.001", "0.001-0.01", "0.01-0.1", ">=0.1"]).value_counts().sort_index()
    ps = S[S.pass_max]; p1 = S[S.clpp_max >= 0.1]
    by = S.groupby("celltype").agg(n=("pass_max", "size"), passed=("pass_max", "sum"))
    d = dict(n_overlaps=len(S), n_signals=int(S.signal.nunique()), n_loci=int(S.locus.nunique()), bins={k: int(v) for k, v in b.items()},
             pass_001=dict(overlaps=len(ps), pairs=int(ps.drop_duplicates(["signal", "egene"]).shape[0]), signals=int(ps.signal.nunique())),
             pass_01=dict(overlaps=len(p1), pairs=int(p1.drop_duplicates(["signal", "egene"]).shape[0]), signals=int(p1.signal.nunique())),
             pass_sum=int(S.pass_sum.sum()), by_celltype={k: f"{int(r.passed)}/{int(r.n)}" for k, r in by.iterrows()},
             n_pairs_all=int(S.drop_duplicates(["signal", "egene"]).shape[0]), median_shared_pass=float(ps.n_shared.median()), median_shared_other=float(S[~S.pass_max].n_shared.median()),
             shared_range_pass=[int(ps.n_shared.min()), int(ps.n_shared.max())], top_loci={str(k): int(v) for k, v in S.locus_name.value_counts().head(3).items()})
    J[f"overlap_{tag}"] = d
    P(f"[{tag}] 겹침 {d['n_overlaps']} (신호 {d['n_signals']}, 신호–유전자 쌍 {d['n_pairs_all']}) | 곱 구간 {d['bins']} | 0.01 이상: 겹침 {d['pass_001']['overlaps']}·쌍 {d['pass_001']['pairs']}·신호 {d['pass_001']['signals']} | 0.1 이상: {d['pass_01']['overlaps']}·{d['pass_01']['pairs']}·{d['pass_01']['signals']} | 곱의 합 0.01 이상 {d['pass_sum']}")
    P(f"       세포형별 통과/겹침: {d['by_celltype']} | 겹침이 많은 좌위 {d['top_loci']} | 공유 변이 수: 통과 {d['shared_range_pass'][0]}–{d['shared_range_pass'][1]}(중앙 {d['median_shared_pass']:.0f}), 그 밖 중앙 {d['median_shared_other']:.0f}")
x = PR[PR.locus.isin(TWO)]; P("  두 영역의 겹침: " + "; ".join(f"{r.locus_name} {r.celltype} {r.egene} (곱 {r.clpp_max:.4f})" for r in x.itertuples()))
ps = PR[PR.pass_max]; P(f"  통과한 17개 신호의 유효 후보 2 미만: {int((ps.drop_duplicates('signal').signal.map(SG.set_index('signal').neff) < 2).sum())}; 위험 대립유전자와 낮은 발현 {int((ps.top_risk_effect_sign < 0).sum())}, 높은 발현 {int((ps.top_risk_effect_sign > 0).sum())}")

P("\n=== GTEx eQTL이 있는 신호 (PIP 0.1 이상인 후보가 단백질 암호화 유전자의 eQTL) ===")
KG = pd.read_csv(K1/"k04_gtex_signals.csv"); IG = pd.read_csv(I1/"i01_pairs_gtex.csv")
for ts, d in IG.groupby("tissue_set"):
    one = d.drop_duplicates("signal"); P(f"  {ts}: 신호 {len(one)} → 두 영역을 빼면 {int((~one.locus.isin(TWO)).sum())}; 후보 {len(d)} → {int((~d.locus.isin(TWO)).sum())}")
    J[f"gtex_{'all' if '전' in ts else 'brain'}"] = dict(s95=len(one), s83=int((~one.locus.isin(TWO)).sum()), cand95=len(d), cand83=int((~d.locus.isin(TWO)).sum()))
C = pd.read_csv(H1/"h01_candidates.csv"); J["pip_ge01"] = dict(s95=int((C.pip >= 0.1).sum()), s83=int(((C.pip >= 0.1) & ~C.locus.isin(TWO)).sum()))
P(f"  PIP 0.1 이상인 후보: {J['pip_ge01']['s95']} → {J['pip_ge01']['s83']}")
P.save(P2/"m04_counts.txt"); (P2/"m04_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
