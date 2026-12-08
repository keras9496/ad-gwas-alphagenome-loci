"""Two weights of a candidate within its credible set, for each signal: PIP rescaled to sum to one, and SuSiE
alpha rescaled to sum to one.
Reads:  <data>/exp1l/susie_P0/ (output of l01); exp1h/results/h01_candidates.csv, h01_signals.csv, h01_loci.csv
Writes: results/l01_fits.csv, l02_candidates_alpha.csv, l02_signal_weights.csv, l02_summary.txt, l02_numbers.json
Run:    python l02_weights.py
"""
import sys, json, shutil
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); J = {}

F = pd.read_csv(DL/"l01_fits.csv"); shutil.copy(DL/"l01_fits.csv", RES/"l01_fits.csv")
P(f"재실행한 영역 {len(F)}개 (유의 좌위 {int((F.set == 'genome-wide 50').sum())}, 추가 영역 {int((F.set == 'additional 25').sum())})")
assert len(F) == 75
P(f"  저장된 PIP와의 최대 차이: {F.max_abs_pip_diff.max():.2g}; 신뢰 집합 배정이 같은 영역 {int(F.cs_identical.sum())}/75")
if not (F.max_abs_pip_diff.max() < 1e-8 and F.cs_identical.all()): raise SystemExit("재현 조건 불충족 — 멈춤")
P(f"  첫 적합(lambda 0): 수렴 {int((F.first_converged == True).sum())}, 수렴하지 않음 {int((F.first_converged == False).sum())}, 오류 {int(F.first_converged.isna().sum())}")
nf = F[F["lambda"] > 0]
P(f"  줄인 LD 행렬(lambda 0.001)로 다시 맞춘 영역 {len(nf)}개: " + "; ".join(f"{r.locus} (첫 적합 반복 {r.first_niter}, 신뢰 집합 {r.first_n_cs} → 마지막 수렴 {r.converged}, 신뢰 집합 {r.n_cs})" for r in nf.itertuples()))
P(f"  마지막 적합이 수렴하지 않은 영역: {list(F[~F.converged].locus)}")
P(f"  반복 수(수렴한 영역): 중앙 {F[F.converged].niter.median():.0f}, 최대 {F[F.converged].niter.max()}; 신뢰 집합이 있는 영역 {int((F.n_cs > 0).sum())}, 신뢰 집합 {int(F.n_cs.sum())}개")
P(f"  두 신뢰 집합에 함께 드는 변이: {int(F.n_variants_in_two_cs.sum())}개")
J["fits"] = dict(n=len(F), max_abs_pip_diff=float(F.max_abs_pip_diff.max()), cs_identical=int(F.cs_identical.sum()), first_not_converged=list(F[F.first_converged == False].locus),
                 first_error=list(F[F.first_converged.isna()].locus), refit=list(nf.locus), not_converged=list(F[~F.converged].locus), n_cs=int(F.n_cs.sum()),
                 n_variants_in_two_cs=int(F.n_variants_in_two_cs.sum()), niter_median=float(F[F.converged].niter.median()), niter_max=int(F[F.converged].niter.max()))

A = load_alpha(); CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv"); NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name
C = CA.merge(A[["locus", "cs", "atlas_variant", "alpha", "cs_sum_alpha", "cs_size", "prior_var"]], on=["locus", "cs", "atlas_variant"], how="left")
assert C.alpha.notna().all(), int(C.alpha.isna().sum())
assert np.allclose(C.pip, C.merge(A[["locus", "cs", "atlas_variant", "pip"]].rename(columns={"pip": "pip_new"}), on=["locus", "cs", "atlas_variant"]).pip_new, atol=1e-8)
C["w_pip"] = C.pip / C.groupby("signal").pip.transform("sum"); C["w_alpha"] = C.alpha / C.groupby("signal").alpha.transform("sum")
assert np.allclose(C.w_pip, C.w, atol=1e-9)
P(f"\n후보 {len(C):,}개 모두에 alpha를 붙였다(신호 {C.signal.nunique()}개). 신뢰 집합 구성원 가운데 Atlas에 없어 후보가 아닌 변이: {len(A) - len(C)}개")
C.to_csv(RES/"l02_candidates_alpha.csv", index=False)

lead_of = {}
rows = []
for sid, d in C.groupby("signal", sort=False):
    wp, wa = d.w_pip.to_numpy(), d.w_alpha.to_numpy(); s = SG[SG.signal == sid].iloc[0]
    top_p = d.sort_values(["pip", "atlas_variant"], ascending=[False, True]).atlas_variant.iat[0]; top_a = d.sort_values(["alpha", "atlas_variant"], ascending=[False, True]).atlas_variant.iat[0]
    rep_p = s.rep; rep_a = s.rep if s.rep_is_lead else top_a
    rows.append(dict(signal=sid, locus=s.locus, locus_name=NM.get(s.locus, s.locus), cs=int(s.cs), n_cand=len(d), sum_pip=float(d.pip.sum()), sum_alpha=float(d.alpha.sum()), cs_sum_alpha_all=float(d.cs_sum_alpha.iat[0]),
                     neff_pip=float(1 / (wp ** 2).sum()), neff_alpha=float(1 / (wa ** 2).sum()), max_abs_dw=float(np.abs(wp - wa).max()), tv_distance=float(0.5 * np.abs(wp - wa).sum()),
                     top_pip=top_p, top_alpha=top_a, top_changed=top_p != top_a, rep_is_lead=bool(s.rep_is_lead), rep_pip=rep_p, rep_alpha=rep_a, rep_changed=rep_p != rep_a,
                     two_loci=s.locus in TWO))
W = pd.DataFrame(rows); assert np.allclose(W.neff_pip, SG.set_index("signal").neff.reindex(W.signal).to_numpy(), atol=1e-9)
W["ge2_pip"] = W.neff_pip >= 2; W["ge2_alpha"] = W.neff_alpha >= 2
W.to_csv(RES/"l02_signal_weights.csv", index=False)
P("\n=== 신호별 비교 ===")
for tag, d in [("83개 신호(두 영역 제외)", W[~W.two_loci]), ("95개 신호", W)]:
    P(f"[{tag}]")
    P(f"  신뢰 집합 안 합: PIP 중앙 {d.sum_pip.median():.4f} (범위 {d.sum_pip.min():.3f}–{d.sum_pip.max():.3f}); alpha 중앙 {d.sum_alpha.median():.4f} (범위 {d.sum_alpha.min():.3f}–{d.sum_alpha.max():.3f})")
    P(f"  유효 후보 2 이상: PIP {int(d.ge2_pip.sum())}/{len(d)}, alpha {int(d.ge2_alpha.sum())}/{len(d)}; 기준을 넘나든 신호 {int((d.ge2_pip != d.ge2_alpha).sum())}개")
    P(f"  유효 후보 수(2 이상인 신호의 중앙값): PIP {d[d.ge2_pip].neff_pip.median():.2f}, alpha {d[d.ge2_alpha].neff_alpha.median():.2f}")
    P(f"  가중치의 차이: 후보별 최대 |dw|의 중앙 {d.max_abs_dw.median():.2g}, 0.01 이상인 신호 {int((d.max_abs_dw >= 0.01).sum())}개, 0.05 이상 {int((d.max_abs_dw >= 0.05).sum())}개; 총변동거리 0.05 이상 {int((d.tv_distance >= 0.05).sum())}개, 0.10 이상 {int((d.tv_distance >= 0.10).sum())}개")
    P(f"  가중치 최대 후보가 바뀐 신호 {int(d.top_changed.sum())}개, 대표 변이가 바뀐 신호 {int(d.rep_changed.sum())}개")
    J[tag] = dict(n=len(d), ge2_pip=int(d.ge2_pip.sum()), ge2_alpha=int(d.ge2_alpha.sum()), flipped=int((d.ge2_pip != d.ge2_alpha).sum()), n_dw_ge01=int((d.max_abs_dw >= 0.01).sum()), n_dw_ge05=int((d.max_abs_dw >= 0.05).sum()),
                  n_tv_ge05=int((d.tv_distance >= 0.05).sum()), n_tv_ge10=int((d.tv_distance >= 0.10).sum()), top_changed=int(d.top_changed.sum()), rep_changed=int(d.rep_changed.sum()),
                  median_neff_pip=float(d[d.ge2_pip].neff_pip.median()), median_neff_alpha=float(d[d.ge2_alpha].neff_alpha.median()))
show = ["locus_name", "cs", "n_cand", "sum_pip", "sum_alpha", "neff_pip", "neff_alpha", "max_abs_dw", "tv_distance", "top_changed", "rep_changed"]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
P("\n기준(유효 후보 2)을 넘나든 신호:"); P(W[W.ge2_pip != W.ge2_alpha][show].round(4).to_string(index=False) if (W.ge2_pip != W.ge2_alpha).any() else "  없음")
P("\n유효 후보 수가 1.8–2.2인 신호(어느 가중치에서든):"); P(W[((W.neff_pip > 1.8) & (W.neff_pip < 2.2)) | ((W.neff_alpha > 1.8) & (W.neff_alpha < 2.2))][show].round(5).to_string(index=False))
P("\n총변동거리가 큰 신호 20개:"); P(W.sort_values("tv_distance", ascending=False).head(20)[show].round(4).to_string(index=False))
P("\n가중치 최대 후보나 대표 변이가 바뀐 신호:"); x = W[W.top_changed | W.rep_changed]
P(x[show + ["top_pip", "top_alpha", "rep_is_lead"]].round(4).to_string(index=False) if len(x) else "  없음")
for nm, sid in [("TSPAN14", "L016_chr10_80494k|CS1"), ("PICALM", "L002_chr11_86156k|CS1")]:
    d = C[C.signal == sid].sort_values("pip", ascending=False)
    P(f"\n{nm} ({sid}): 후보 {len(d)}개, PIP 합 {d.pip.sum():.4f}, alpha 합 {d.alpha.sum():.4f}")
    P(d[["variant_id", "pip", "alpha", "w_pip", "w_alpha", "label_en", "is_rep"]].round(5).to_string(index=False))
P.save(RES/"l02_summary.txt"); (RES/"l02_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
