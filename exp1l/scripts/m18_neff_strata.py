"""Posterior weight on classes other than that of the representative variant, by effective number of
candidates (boundaries at 5 and 10; also 3, 4, 6, 8), with the one-sided P against position-matched sets.
Reads:  results/part2/h01_pip/h01_signals.csv, m01_null_other.npz, m01_numbers.json, h01_loci.csv;
        exp1h/results/h00_locus_names.csv
Writes: results/part2/m18_neff_strata.json, m18_neff_strata.txt, m18_signals_other.csv
Run:    python m18_neff_strata.py
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); P2 = RES/"part2"; HP = P2/"h01_pip"
SG = pd.read_csv(HP/"h01_signals.csv"); SG = SG[~SG.locus.isin(TWO)].reset_index(drop=True); assert len(SG) == 83
Z = np.load(HP/"m01_null_other.npz", allow_pickle=True); NS = dict(zip(Z["signal"], Z["null_S"])); NPERM = Z["null_S"].shape[1]; assert NPERM == 10000
NM = pd.read_csv(H1/"h00_locus_names.csv").set_index("locus").locus_name.str.replace(" / ", "/", regex=False)
LT = pd.read_csv(HP/"h01_loci.csv"); prim = set(LT.primary_signal.dropna())
SG["locus_name"] = SG.locus.map(NM); SG["primary"] = SG.signal.isin(prim); SG["other"] = 1 - SG.S_sig
GE = SG[SG.neff >= 2].reset_index(drop=True); LT2 = SG[SG.neff < 2].reset_index(drop=True); assert (len(GE), len(LT2)) == (54, 29) and all(s in NS for s in GE.signal)
NUL = 1 - np.vstack([NS[s] for s in GE.signal]).astype(float)
GE["null_mean_other"] = NUL.mean(1); GE["null_frac_half"] = (NUL >= .5).mean(1)

def summ(mask, tag):
    ob = GE.other.to_numpy()[mask]; nul = NUL[mask]; T, Tn = ob.mean(), nul.mean(0); p = (1 + int((Tn <= T).sum())) / (NPERM + 1)
    d = dict(n=int(mask.sum()), n_half=int((ob >= .5).sum()), frac_half=float((ob >= .5).mean()), null_frac_half=float((nul >= .5).mean()), mean_other=float(T), null_mean_other=float(Tn.mean()), p_other=float(p),
             n_rep_majority=int((ob < .5).sum()), median_neff=float(np.median(GE.neff.to_numpy()[mask])))
    P(f"{tag}: 신호 {d['n']} | 다른 부류의 무게 ≥ 0.5: {d['n_half']} ({d['frac_half']:.0%}; 위치 맞춤 {d['null_frac_half']:.0%}) | 평균 {d['mean_other']:.3f} 대 위치 맞춤 {d['null_mean_other']:.3f} (단측 P {d['p_other']:.4f}) | 대표 변이의 부류가 과반인 신호 {d['n_rep_majority']}")
    return d

ne = GE.neff.to_numpy(); OUT = {"nperm": int(NPERM), "post_hoc": True, "strata": {}, "cuts": {}}
P("== 유효 후보 수로 나눈 집계(유효 후보 2 이상인 신호) ==")
for tag, m in [("2 to <5", (ne >= 2) & (ne < 5)), ("5 to <10", (ne >= 5) & (ne < 10)), (">=10", ne >= 10), (">=5", ne >= 5), ("all", ne >= 2)]: OUT["strata"][tag] = summ(m, tag)
a = OUT["strata"]["all"]; M1 = json.loads((HP/"m01_numbers.json").read_text(encoding="utf-8"))["s83"]["all"]
assert a["n_half"] == M1["n_other_half"] == 41 and abs(a["mean_other"] - M1["mean_other"]) < 1e-6 and abs(a["null_mean_other"] - M1["null_mean_other"]) < 1e-6 and abs(a["p_other"] - M1["p_other"]) < 1e-9 and abs(a["null_frac_half"] - M1["null_frac_other_half"]) < 1e-6
P("전체 줄이 m01_numbers.json(s83, all)과 같음: True")
P("== 경계를 바꾼 집계: 유효 후보가 경계 미만인 신호와 이상인 신호에서 다른 부류의 무게 ≥ 0.5인 신호 ==")
for c in [3, 4, 5, 6, 8, 10]:
    lo, hi = (ne < c), (ne >= c); nl, nh = NUL[lo], NUL[hi]
    d = dict(n_below=int(lo.sum()), half_below=int((GE.other[lo] >= .5).sum()), null_frac_below=float((nl >= .5).mean()), n_at_or_above=int(hi.sum()), half_at_or_above=int((GE.other[hi] >= .5).sum()), null_frac_at_or_above=float((nh >= .5).mean()))
    OUT["cuts"][str(c)] = d; P(f"경계 {c}: 미만 {d['half_below']}/{d['n_below']} ({d['half_below'] / d['n_below']:.0%}; 위치 맞춤 {d['null_frac_below']:.0%}) | 이상 {d['half_at_or_above']}/{d['n_at_or_above']} ({d['half_at_or_above'] / d['n_at_or_above']:.0%}; 위치 맞춤 {d['null_frac_at_or_above']:.0%})")
rho, prho = spearmanr(ne, GE.other.to_numpy()); half = GE.other.to_numpy() >= .5
OUT["spearman_neff_other"] = float(rho); OUT["spearman_neff_null_mean_other"] = float(spearmanr(ne, GE.null_mean_other.to_numpy())[0])
OUT["median_neff_half"] = float(np.median(ne[half])); OUT["median_neff_not_half"] = float(np.median(ne[~half])); OUT["mean_rep_class_weight"] = float(GE.S_sig.mean()); OUT["mean_rep_weight"] = float(GE.rep_pip.mean()) if "rep_pip" in GE else None
P(f"유효 후보 수와 다른 부류의 무게의 순위 상관(Spearman) {rho:.3f}; 위치 맞춤 평균과는 {OUT['spearman_neff_null_mean_other']:.3f} | 유효 후보 수 중앙값: ≥ 0.5인 {int(half.sum())}개 {OUT['median_neff_half']:.1f}, 나머지 {int((~half).sum())}개 {OUT['median_neff_not_half']:.1f}"
  f" | 대표 변이의 부류가 가진 무게의 평균 {OUT['mean_rep_class_weight']:.3f}")
P("== 유효 후보 2 미만인 신호 29개의 후보 수 ==")
nc = LT2.n_cand.value_counts().sort_index(); OUT["lt2_n_cand"] = {str(int(k)): int(v) for k, v in nc.items()}; OUT["ge2_min_n_cand"] = int(GE.n_cand.min()); OUT["two_candidate_signals_lt2"] = sorted(LT2[LT2.n_cand == 2].locus_name.tolist())
P("후보 수별 신호 수:", OUT["lt2_n_cand"], "| 유효 후보 2 이상인 신호의 최소 후보 수:", OUT["ge2_min_n_cand"], "| 후보가 둘인 신호:", OUT["two_candidate_signals_lt2"])
multi = LT2[LT2.n_cand > 1].sort_values("other", ascending=False); OUT["lt2_multi_candidate"] = [dict(locus=r.locus_name, primary=bool(r.primary), signal=r.signal, n_cand=int(r.n_cand), neff=float(r.neff), other=float(r.other)) for r in multi.itertuples()]
P(f"후보가 여럿인데 유효 후보가 2 미만인 신호 {len(multi)}개의 다른 부류의 무게: " + "; ".join(f"{r.locus_name}{'' if r.primary else ' (이차)'} {r.other:.2f} (후보 {r.n_cand}, 유효 {r.neff:.5f})" for r in multi.itertuples()))
GE["stratum"] = np.where(ne < 5, "2 to <5", np.where(ne < 10, "5 to <10", ">=10"))
GE[["signal", "locus", "locus_name", "primary", "n_cand", "neff", "other", "null_mean_other", "null_frac_half", "stratum"]].sort_values("neff").to_csv(P2/"m18_signals_other.csv", index=False, encoding="utf-8")
(P2/"m18_neff_strata.json").write_text(json.dumps(OUT, ensure_ascii=False, indent=1), encoding="utf-8"); P.save(P2/"m18_neff_strata.txt")
