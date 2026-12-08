"""Runs exp1k/scripts/k02_direction_signal.py on the tables written by m01.
alpha: reference variant = highest-alpha candidate; candidates weighted by alpha.
Writes: results/part2/k02_<mode>/ (all outputs of k02), m03_numbers.json
Run:    python m03_k02.py pip|alpha
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
P2 = RES/"part2"; HM = P2/f"h01_{mode}"; OUTM = P2/f"k02_{mode}"; OUTM.mkdir(exist_ok=True)
SRC = ROOT/"exp1k"/"scripts"/"k02_direction_signal.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent', f'OUT = Path(r"{OUTM}"); ROOT = Path(r"{ROOT}")')
src = subst(src, 'H1 = ROOT/"exp1h"/"results"', f'H1 = Path(r"{HM}")')
if mode == "alpha":
    src = subst(src, 'CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal")',
                'CA = pd.read_csv(H1/"h01_candidates.csv"); CA["pip_variant"] = CA["pip"]; CA["pip"] = CA["alpha"]; SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal")')
ns = {"__file__": str(SRC), "__name__": "k02_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)
J = ns["J"]; evaluate, S56, S64, SG, LDFLAG, RECL = ns["evaluate"], ns["S56"], ns["S64"], ns["SG"], ns["LDFLAG"], ns["RECL"]
def pick(res): return None if res is None else {k: v for k, v in res.items() if k != "table"}
O = {"mode": mode, "ref_differs": J["n_signals"]["ref_differs"]}
for basis in ["s83", "s95"]:
    keep = (lambda s: SG.locus[s] not in LDFLAG) if basis == "s83" else (lambda s: True); a = [s for s in S56 if keep(s)]; b = [s for s in S64 if keep(s)]
    main = evaluate(a); tb = main["table"]
    O[basis] = dict(main=pick(main), unweighted=pick(evaluate(a, weight="uniform")), all_ge2_members=pick(evaluate(b)), all_ge2_members_unweighted=pick(evaluate(b, weight="uniform")), pc_gene=pick(evaluate(a, gdef="pc")),
                    sign_concordance=pick(evaluate(a, metric="sc")), r2_ge_08=pick(evaluate(a, filt=lambda r: np.nan_to_num(r["r2"], nan=-1) >= .8)), locus_unit=pick(evaluate(a, unit="locus")),
                    matched_ge3=pick(evaluate(a, filt=lambda r: r["n_in"] >= 3)), lead_first=pick(evaluate(a, recs=RECL)),
                    n_Ts_pos=int((tb.Ts > 0).sum()), median_Ts=float(tb.Ts.median()), iqr_Ts=[float(tb.Ts.quantile(.25)), float(tb.Ts.quantile(.75))], n_p_lt05=int((tb.p < 0.05).sum()), n_p_gt95=int((tb.p > 0.95).sum()), n_signals_ge2_members=len(b))
    r = O[basis]["main"]; print(f"[{mode}] {basis}: 신호 {r['n_signals']} (구성원 {r['n_members']}) | 평균 {r['T']:+.4f} 대 거리 맞춤 {r['null_mean']:+.4f} (95% {r['null95']:+.4f}) | 단측 P {r['p']:.3f} | 구성원 둘 이상인 신호 전체 {O[basis]['all_ge2_members']['n_signals']}: {O[basis]['all_ge2_members']['T']:+.4f} 대 {O[basis]['all_ge2_members']['null_mean']:+.4f} (P {O[basis]['all_ge2_members']['p']:.3f})")
(OUTM/"m03_numbers.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
