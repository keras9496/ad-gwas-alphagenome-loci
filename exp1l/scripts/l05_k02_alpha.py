"""Runs exp1k/scripts/k02_direction_signal.py on the tables written by l03.
alpha: reference variant = highest-alpha candidate; candidates weighted by alpha.
Writes: results/k02_<mode>/ (all outputs of k02), l05_numbers.json
Run:    python l05_k02_alpha.py pip|alpha
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
mode = sys.argv[1]; assert mode in ("pip", "alpha")
HM = RES/("h01_pipcheck" if mode == "pip" else "h01_alpha"); OUTM = RES/("k02_pip" if mode == "pip" else "k02_alpha"); OUTM.mkdir(exist_ok=True)
SRC = ROOT/"exp1k"/"scripts"/"k02_direction_signal.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent', f'OUT = Path(r"{OUTM}"); ROOT = Path(r"{ROOT}")')
src = subst(src, 'H1 = ROOT/"exp1h"/"results"', f'H1 = Path(r"{HM}")')
if mode == "alpha":
    src = subst(src, 'CA = pd.read_csv(H1/"h01_candidates.csv"); SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal")',
                'CA = pd.read_csv(H1/"h01_candidates.csv"); CA["pip_variant"] = CA["pip"]; CA["pip"] = CA["alpha"]; SG = pd.read_csv(H1/"h01_signals.csv").set_index("signal")')
ns = {"__file__": str(SRC), "__name__": "k02_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)
J = ns["J"]; evaluate, S56, S64, SG, LDFLAG = ns["evaluate"], ns["S56"], ns["S64"], ns["SG"], ns["LDFLAG"]
def pick(res): return None if res is None else {k: v for k, v in res.items() if k != "table"}
s83 = [s for s in S56 if SG.locus[s] not in LDFLAG]
O = {"mode": mode, "s95": pick(evaluate(S56)), "s83": pick(evaluate(s83)), "s95_unweighted": pick(evaluate(S56, weight="uniform")), "s83_unweighted": pick(evaluate(s83, weight="uniform")),
     "s95_all_ge2members": pick(evaluate(S64)), "s83_all_ge2members": pick(evaluate([s for s in S64 if SG.locus[s] not in LDFLAG])), "ref_differs": J["n_signals"]["ref_differs"]}
for k in ["s83", "s95"]:
    r = O[k]; print(f"[{mode}] {k}: 신호 {r['n_signals']} | 평균 {r['T']:+.4f} 대 거리 맞춤 {r['null_mean']:+.4f} (95% {r['null95']:+.4f}) | 단측 P {r['p']:.3f}")
(OUTM/"l05_numbers.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
