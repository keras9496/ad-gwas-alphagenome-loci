"""Runs exp1f/scripts/a01_matrix_oracle.py with replaced lines: highest-PIP variants against correlated variants
outside credible sets, GTEx logistic regression of variants with PIP >= 0.1, reference value of the
within-locus correlation.
s95: unchanged except for the output folder; the output is compared with the stored file.
s83: credible sets of the two regions in which fine-mapping did not converge are left out.
Writes: results/part2/a01_<basis>/ (outputs of a01), m10_numbers.json
Run:    python m10_a01.py s95|s83
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
basis = sys.argv[1]; assert basis in ("s95", "s83")
OUTM = RES/"part2"/f"a01_{basis}"; OUTM.mkdir(parents=True, exist_ok=True)
SRC = ROOT/"exp1f"/"scripts"/"a01_matrix_oracle.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'OUT = Path(r"{OUTM}")')
if basis == "s83":
    src = subst(src, 'CS = pd.read_csv(E1E/"e05_cs.csv"); J["e5b"] = {}', f'CS = pd.read_csv(E1E/"e05_cs.csv"); CS = CS[~CS.locus.isin({list(TWO)})].reset_index(drop=True); J["e5b"] = {{}}')
    src = subst(src, '[W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"]', '[Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2"), Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2_rep25")]')
    src = subst(src, 'G["Ye"], G["Ys"] = (G.n_eqtl > 0)', f'G = G[~G.locus.isin({list(TWO)})].reset_index(drop=True); G["Ye"], G["Ys"] = (G.n_eqtl > 0)')
ns = {"__file__": str(SRC), "__name__": "a01_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)
J = ns["J"]; O = {"basis": basis, "e5b": J["e5b"], "oracle": J["oracle"], "gtex": J["gtex"], "e5a": J["e5a"], "e6": J["e6"]}
for c, r in J["e5b"].items(): print(f"[{basis}] 최고 PIP 변이 대 이웃 — {c}: 차이 {r['delta']:+.4f} (단측 P {r['p']:.4f}; 신뢰 집합 {r['n']}, 양수 {r['frac_pos']:.0%})")
for k, r in J["oracle"].items():
    if isinstance(r, dict): print(f"[{basis}] 기준값 {k}: {r['mean']:.4f} ({r['lo']:.4f} ~ {r['hi']:.4f})")
print(f"[{basis}] 기준값에 쓴 신뢰 집합: 대표 {J['oracle']['n_cs_top']}, 구성원 {J['oracle']['n_cs_members']}, 신뢰 집합 있는 좌위 {J['oracle']['n_loci_with_cs']}")
for c in ["발현", "스플라이싱"]:
    e = J["e5a"][c]["rho"]; print(f"[{basis}] {c}: rho-bar {e:.4f} = 기준값(구성원 전체)의 {e / J['oracle']['O2']['mean']:.0%}")
print(f"[{basis}] GTEx 표의 변이 {J['gtex']['n']}개")
for k, r in J["gtex"].items():
    if isinstance(r, dict) and k.endswith("joint") and (k.startswith("Ye|발현") or k.startswith("Ys|스플라이싱") or k.startswith("Ye|스플라이싱") or k.startswith("Ys|발현")):
        print(f"[{basis}] GTEx {k}: OR {r['OR']:.2f} ({r['lo']:.2f} ~ {r['hi']:.2f}), 단측 P {r['p_one']:.4f}, 양측 P {r['p_two']:.4f}")
if basis == "s95":
    ref = json.loads((ROOT/"exp1f"/"results"/"a01_numbers.json").read_text(encoding="utf-8"))
    def same(a, b):
        if isinstance(a, dict): return isinstance(b, dict) and a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)): return (a != a and b != b) or abs(a - b) <= 1e-9 * max(1, abs(a))
        return a == b
    Jn = json.loads(json.dumps(J, default=float)); ok = {k: same(ref[k], Jn[k]) for k in ["e5a", "e5b", "e6", "oracle", "gtex"]}
    print(f"[s95 점검] 저장된 a01_numbers.json 을 재현함: {ok}"); O["reproduced"] = ok
(OUTM/"m10_numbers.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
