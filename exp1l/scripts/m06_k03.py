"""Runs exp1k/scripts/k03_label_tracked.py with replaced lines and adds the comparison of microglial eQTLs with
the myeloid class and the grouping of overlaps that meet the shared-variant criterion.
s95: unchanged except for the output folder; the output is compared with the stored file.
s83: candidates and overlaps of the two regions in which fine-mapping did not converge are left out.
Writes: results/part2/k03_<basis>/ (outputs of k03), m06_numbers.json
Run:    python m06_k03.py s95|s83
"""
import sys, json
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
basis = sys.argv[1]; assert basis in ("s95", "s83")
OUTM = RES/"part2"/f"k03_{basis}"; OUTM.mkdir(parents=True, exist_ok=True)
SRC = ROOT/"exp1k"/"scripts"/"k03_label_tracked.py"
src = SRC.read_text(encoding="utf-8")
src = subst(src, 'HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True); ROOT = HERE.parent', f'OUT = Path(r"{OUTM}"); ROOT = Path(r"{ROOT}")')
if basis == "s83":
    src = subst(src, 'JH = json.load(open(H1/"h02_numbers.json", encoding="utf-8"))',
                f'PR = PR[~PR.locus.isin({list(TWO)})].reset_index(drop=True); CV = CV[~CV.signal.str.split("|").str[0].isin({list(TWO)})].reset_index(drop=True); CA = CA[~CA.locus.isin({list(TWO)})].reset_index(drop=True)\nJH = json.load(open(H1/"h02_numbers.json", encoding="utf-8"))')
    src = subst(src, 'assert abs(e1["diff"] - ref["diff"]) < 1e-12 and e1["n_a"] == ref["n_a"], (e1, ref)', 'pass')
ns = {"__file__": str(SRC), "__name__": "k03_wrapped"}
exec(compile(src, str(SRC), "exec"), ns)
CA, CV, PR, boot_diff, vset, fj, EN, J = ns["CA"], ns["CV"], ns["PR"], ns["boot_diff"], ns["vset"], ns["fj"], ns["EN"], ns["J"]
O = {"basis": basis, "n_candidates": int(len(CA)), "n_overlaps": int(len(PR))}
def rec(key, a, b, col="is_골수계"):
    r = boot_diff(a, b, col); O[key] = r
    if r: print(f"[{basis}] {key}: {r['share_a']:.3f} 대 {r['share_b']:.3f} → 차이 {r['diff'] * 100:+.1f}%p ({r['lo'] * 100:+.1f} ~ {r['hi'] * 100:+.1f}) | 후보 {r['n_a']} (신호 {r['sig_a']}) 대 {r['n_b']}")
M0 = vset(fj & (CV.context == "mic")); O0 = vset(fj & (CV.context != "mic")) - M0; S0 = vset(CV.dataset == "MiGA")
Mp = vset(fj & (CV.context == "mic") & CV.passing); Op = vset(fj & (CV.context != "mic") & CV.passing) - Mp
inM, inO, inS, inMp, inOp = (CA.atlas_variant.isin(x) for x in (M0, O0, S0, Mp, Op))
rec("microglia single-nucleus vs other cell types only | myeloid", inM, inO); rec("microglia single-nucleus vs all other candidates | myeloid", inM, ~inM)
rec("sorted microglia vs all other candidates | myeloid", inS, ~inS); rec("passing microglia single-nucleus vs all other candidates | myeloid", inMp, ~inMp)
O["passing_counts"] = dict(n_mic=int(inMp.sum()), sig_mic=int(CA[inMp].signal.nunique()), myeloid_mic=int(CA[inMp]["is_골수계"].sum()), n_other=int(inOp.sum()), myeloid_other=int(CA[inOp]["is_골수계"].sum()),
                           rest_share=float(np.average(CA[~(inMp | inOp)]["is_골수계"], weights=CA[~(inMp | inOp)].w)))
print(f"[{basis}] 기준 통과: 미세아교 신뢰 집합의 후보 {O['passing_counts']['n_mic']}개(신호 {O['passing_counts']['sig_mic']}) 가운데 골수계 {O['passing_counts']['myeloid_mic']}, 다른 세포형만의 후보 {O['passing_counts']['n_other']}개 가운데 {O['passing_counts']['myeloid_other']}, 그 밖의 모든 후보의 골수계 몫 {O['passing_counts']['rest_share']:.3f}")
lab = CA.drop_duplicates("atlas_variant").set_index("atlas_variant").label.map(EN); ps = PR[PR.pass_max].copy(); ps["top_class"] = ps.top_variant.map(lab)
grp = {"exc": ("corresponding class", "neurons"), "inh": ("corresponding class", "neurons"), "ast": ("corresponding class", "astrocyte/glioma"), "mic": ("myeloid proxy", "myeloid"), "mic_sorted": ("myeloid proxy", "myeloid"), "oli": ("no class", None), "opc": ("no class", None)}
ps["group"] = ps.celltype.map(lambda c: grp[c][0]); ps["target"] = ps.celltype.map(lambda c: grp[c][1])
ps["narrow"] = ps.top_class == ps.target; ps["broad"] = ps.narrow | ((ps.group == "corresponding class") & (ps.top_class == "brain tissue"))
G3 = {}
for g, d in ps.groupby("group"):
    G3[g] = dict(n=len(d), n_signals=int(d.signal.nunique()), by_celltype={k: int(v) for k, v in d.celltype.value_counts().items()}, narrow=int(d.narrow.sum()), broad=int(d.broad.sum()),
                 classes={str(k): int(v) for k, v in d.top_class.value_counts().items()}, genes={c: sorted(x.egene) for c, x in d.groupby("top_class")})
    print(f"[{basis}] 세 묶음 — {g}: 겹침 {len(d)} (신호 {d.signal.nunique()}; {G3[g]['by_celltype']}) | 대응 부류 일치 {int(d.narrow.sum())}, 뇌 조직까지 {int(d.broad.sum())} | {G3[g]['classes']}")
O["three_groups"] = G3
ps[["signal", "locus_name", "celltype", "egene", "clpp_max", "top_rsid", "top_class", "group", "narrow", "broad", "top_risk_effect_sign"]].to_csv(OUTM/"m06_passing_overlaps.csv", index=False)
if basis == "s95":
    ref = json.loads((K1/"k03_numbers.json").read_text(encoding="utf-8")); ok = True
    for k, r in ref["L"].items():
        n = J["L"].get(k)
        if (r is None) != (n is None) or (r is not None and (abs(r["diff"] - n["diff"]) > 1e-12 or abs(r["lo"] - n["lo"]) > 1e-12 or abs(r["hi"] - n["hi"]) > 1e-12)): ok = False; print("  다름:", k)
    print(f"[s95 점검] 저장된 k03_numbers.json 의 표(차이와 구간 {len(ref['L'])}개)를 재현함: {ok}"); O["reproduced"] = ok
O["L"] = J["L"]; O["aux"] = {k: v for k, v in J.items() if k.startswith("aux_")}; O["baseline"] = J["baseline"]
(OUTM/"m06_numbers.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
