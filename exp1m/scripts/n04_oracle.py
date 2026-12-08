"""Reference value of the within-locus correlation (hypothetical scores) by locus, averaged over the loci at
which the correlation is defined, for all credible sets and for the analysed signals. Runs the
reference-value part of exp1f/scripts/a01_matrix_oracle.py.
Reads:  the inputs of e05; SuSiE PIP files; results/n01_kind.csv, n02_numbers.json; stored reference values
Writes: results/n04_oracle.json, n04_oracle_locus.csv, n04_oracle.txt
Run:    python n04_oracle.py
"""
import sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); t0 = time.time(); OUT = {}
D, CONF6 = load_75(); W = Path("D:/AD_GWAS_Atlas_data/work"); KD = pd.read_csv(RES/"n01_kind.csv", index_col=0).fillna(""); N2 = jload(RES/"n02_numbers.json")
SRC = F1F/"scripts"/"a01_matrix_oracle.py"; src = SRC.read_text(encoding="utf-8"); sec = src[src.index("# ---------- 오라클 ρ̄ (분석 E) ----------"):src.index("# ---------- GTEx 확장 (분석 F, 기술) ----------")]
sec = subst(sec, 'res["O1"].append(np.mean(a1)); res["O2"].append(np.mean(a2))', 'res["O1"].append(np.mean(a1)); res["O2"].append(np.mean(a2)); PL["O1"].append(a1); PL["O2"].append(a2)')
STORED = {"s95": [("exp1f a01_numbers.json", jload(F1F/"results"/"a01_numbers.json")["oracle"]), ("part2/a01_s95/m10_numbers.json", jload(L2/"a01_s95"/"m10_numbers.json")["oracle"])], "s83": [("part2/a01_s83/m10_numbers.json", jload(L2/"a01_s83"/"m10_numbers.json")["oracle"])]}
loci = list(pd.unique(D.locus)); LOC = {}
for basis in ("s95", "s83"):
    s = sec if basis == "s95" else subst(sec, '[W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"]', '[Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2"), Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2_rep25")]')
    ns = dict(D=D, W=W, BASE=list(BASE), rres=rres, np=np, pd=pd, stats=stats, Path=Path, P=(lambda *x: None), J={}, PL={"O1": [], "O2": []})
    exec(compile(s, str(SRC), "exec"), ns); Jo = ns["J"]["oracle"]; PL = {k: np.array(v) for k, v in ns["PL"].items()}; assert PL["O2"].shape == (1000, 75) and [d["lc"] for d in ns["prep"]] == loci
    worst = 0.0
    for name, st in STORED[basis]:
        for k in ("O1", "O2"):
            for q in ("mean", "lo", "hi"): worst = max(worst, abs(Jo[k][q] - st[k][q]))
        assert all(Jo[k] == st[k] for k in ("n_cs_top", "n_cs_members", "n_loci_with_cs")), (basis, name)
    P(f"[{basis}] 기준값의 재현: O2 {Jo['O2']['mean']:.5f} ({Jo['O2']['lo']:.5f} ~ {Jo['O2']['hi']:.5f}), O1 {Jo['O1']['mean']:.5f}; 저장값과의 최대 차이 {worst:.1e} ({', '.join(n for n, _ in STORED[basis])}); 신뢰 집합 대표 {Jo['n_cs_top']}, 신뢰 집합 있는 좌위 {Jo['n_loci_with_cs']}   [{time.time() - t0:.0f}s]")
    assert worst < 1e-9
    LOC[f"{basis}|O1"] = pd.Series(PL["O1"].mean(0), index=loci); LOC[f"{basis}|O2"] = pd.Series(PL["O2"].mean(0), index=loci)
    res = dict(stored=Jo, reproduced_max_abs_diff=worst, matched={})
    e5a = N2["A"]["e5a"]
    for c in CN:
        k = KD[f"a|BASE|{c}"].reindex(loci); m = (k == "").to_numpy(); r = {}
        for o in ("O1", "O2"):
            v = PL[o][:, m].mean(1); r[o] = dict(mean=float(v.mean()), lo=float(np.quantile(v, .025)), hi=float(np.quantile(v, .975)))
        r.update(n_loci=int(m.sum()), excluded=[l for l, mm in zip(loci, m) if not mm], n_loci_with_cs_among_excluded=int(sum(len(d["i_top"]) > 0 for d, mm in zip(ns["prep"], m) if not mm)),
                 rho_stored=float(e5a[c]["as_stored"]["rho"]), rho_new=float(e5a[c]["rho"]),
                 pct_stored=float(100 * e5a[c]["as_stored"]["rho"] / Jo["O2"]["mean"]), pct_new_matched=float(100 * e5a[c]["rho"] / r["O2"]["mean"]), pct_new_all75_reference=float(100 * e5a[c]["rho"] / Jo["O2"]["mean"]))
        res["matched"][c] = r
        if c in ("발현", "스플라이싱") or not m.all():
            P(f"    {c:6s} 정의된 좌위 {int(m.sum())}: 기준값 O2 {r['O2']['mean']:.5f} ({r['O2']['lo']:.5f} ~ {r['O2']['hi']:.5f}) | ρ̄ {r['rho_stored']:.5f} → {r['rho_new']:.5f} | 비율 {r['pct_stored']:.1f}% → 같은 좌위의 기준값으로 {r['pct_new_matched']:.1f}%, 75개 좌위의 기준값으로 {r['pct_new_all75_reference']:.1f}%")
    OUT[basis] = res
pd.DataFrame(LOC).rename_axis("locus").to_csv(RES/"n04_oracle_locus.csv", encoding="utf-8-sig")
jdump(OUT, RES/"n04_oracle.json"); P.save(RES/"n04_oracle.txt"); P(f"끝 [{time.time() - t0:.0f}s]")
