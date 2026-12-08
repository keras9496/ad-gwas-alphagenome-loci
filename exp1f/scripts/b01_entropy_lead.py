"""Locus-level class analysis: entropy statistics against two kinds of position-shifted sets (with and without
repeated SNVs), two-sided P, confidence interval, power, and the weight on classes other than that of the
lead. Runs the preparation part of e08.
Reads:  exp1e/scripts/e08_entropy.py and its inputs
Writes: results/b01_numbers.json, b01_lead_labels.csv, b01_*.txt
Run:    python b01_entropy_lead.py
"""
import warnings; warnings.filterwarnings("ignore")
import io, json, contextlib
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
E1E = Path(__file__).resolve().parents[2]/"exp1e"
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
src = (E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8"); g = {"__file__": str(E1E/"scripts"/"e08_entropy.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('P("\\n=== G1')], g)
D, PIP, CL, NC, entropy, top3 = g["D"], g["PIP"], g["CL"], g["NC"], g["entropy"], g["top3"]
rng0 = g["rng"]
rng = np.random.default_rng(20261107)
def ent_top3(gidx, w):
    p = np.zeros(NC)
    for i, wi in zip(gidx, w): p[top3[i]] += wi / 3
    p = p[p > 0] / p.sum(); return float(-(p * np.log(p)).sum())
def map_orig(pos, newp):
    n = len(pos); s2 = np.searchsorted(pos, newp).clip(0, n - 1)
    return np.where(np.abs(pos[s2] - newp) <= np.abs(pos[(s2 - 1).clip(0)] - newp), s2, (s2 - 1).clip(0))
def map_nodup(pos, newp):
    n = len(pos); used = np.zeros(n, bool); out = np.empty(len(newp), int); m = len(newp) + 2
    for j in np.argsort(newp, kind="stable"):
        x = newp[j]; i = np.searchsorted(pos, x); lo, hi = max(0, i - m), min(n, i + m)
        cand = np.arange(lo, hi); cand = cand[np.argsort(np.abs(pos[cand] - x), kind="stable")]; k = cand[~used[cand]][0]; used[k] = True; out[j] = k
    return out
def translate(pos, sel, R, mode):
    n = len(pos)
    if mode == "index": u = R.integers(1, n); return (sel + u) % n
    span = pos[-1] - pos[0] + 1; base = sel.min(); rel = pos[sel] - pos[base]; off = R.integers(1, span)
    newp = pos[0] + (pos[base] - pos[0] + off + rel) % span
    return map_orig(pos, newp) if mode == "orig" else map_nodup(pos, newp)
def loci(pipmin=0.0):
    out = []
    for lc, gd in D.groupby("locus", sort=False):
        pp = PIP[(PIP.locus == lc) & (PIP.pip >= pipmin)]; pos_ix = pd.Series(np.arange(len(gd)), index=gd.atlas_variant.to_numpy()); pp = pp[pp.atlas_variant.isin(pos_ix.index)]
        if len(pp) == 0: continue
        w = pp.pip.to_numpy() / pp.pip.sum(); neff = 1 / (w ** 2).sum()
        if neff < 2: continue
        out.append(dict(lc=lc, sel=pos_ix.loc[pp.atlas_variant].to_numpy(), w=w, neff=neff, pos=gd.pos.to_numpy(), gi=gd.index.to_numpy(), pp=pp.reset_index(drop=True),
                        lead=int(np.argmax(gd.chi2.to_numpy())), lead_id=gd.atlas_variant.iat[int(np.argmax(gd.chi2.to_numpy()))]))
    return out
L0 = loci(); P(f"G1 좌위 {len(L0)}개")
def Hfun(d, labcol, ncat, mode_h):
    lab = D.loc[d["gi"], labcol].to_numpy().astype(int)
    return (lambda s: entropy(lab[s], d["w"], ncat)) if mode_h == "hard" else (lambda s: ent_top3(d["gi"][s], d["w"]))
def run_G(LL, mode, R, labcol="lab", ncat=NC, mode_h="hard", nperm=1000):
    ob, nl, dup_rep, dup_frac = [], [], [], []
    for d in LL:
        H = Hfun(d, labcol, ncat, mode_h); o = H(d["sel"]); nul = []; dr = 0; df_ = []
        for _ in range(nperm):
            s2 = translate(d["pos"], d["sel"], R, mode); u = len(np.unique(s2)); dr += u < len(s2); df_.append(1 - u / len(s2)); nul.append(H(s2))
        ob.append(o); nl.append(np.array(nul)); dup_rep.append(dr / nperm); dup_frac.append(np.mean(df_))
    ob = np.array(ob); nl = np.array(nl); mo, mn = ob.mean(), nl.mean(0)
    p_lo = (1 + (mn <= mo).sum()) / (len(mn) + 1); p_hi = (1 + (mn >= mo).sum()) / (len(mn) + 1)
    return dict(ob=ob, nl=nl, mo=mo, mn=mn, p_conc=p_lo, p_two=min(1.0, 2 * min(p_lo, p_hi)), dup_rep=np.array(dup_rep), dup_frac=np.array(dup_frac))
def summ(tag, r):
    above = int((r["ob"] > r["nl"].mean(1)).sum()); sd = r["mn"].std()
    P(f"  {tag:34s} 관측 {r['mo']:.3f} vs 귀무 {r['mn'].mean():.3f} (귀무 평균 SD {sd:.3f}) | 단측(수렴) P {r['p_conc']:.3f} | 양측 P {r['p_two']:.3f} | 대각선 위 {above}/{len(r['ob'])}"
      + (f" | 중복 반복 {r['dup_rep'].mean():.1%}, 중복 위치 {r['dup_frac'].mean():.1%}" if r["dup_rep"].max() > 0 else ""))
    return dict(obs=float(r["mo"]), null=float(r["mn"].mean()), null_sd=float(sd), p_conc=float(r["p_conc"]), p_two=float(r["p_two"]), above=above, n=len(r["ob"]),
                dup_rep=float(r["dup_rep"].mean()), dup_pos=float(r["dup_frac"].mean()))
P("\n=== A·B: G1 엔트로피 (12부류), 귀무 대응 규칙별 ===")
J["G1"] = {}
r_orig = run_G(L0, "orig", rng0); J["G1"]["orig"] = summ("원래 귀무(재현, 시드 20260929)", r_orig)
r_nod = run_G(L0, "nodup", rng); J["G1"]["nodup"] = summ("중복 없는 귀무", r_nod)
r_idx = run_G(L0, "index", rng); J["G1"]["index"] = summ("순번 이동 귀무", r_idx)
d = r_nod["ob"] - r_nod["nl"].mean(1); bs = np.array([rng.choice(d, len(d)).mean() for _ in range(10000)])
J["G1"]["nodup"]["diff"] = float(d.mean()); J["G1"]["nodup"]["diff_ci"] = [float(np.quantile(bs, .025)), float(np.quantile(bs, .975))]
P(f"  좌위별 차이(관측 − 그 좌위 중복 없는 귀무 평균): 평균 {d.mean():+.3f}, 95 % CI {np.quantile(bs, .025):+.3f} ~ {np.quantile(bs, .975):+.3f}")
dz = r_nod["ob"] - r_nod["nl"].mean(1); J["G1"]["nodup"]["frac_lower"] = float(np.mean(dz < 0))
pl = np.array([(1 + (nl <= o).sum()) / (len(nl) + 1) for o, nl in zip(r_nod["ob"], r_nod["nl"])]); J["G1"]["nodup"]["n_nominal_conc"] = int((pl < .05).sum())
P(f"  좌위별 명목 수렴(P < 0.05) {int((pl < .05).sum())}/{len(pl)} (기대 {0.05 * len(pl):.1f})")
loc_tab = pd.DataFrame(dict(locus=[x["lc"] for x in L0], H=r_nod["ob"], H_null_nodup=r_nod["nl"].mean(1), H_null_orig=r_orig["nl"].mean(1), p_conc_nodup=pl, neff=[x["neff"] for x in L0], n_var=[len(x["sel"]) for x in L0]))
P("\n=== C: 수렴 검출력 (CS 변이를 확률 f로 그 좌위 PIP 가중 최빈 이름표로 바꿈; 중복 없는 귀무, 단측 α 0.05, 1,000회) ===")
labs = [D.loc[x["gi"], "lab"].to_numpy().astype(int)[x["sel"]] for x in L0]; modal = [int(np.bincount(l, weights=x["w"], minlength=NC).argmax()) for l, x in zip(labs, L0)]
J["power"] = {}
for f in [0.25, 0.5, 0.75]:
    hit = []; mH = []
    for _ in range(1000):
        Hs = []
        for l, x, m in zip(labs, L0, modal):
            ls = l.copy(); ls[rng.random(len(ls)) < f] = m; Hs.append(entropy(ls, x["w"], NC))
        mh = np.mean(Hs); mH.append(mh); hit.append((1 + (r_nod["mn"] <= mh).sum()) / (len(r_nod["mn"]) + 1) < .05)
    J["power"][str(f)] = dict(power=float(np.mean(hit)), mean_H=float(np.mean(mH)))
    P(f"  f = {f:.2f}: 평균 엔트로피 {np.mean(mH):.3f} | 검출력 {np.mean(hit):.2f}")
P("\n=== D: 선도(창 안 1단계 P 최소) 이름표 vs CS 후보 이름표 (G1 50개 좌위) ===")
def lead_stats(lab_s, w, lab_lead, pp_pip=None, lead_in=None):
    S = float(w[lab_s == lab_lead].sum()); modal_ = int(np.bincount(lab_s, weights=w, minlength=NC).argmax()); return S, int(modal_ != lab_lead)
rows = []; nulS, nulD = [], []
for x in L0:
    lab = D.loc[x["gi"], "lab"].to_numpy().astype(int); ll = lab[x["lead"]]; ls = lab[x["sel"]]; S, dis = lead_stats(ls, x["w"], ll)
    pp = x["pp"]; in_cs = x["lead_id"] in set(pp.atlas_variant); lead_pip = float(pp.pip[pp.atlas_variant == x["lead_id"]].sum())
    hi = pp[(pp.pip >= .1) & (pp.atlas_variant != x["lead_id"])]; hsel = pd.Series(np.arange(len(x["pos"])), index=D.loc[x["gi"], "atlas_variant"].to_numpy()).loc[hi.atlas_variant].to_numpy()
    rows.append(dict(locus=x["lc"], lead_in_cs=in_cs, lead_pip=lead_pip, lead_label=CL[ll], modal_label=CL[int(np.bincount(ls, weights=x["w"], minlength=NC).argmax())], S=S, discord=dis,
                     n_hi=len(hsel), n_hi_diff=int((lab[hsel] != ll).sum()) if len(hsel) else 0))
    allsel = np.concatenate([x["sel"], [x["lead"]]]) if not in_cs else x["sel"].copy()
    li = len(x["sel"]) if not in_cs else int(np.where(x["sel"] == x["lead"])[0][0])
    sN, dN = [], []
    for _ in range(1000):
        s2 = translate(x["pos"], allsel, rng, "nodup"); cs2 = s2[:len(x["sel"])]; S2, d2 = lead_stats(lab[cs2], x["w"], lab[s2[li]]); sN.append(S2); dN.append(d2)
    nulS.append(sN); nulD.append(dN)
LT = pd.DataFrame(rows); nulS, nulD = np.array(nulS), np.array(nulD)
oS, oD = LT.S.mean(), LT.discord.mean(); mS, mD = nulS.mean(0), nulD.mean(0)
J["lead"] = dict(n=len(LT), frac_discord=float(oD), frac_discord_null=float(mD.mean()), p_agree_discord=float((1 + (mD <= oD).sum()) / (len(mD) + 1)),
                 mean_1mS=float(1 - oS), mean_1mS_null=float(1 - mS.mean()), p_agree_S=float((1 + (mS >= oS).sum()) / (len(mS) + 1)),
                 n_lead_in_cs=int(LT.lead_in_cs.sum()), median_lead_pip=float(LT.lead_pip.median()),
                 hi_pairs=int(LT.n_hi.sum()), hi_diff=int(LT.n_hi_diff.sum()), hi_frac_diff=float(LT.n_hi_diff.sum() / max(1, LT.n_hi.sum())), hi_loci=int((LT.n_hi > 0).sum()),
                 frac_1mS_ge50=float(np.mean(1 - LT.S >= .5)))
P(f"  선도 이름표 ≠ PIP 가중 최빈 이름표: {int(LT.discord.sum())}/{len(LT)} 좌위 ({oD:.0%}) vs 위치 맞춤 {mD.mean():.0%} | 단측 P(선도가 더 일치) {J['lead']['p_agree_discord']:.3f}")
P(f"  선도와 다른 이름표에 놓인 사후 가중치 1 − S: 평균 {1 - oS:.2f} vs 위치 맞춤 {1 - mS.mean():.2f} | 단측 P {J['lead']['p_agree_S']:.3f} | 1 − S ≥ 0.5인 좌위 {np.mean(1 - LT.S >= .5):.0%}")
P(f"  선도가 CS 안에 있는 좌위 {int(LT.lead_in_cs.sum())}/{len(LT)}; 선도 PIP 중앙 {LT.lead_pip.median():.2f}")
P(f"  PIP ≥ 0.1 후보(선도 제외) {int(LT.n_hi.sum())}개({int((LT.n_hi > 0).sum())}개 좌위) 중 선도와 이름표가 다른 비율 {J['lead']['hi_frac_diff']:.0%}")
LT.to_csv(OUT/"b01_lead_labels.csv", index=False)
P("\n=== A: G2(세포 × 기전 24범주)와 민감도, 원래 귀무(새 시드) vs 중복 없는 귀무 ===")
J["G2"] = {}; J["sens"] = {}
J["G2"]["orig"] = summ("G2 원래 귀무", run_G(L0, "orig", rng, "lab_cm", 2 * NC)); J["G2"]["nodup"] = summ("G2 중복 없는 귀무", run_G(L0, "nodup", rng, "lab_cm", 2 * NC))
for tag, kw, LL in [("상위 3개 부류 1/3 가중", dict(mode_h="top3", nperm=500), L0), ("보정 없는 원 최대 트랙 부류", dict(labcol="lab_raw", nperm=500), L0), ("PIP ≥ 0.1 변이만", dict(nperm=500), loci(.1))]:
    J["sens"][tag] = {m: summ(f"{tag} [{m}]", run_G(LL, m, rng, **kw)) for m in ["orig", "nodup"]}
loc_tab.to_csv(OUT/"b01_locus_entropy.csv", index=False)
(OUT/"b01_entropy_lead.txt").write_text("\n".join(log), encoding="utf-8")
(OUT/"b01_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
print("완료")
