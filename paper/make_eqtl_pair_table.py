# [public version]
"""Values for the signal-gene pairs whose overlap with a brain cell-type eQTL credible set meets the
shared-variant criterion (PIP product >= 0.01).
Reads:  exp1h/results/h01_signals.csv, h01_candidates.csv; exp1j/results/j01_pairs.csv, j02_unit_hits.csv,
        j02_converging_signals.csv, j05_signals.csv; exp1l/results/part2/m05_units.csv, m15_converging.json,
        m16_picalm.json
Writes: paper/eqtl_pair_table.json
Run:    python make_eqtl_pair_table.py
"""
import json
from pathlib import Path
import pandas as pd

P = Path(__file__).resolve().parent; R = Path(__file__).resolve().parents[1]
H1 = R / "exp1h" / "results"; J1 = R / "exp1j" / "results"; L2 = R / "exp1l" / "results" / "part2"
MU = pd.read_csv(L2 / "m05_units.csv").set_index(["signal", "egene"]); PIC = json.loads((L2 / "m16_picalm.json").read_text(encoding="utf-8")); CV15 = json.loads((L2 / "m15_converging.json").read_text(encoding="utf-8"))
PR = pd.read_csv(J1 / "j01_pairs.csv"); UH = pd.read_csv(J1 / "j02_unit_hits.csv"); CV = pd.read_csv(J1 / "j02_converging_signals.csv")
SG = pd.read_csv(H1 / "h01_signals.csv").set_index("signal"); CA = pd.read_csv(H1 / "h01_candidates.csv")
BIG = pd.read_csv(J1 / "j05_signals.csv").set_index("signal").category
LAB = CA.drop_duplicates("atlas_variant").set_index("atlas_variant").label_en.replace({"glia": "astrocyte/glioma"})
RS = CA.drop_duplicates("atlas_variant").set_index("atlas_variant").variant_id
MSC = SG.rep_msc.to_dict()
CT = {"mic": "Microglia", "mic_sorted": "Sorted microglia", "exc": "Excitatory neurons", "inh": "Inhibitory neurons", "ast": "Astrocytes", "oli": "Oligodendrocytes", "opc": "OPCs"}
ORDER = ["mic", "mic_sorted", "exc", "ast", "oli"]
MATCH = {"mic": "myeloid", "mic_sorted": "myeloid", "exc": "neurons", "inh": "neurons", "ast": "astrocyte/glioma"}
conv = set(zip(CV[CV.converging].signal, CV[CV.converging].egene))
ps = PR[PR.pass_max].copy()
rows, js = [], []
for (sig, gene), d in ps.groupby(["signal", "egene"], sort=False):
    d = d.sort_values("clpp_max", ascending=False); t = d.iloc[0]; u = UH[(UH.signal == sig) & (UH.egene == gene)].iloc[0]; s = SG.loc[sig]
    cts = sorted(d.celltype, key=ORDER.index); sign = set(d.top_risk_effect_sign)
    assert len(sign) == 1 and d.top_variant.nunique() == 1 and u.top_rep == t.top_variant, (sig, gene)
    lab = LAB[t.top_variant]; rs = t.top_rsid; mu = MU.loc[(sig, gene)]
    assert mu.top_rep == t.top_variant and mu.top_near_body == u.top_near_body == mu.t_near_c and mu.near_body == mu.near_c, (sig, gene)
    pic = gene == "PICALM"; adp = f"{t.top_ad_pip:.4f}" if pic else f"{t.top_ad_pip:.2f}"
    name = t.locus_name.replace(" / ", "/")
    locus = "/".join(f"*{x}*" for x in name.split("/")) + ("" if t.is_primary else ", secondary") + ("‡" if (sig, gene) in conv else "") + ("§" if BIG[sig] == "담는 CS 없음" else "")
    miss = "†" if (MSC.get(sig) == "missense_variant" and SG.loc[sig, "rep_rsid"] == rs) else ""
    rows.append(dict(key=(ORDER.index(cts[0]), -t.clpp_max), grp=cts[0], locus=locus, eff=(f"{s.neff:.5f}" if 1.95 <= s.neff < 2 else f"{s.neff:.1f}"), var=f"{rs}{miss}", pips=f"{adp}," + chr(160) + " / ".join(f"{d[d.celltype == c].top_eqtl_pip.iat[0]:.2f}" for c in cts), clpp=" / ".join(f"{d[d.celltype == c].clpp_max.iat[0]:.3f}" for c in cts),
                     gene=f"*{gene}*", cell=", ".join(CT[c] for c in cts) if len(cts) == 1 else "; ".join(CT[c].lower() if i else CT[c] for i, c in enumerate(cts)),
                     direction="Higher" if sign.pop() > 0 else "Lower", near=f"*{u.top_near_body}*", rank=f"{int(mu.t_rank_pc)} of {int(mu.t_n_pc)}"))
    js.append(dict(signal=sig, locus=t.locus_name, gene=gene, celltypes=cts, clpp=float(t.clpp_max), ad_pip=float(t.top_ad_pip), eqtl_pip=float(t.top_eqtl_pip), top_rsid=rs, n_cand=int(s.n_cand), neff=float(s.neff),
                   risk_sign=float(d.top_risk_effect_sign.iloc[0]), rep_differs=bool(u.rep != u.top_rep), rep_same_result=bool(u.near_body == u.top_near_body and u.rank_all == u.top_rank_all and u.n_genes == u.top_n_genes), near_body=u.top_near_body, hit_body=bool(mu.t_hit_near), rank=int(u.top_rank_all), n_genes=int(u.top_n_genes), rank_pc=int(mu.t_rank_pc), n_pc=int(mu.t_n_pc), hit_pred=bool(mu.t_hit_top), top_gene=str(mu.t_top_gene),
                   cmp_rsid=str(mu.rep_rsid), cmp_rank_pc=int(mu.rank_pc), cmp_n_pc=int(mu.n_pc), cmp_hit_near=bool(mu.hit_near), cmp_hit_top=bool(mu.hit_top), cmp_top_gene=str(mu.top_gene), label=lab,
                   label_matches=[MATCH.get(c) == lab for c in cts], converging=(sig, gene) in conv, primary=bool(t.is_primary), larger_gwas=BIG[sig]))
rows.sort(key=lambda r: r["key"])
pv = PIC["variants"]; a_, b_ = pv["rs3851179"], pv["rs10792832"]; ip = next(i for i, r in enumerate(rows) if r["gene"] == "*PICALM*")
assert rows[ip]["var"] == "rs3851179" and abs(a_["product"] - float(rows[ip]["clpp"])) < 5e-4 and f"{a_['rank_pc']} of {a_['n_pc']}" == rows[ip]["rank"] and a_["nearest_pc_gene"] == b_["nearest_pc_gene"] == "EED"
rows.insert(ip + 1, dict(key=rows[ip]["key"], grp=rows[ip]["grp"], locus="", eff="", var="rs10792832", pips=f"{b_['ad_pip']:.4f}," + chr(160) + f"{b_['eqtl_pip']:.2f}", clpp=f"{b_['product']:.3f}", gene="*PICALM*", cell=rows[ip]["cell"],
                         direction="Lower" if b_["eqtl_effect_risk"] < 0 else "Higher", near=f"*{b_['nearest_pc_gene']}*", rank=f"{b_['rank_pc']} of {b_['n_pc']}"))
assert rows[ip]["direction"] == rows[ip + 1]["direction"] == "Lower"
GROUP = {"mic": "Microglia, single-nucleus", "mic_sorted": "Microglia, sorted", "exc": "Excitatory neurons", "ast": "Astrocytes", "oli": "Oligodendrocytes** (and *APH1B*, above)"}
MARK = "¶"
for r in rows:
    if r["gene"] == "*JAZF1*": assert r["rank"] == "1 of 4"; r["rank"] = r["rank"] + MARK
assert sum(r["rank"].endswith(MARK) for r in rows) == 1
head = "| Locus | Effective candidates | Shared variant | AD PIP, eQTL PIP | PIP product | eQTL gene | Expression with risk allele | Nearest gene | Rank of eQTL gene |"
lines = [head]
for g in ORDER:
    rr = [r for r in rows if r["grp"] == g]
    if rr: lines += [f"| **{GROUP[g]}" + ("" if GROUP[g].endswith(")") else "**") + " |  |  |  |  |  |  |  |  |"] + [f"| {r['locus']} | {r['eff']} | {r['var']} | {r['pips']} | {r['clpp']} | {r['gene']} | {r['direction']} | {r['near']} | {r['rank']} |" for r in rr]
assert len(lines) == 1 + len(rows) + len({r["grp"] for r in rows}) and len(rows) == len(js) + 1
ace = next(j for j in js if j["gene"] == "ACE"); jaz = next(j for j in js if j["gene"] == "JAZF1"); differs = sorted(j["gene"] for j in js if j["cmp_rsid"] != j["top_rsid"]); assert differs == ["ACE", "JAZF1"]
assert ace["cmp_rank_pc"] == ace["rank_pc"] == 1 and (jaz["rank_pc"], jaz["cmp_rank_pc"], jaz["cmp_n_pc"]) == (1, 2, 4) and all(j["cmp_hit_near"] == j["hit_body"] for j in js)
n_match = sum(any(j["label_matches"]) for j in js)
assert sum(j["cmp_hit_near"] for j in js) == 14 and sum(j["cmp_hit_top"] for j in js) == 9 and sum(j["hit_pred"] for j in js) == 10
summ = dict(n_pairs=len(js), n_signals=len({j["signal"] for j in js}), n_overlaps=int(len(ps)), near_hits=sum(j["cmp_hit_near"] for j in js), pred_hits=sum(j["cmp_hit_top"] for j in js), near_hits_table_variant=sum(j["hit_body"] for j in js), pred_hits_table_variant=sum(j["hit_pred"] for j in js),
            n_overlaps_ge01=int((ps.clpp_max >= 0.1).sum()), n_pairs_ge01=int(ps[ps.clpp_max >= 0.1].drop_duplicates(["signal", "egene"]).shape[0]), n_signals_ge01=int(ps[ps.clpp_max >= 0.1].signal.nunique()), converging_m15=CV15,
            picalm=dict(r2=PIC["r2"], neff=PIC["neff"], pip_sum=PIC["pip_sum"], distance_bp=PIC["distance_bp"], variants=PIC["variants"]),
            higher_overlaps=int((ps.top_risk_effect_sign > 0).sum()), lower_overlaps=int((ps.top_risk_effect_sign < 0).sum()),
            signals_mic=int(ps[ps.celltype.isin(["mic", "mic_sorted"])].signal.nunique()), signals_mic_sn=int(ps[ps.celltype == "mic"].signal.nunique()), signals_mic_sorted=int(ps[ps.celltype == "mic_sorted"].signal.nunique()),
            signals_exc=int(ps[ps.celltype == "exc"].signal.nunique()), signals_ast=int(ps[ps.celltype == "ast"].signal.nunique()), signals_oli=int(ps[ps.celltype == "oli"].signal.nunique()),
            signals_inh=int(ps[ps.celltype == "inh"].signal.nunique()), signals_opc=int(ps[ps.celltype == "opc"].signal.nunique()),
            clpp_min=float(ps.clpp_max.min()), clpp_max=float(ps.clpp_max.max()), n_clpp_ge01=int((ps.clpp_max >= 0.1).sum()),
            pairs_label_match=n_match, overlaps_with_class=int(ps.celltype.isin(list(MATCH)).sum()),
            overlaps_label_match=int(sum(MATCH.get(r.celltype) == LAB[r.top_variant] for r in ps.itertuples())),
            neff_lt2_signals=int((SG.loc[sorted({j['signal'] for j in js})].neff < 2).sum()), converging=sum(j["converging"] for j in js),
            larger_gwas={k: int(v) for k, v in BIG[sorted({j['signal'] for j in js})].value_counts().items()},
            not_recovered=sorted({j['locus'] for j in js if j['larger_gwas'] == '담는 CS 없음'}), rep_differs=sorted(j['locus'] for j in js if j['rep_differs']), rep_same_result=all(j['rep_same_result'] for j in js),
            neff_picalm=float(SG.loc[[j['signal'] for j in js if j['gene'] == 'PICALM'][0]].neff), converging_recovered=all(j['larger_gwas'] == '일관된 A' for j in js if j['converging']))
(P / "eqtl_pair_table.json").write_text(json.dumps(dict(summary=summ, rows=js), ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps(summ, ensure_ascii=False, indent=1))
for j in js:
    print(j["locus"], j["gene"], j["celltypes"], "label:", j["label"], "match:", j["label_matches"])
