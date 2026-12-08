"""Counts over the analysed signals by single-/multi-candidate group.

Counts single- and multi-candidate signals (primary and secondary, regions, PIP of the single candidates,
consequences, missense candidates), numbers of candidates and n80 of the multi-candidate signals, signals at
which the class of the representative variant carries at most half of the posterior weight, signals with a
brain cell-type eQTL (all and microglial) in each group, signals at which the eQTL gene is both the nearest
and the top-ranked gene, and the outcome of each group in the larger GWAS.

Reads:  exp1n/results/o01_signals.csv
Writes: exp1n/results/o02_counts.json, o02_counts.txt
Run:    python o02_signal_counts.py   (after o01_signal_tables.py)
"""
import json
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parents[2]/"exp1n"/"results"
NOT_DETECTED = "no credible set with the variant or a correlated variant"
S = pd.read_csv(OUT/"o01_signals.csv", encoding="utf-8-sig")
S = S[S.analyzed].copy()
for c in ("representative_is_gwas_lead", "representative_missense", "has_brain_eqtl", "microglial_eqtl", "eqtl_gene_is_nearest_and_top_ranked", "larger_gwas_detected"): S[c] = S[c].astype(str) == "True"
one = S[S.signal_group == "single-candidate"]; many = S[S.signal_group == "multi-candidate"]
mid = many[many.n_effective_candidates < 2]; big = many[many.n_effective_candidates >= 2]
def names(d): return sorted(d.signal_name_ad)

cnt = dict(
    n_signals=len(S), n_regions=int(S.region_id.nunique()), n_candidates_total=int(S.n_candidates.sum()),
    single=len(one), multi=len(many), multi_lt2=len(mid), multi_ge2=len(big),
    single_primary=int((one.association_rank_in_region == 1).sum()), single_secondary=int((one.association_rank_in_region > 1).sum()), single_regions=int(one.region_id.nunique()),
    multi_primary=int((many.association_rank_in_region == 1).sum()), multi_secondary=int((many.association_rank_in_region > 1).sum()),
    single_rep_is_lead=int(one.representative_is_gwas_lead.sum()), multi_rep_is_lead=int(many.representative_is_gwas_lead.sum()),
    single_pip_min=round(float(one.max_pip.min()), 3), single_pip_max=round(float(one.max_pip.max()), 3), single_pip_median=round(float(one.max_pip.median()), 3),
    single_pip_ge_099=int((one.max_pip >= .99).sum()),
    single_pip_lt_099={r.signal_name_ad: round(float(r.max_pip), 3) for r in one[one.max_pip < .99].sort_values("max_pip").itertuples()},
    single_consequence={k: int(v) for k, v in one.representative_consequence.value_counts().items()},
    single_missense=names(one[one.representative_missense]), multi_missense=names(many[many.representative_missense]),
    single_brain_eqtl=names(one[one.has_brain_eqtl]), multi_brain_eqtl=names(many[many.has_brain_eqtl]),
    single_all_agree=names(one[one.eqtl_gene_is_nearest_and_top_ranked]), multi_all_agree=names(many[many.eqtl_gene_is_nearest_and_top_ranked]), multi_lt2_all_agree=names(mid[mid.eqtl_gene_is_nearest_and_top_ranked]),
    single_nearest_is_top_ranked=int((one.nearest_gene_body == one.top_ranked_gene).sum()),
    single_larger_one_variant=int((one.larger_gwas_n_candidates == 1).sum()), single_larger_two=names(one[one.larger_gwas_n_candidates == 2]),
    single_larger_two_top_pip={r.signal_name_ad: round(float(r.larger_gwas_top_pip), 2) for r in one[one.larger_gwas_n_candidates == 2].itertuples()},
    single_larger_not_detected=names(one[one.larger_gwas_outcome == NOT_DETECTED]), single_larger_detected=int(one.larger_gwas_detected.sum()),
    multi_n_median=float(many.n_candidates.median()), multi_n_min=int(many.n_candidates.min()), multi_n_max=int(many.n_candidates.max()),
    multi_n80_le5=int((many.n80 <= 5).sum()), multi_n80_le10=int((many.n80 <= 10).sum()), multi_n80_median=float(many.n80.median()),
    multi_rep_class_le_half=int((many.weight_on_representative_class <= .5).sum()), multi_rep_class_gt_half=int((many.weight_on_representative_class > .5).sum()),
    ge2_rep_class_le_half=int((big.weight_on_representative_class <= .5).sum()), lt2_rep_class_le_half=names(mid[mid.weight_on_representative_class <= .5]),
    single_rep_class_le_half=int((one.weight_on_representative_class <= .5).sum()),
    multi_larger={k: int(v) for k, v in many.larger_gwas_outcome.value_counts().items()},
    multi_lt2_n_candidates={r.signal_name_ad: int(r.n_candidates) for r in mid.sort_values("largest_weight", ascending=False).itertuples()},
    multi_lt2_largest_weight={r.signal_name_ad: round(r.largest_weight, 2) for r in mid.sort_values("largest_weight", ascending=False).itertuples()},
    multi_lt2_larger_one_variant=names(mid[mid.larger_gwas_n_candidates == 1]), multi_lt2_larger_not_detected=names(mid[mid.larger_gwas_outcome == NOT_DETECTED]),
    multi_largest_weight_gt_085=names(many[many.largest_weight > .85]),
    microglial_eqtl_signals=int(S.microglial_eqtl.sum()), eqtl_signals=int(S.has_brain_eqtl.sum()),
)

def cell(d, extra=None, n80=False):
    out = dict(n=len(d), signals=names(d))
    if n80: out.update(n80_le5=int((d.n80 <= 5).sum()), n80_le5_signals=names(d[d.n80 <= 5]))
    out.update(extra or {}); return out
se, sn, me, mn = one[one.has_brain_eqtl], one[~one.has_brain_eqtl], many[many.has_brain_eqtl], many[~many.has_brain_eqtl]
agree = "eqtl_gene_is_nearest_and_top_ranked"
four = dict(
    cells=dict(single_eqtl=cell(se, dict(all_agree=names(se[se[agree]]))), single_no_eqtl=cell(sn, dict(missense=names(sn[sn.representative_missense]))),
               multi_eqtl=cell(me, dict(all_agree=names(me[me[agree]]), all_agree_fewer_than_two_effective=names(me[me[agree] & (me.n_effective_candidates < 2)])), n80=True),
               multi_no_eqtl=cell(mn, dict(missense=names(mn[mn.representative_missense])), n80=True)),
    microglial_eqtl=dict(n=int(S.microglial_eqtl.sum()), single=names(one[one.microglial_eqtl]), multi=names(many[many.microglial_eqtl])),
)
(OUT/"o02_counts.json").write_text(json.dumps(dict(counts=cnt, groups_by_eqtl=four), ensure_ascii=False, indent=1), encoding="utf-8")
lines = [f"{k}: {v}" for k, v in cnt.items()]
lines += [f"{k}: n = {v['n']}" + "".join(f"; {a} = {b}" for a, b in v.items() if a not in ("n", "signals")) for k, v in four["cells"].items()]
lines += [f"microglial_eqtl: {four['microglial_eqtl']}"]
(OUT/"o02_counts.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
