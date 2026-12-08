"""Credible sets that do not contain the lead variant: number above the 95th percentile, expected number and exact P.

For each credible set, the stored table gives the percentile of the direction-profile correlation of its
highest-PIP variant with the lead among distance-matched random SNVs, and the probability of a percentile of
at least 0.95 under the null. The number expected is the sum of these probabilities; the exact P is the upper
tail of the Poisson-binomial distribution. Computed for the regions in which fine-mapping converged, for all
regions, and for the two regions in which it did not converge.

Reads:  exp1e/results/e15_secondary_cs/posthoc_secondary_cs.csv
Writes: exp1n/results/o03_secondary_cs_counts.csv, o03_secondary_cs_rows.csv
Run:    python o03_secondary_cs_counts.py
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/"exp1n"/"results"; OUT.mkdir(parents=True, exist_ok=True)
TWO = ("L006_chr11_60254k", "L028_chr16_30010k")
SEC = pd.read_csv(ROOT/"exp1e"/"results"/"e15_secondary_cs"/"posthoc_secondary_cs.csv")
assert set(SEC[SEC.ld_mismatch_locus == "yes"].locus) == set(TWO)

def pois_binom_tail(ps, k):
    dist = np.zeros(len(ps) + 1); dist[0] = 1.0
    for p in ps: dist[1:] = dist[1:] * (1 - p) + dist[:-1] * p; dist[0] *= (1 - p)
    return float(dist[k:].sum())

rows = []
for name, sub in [("regions in which fine-mapping converged", SEC[SEC.ld_mismatch_locus == "no"]), ("all regions", SEC), ("regions in which fine-mapping did not converge", SEC[SEC.ld_mismatch_locus == "yes"])]:
    k = int((sub.percentile >= .95).sum())
    rows.append(dict(set=name, n_credible_sets=len(sub), n_percentile_ge_0_95=k, expected=float(sub.null_prob_pct_ge_0_95.sum()), exact_p=pois_binom_tail(sub.null_prob_pct_ge_0_95.to_numpy(), k),
                     n_single_variant=int((sub.cs_size == 1).sum())))
T = pd.DataFrame(rows); T.to_csv(OUT/"o03_secondary_cs_counts.csv", index=False)
SEC[SEC.percentile >= .95].sort_values(["ld_mismatch_locus", "percentile", "rho_dir"], ascending=[True, False, False]).to_csv(OUT/"o03_secondary_cs_rows.csv", index=False)
print(T.to_string(index=False))
