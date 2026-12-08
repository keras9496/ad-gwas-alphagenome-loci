"""Signals at which all lines of evidence give one gene, among the analysed signals: signal-gene pairs meeting
the shared-variant criterion with fewer than two effective candidates at which the candidates whose nearest
gene, and whose top-ranked gene, is the eQTL gene carry more than half of the posterior weight.
Reads:  results/part2/i01_pip/i01_candidates.csv, h01_pip/h01_signals.csv; exp1j/results/j01_pairs.csv,
        j02_converging_signals.csv; exp1h/results/h01_loci.csv, h01_signals.csv
Writes: results/part2/m15_converging.json
Run:    python m15_converging.py [output file]
"""
import sys, json
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P2 = RES/"part2"; OUTF = Path(sys.argv[1]) if len(sys.argv) > 1 else P2/"m15_converging.json"
ca = pd.read_csv(P2/"i01_pip"/"i01_candidates.csv"); sg = pd.read_csv(P2/"h01_pip"/"h01_signals.csv").set_index("signal"); PR = pd.read_csv(J1/"j01_pairs.csv"); NM = pd.read_csv(H1/"h01_loci.csv").set_index("locus").locus_name
old = pd.read_csv(J1/"j02_converging_signals.csv"); old5 = set(old[old.converging].signal + "|" + old[old.converging].egene)
hit = []
for r in PR[PR.pass_max].drop_duplicates(["signal", "egene"]).itertuples():
    cc = ca[ca.signal == r.signal]; w = cc.w / cc.w.sum(); ns_, ps_ = float(w[cc.near_body == r.egene].sum()), float(w[cc.pred_gene == r.egene].sum())
    if sg.neff[r.signal] < 2 and sg.locus[r.signal] not in TWO and ns_ > 0.5 and ps_ > 0.5: hit.append(r.signal + "|" + r.egene)
print("모든 근거가 모인 신호(새 동률 규칙, 83개 기준):", len(hit), "| j02와 같음:", set(hit) == old5, "|", ", ".join(NM.get(s.split("|")[0], s) + " " + s.split("|")[2] for s in sorted(hit)))
old_s = pd.read_csv(H1/"h01_signals.csv").set_index("signal"); ch = sg[(sg.pred_gene.fillna("") != old_s.pred_gene.reindex(sg.index).fillna(""))]
print("신호 단위 예측 유전자가 바뀐 신호:", "; ".join(f"{NM.get(r.locus, r.locus)} CS{r.cs}: {old_s.pred_gene[s]} → {r.pred_gene} (몫 {old_s.pred_gene_share[s]:.2f} → {r.pred_gene_share:.2f}){' [두 영역]' if r.locus in TWO else ''}" for s, r in ch.iterrows()))
json.dump(dict(converging=sorted(hit), same_as_v7=set(hit) == old5, pred_gene_changed=list(ch.index)), open(OUTF, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
