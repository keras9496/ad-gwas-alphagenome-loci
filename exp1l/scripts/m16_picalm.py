"""The two candidates of the PICALM signal side by side: PIP, predicted class, rank of each candidate gene,
nearest gene, predicted direction in myeloid tracks, eQTL PIP, and LD between them.
Reads:  exp1h/results/h01_candidates.csv, h01_fungen_matches.csv; <data>/exp1e/signed/, exp1e/ct/tracks_RNA_SEQ.csv,
        work/locus_snps_annot.parquet, work/s2/L002_chr11_86156k_{R.bin,z.csv}, ref/gencode.v46.annotation.gtf.gz
Writes: results/part2/m16_picalm.json, m16_picalm.txt
Run:    python m16_picalm.py
"""
import sys, json, glob, gzip, re
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
P = Tee(); P2 = RES/"part2"; W = Path("D:/AD_GWAS_Atlas_data/work"); X = Path("D:/AD_GWAS_Atlas_data/exp1e"); E1E = ROOT/"exp1e"
LOC = "L002_chr11_86156k"; SIG = LOC + "|CS1"; VARS = {"rs10792832": "chr11:86156833:A>G", "rs3851179": "chr11:86157598:T>C"}
G = []; RN = re.compile(r'gene_name "([^"]+)"'); RT = re.compile(r'gene_type "([^"]+)"'); RI = re.compile(r'gene_id "([^".]+)')
with gzip.open("D:/AD_GWAS_Atlas_data/ref/gencode.v46.annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        a = line.split("\t", 9)
        if a[2] != "gene" or a[0] != "chr11": continue
        G.append((a[0], int(a[3]), int(a[4]), a[6], RN.search(a[8]).group(1), RI.search(a[8]).group(1), RT.search(a[8]).group(1)))
G = pd.DataFrame(G, columns=["chr", "start", "end", "strand", "name", "gid", "gtype"]); G["tss"] = np.where(G.strand == "+", G.start, G.end); Gpc = G[G.gtype == "protein_coding"]; PC = set(Gpc.name) | set(Gpc.gid)
src = (E1E/"scripts"/"e07_celltype_tests.py").read_text(encoding="utf-8"); g_ = {"re": re}; exec(src[src.index("CLASS_RULES = ["):src.index("TR = pd.read_csv")], g_)
TR = pd.read_csv(X/"ct"/"tracks_RNA_SEQ.csv"); TR["cls"] = TR.biosample_name.astype(str).map(g_["cls"]); MY = (TR.cls == "골수계").to_numpy(); assert int(MY.sum()) == 6 and len(TR) == 371
CA = pd.read_csv(H1/"h01_candidates.csv"); c = CA[CA.signal == SIG].set_index("variant_id"); assert sorted(c.index) == sorted(VARS) and all(c.atlas_variant[k] == v for k, v in VARS.items())
FM = pd.read_csv(H1/"h01_fungen_matches.csv"); fm = FM[(FM.signal == SIG) & (FM.egene == "PICALM") & (FM.dataset == "Fujita") & (FM.context == "mic") & FM.in_ad_cs].set_index("variant_id")
A = pd.read_parquet(W/"locus_snps_annot.parquet")[["atlas_variant", "variant_id", "pos", "chi2", "ref", "alt", "effect_allele", "beta"]].drop_duplicates("atlas_variant").set_index("variant_id")
z = pd.read_csv(W/"s2"/f"{LOC}_z.csv"); n = len(z); R = np.fromfile(W/"s2"/f"{LOC}_R.bin", dtype=np.float32); assert R.size == n * n, (R.size, n); R = R.reshape(n, n); assert abs(float(R[0, 0]) - 1) < 1e-6 and np.allclose(R[:50, :50], R[:50, :50].T, atol=1e-6)
idcol = "atlas_variant" if "atlas_variant" in z.columns else z.columns[0]; ii = [int(np.where(z[idcol].to_numpy() == VARS[k])[0][0]) for k in VARS]; r2 = float(R[ii[0], ii[1]] ** 2)
rows = {}
for f in sorted(glob.glob(str(X/"signed"/"part_*.npz"))):
    zz = np.load(f, allow_pickle=True); keep = np.isin(zz["variant"], list(VARS.values()))
    if keep.any():
        for v, g, q in zip(zz["variant"][keep], zz["gene"][keep], zz["Q"][keep].astype(np.float32)): rows.setdefault(v, {})[g] = q
out = {"signal": SIG, "r2": r2, "distance_bp": abs(int(A.pos["rs10792832"]) - int(A.pos["rs3851179"])), "variants": {}}
for rs, v in VARS.items():
    q = rows[v]; t = pd.DataFrame([(g, float(np.abs(x).max()), float(np.abs(x).mean())) for g, x in q.items()], columns=["gene", "mx", "mn"])
    allr = t.sort_values(["mx", "mn", "gene"], ascending=[False, False, True]).reset_index(drop=True); pc = allr[allr.gene.isin(PC)].reset_index(drop=True)
    pos = int(A.pos[rs]); a = A.loc[rs]; s_risk = float(np.sign(a.beta) if a.effect_allele == a.alt else -np.sign(a.beta)); risk = a.alt if s_risk > 0 else a.ref
    gg = Gpc.copy(); gg["db"] = np.where((gg.start <= pos) & (pos <= gg.end), 0, np.minimum((gg.start - pos).abs(), (gg.end - pos).abs())); gg["dtss"] = (gg.tss - pos).abs(); near = gg.sort_values(["db", "dtss", "name"]).iloc[0]
    pm = s_risk * q["PICALM"][MY]; cls_mean = {str(k): float((s_risk * q["PICALM"][(TR.cls == k).to_numpy()]).mean()) for k in TR.cls.unique()}
    d = dict(atlas_variant=v, pos=pos, chi2=float(a.chi2), ad_pip=float(c.pip[rs]), weight=float(c.w[rs]), is_rep=bool(c.is_rep[rs]), label=str(c.label_en[rs]), risk_allele=str(risk),
             eqtl_pip=float(fm.eqtl_pip[rs]), product=float(c.pip[rs] * fm.eqtl_pip[rs]), eqtl_effect_risk=float(np.sign(fm.effect_alt_ad[rs]) * s_risk) if "effect_alt_ad" in fm.columns else None,
             nearest_pc_gene=str(near["name"]), nearest_tss_distance=int(near["dtss"]), picalm_tss_distance=int(abs(int(Gpc[Gpc.name == "PICALM"].tss.iat[0]) - pos)),
             n_genes=int(len(allr)), rank_all=int(np.where(allr.gene.to_numpy() == "PICALM")[0][0]) + 1, n_pc=int(len(pc)), rank_pc=int(np.where(pc.gene.to_numpy() == "PICALM")[0][0]) + 1, top_pc_gene=str(pc.gene.iat[0]),
             picalm_maxabs=float(allr[allr.gene == "PICALM"].mx.iat[0]), myeloid_mean_risk=float(pm.mean()), myeloid_n_negative=int((pm < 0).sum()), class_mean_risk=cls_mean)
    out["variants"][rs] = d
    P(f"{rs} ({v}) 위험 대립유전자 {risk} | AD PIP {d['ad_pip']:.4f} (가중치 {d['weight']:.4f}) | eQTL PIP {d['eqtl_pip']:.3f} | 곱 {d['product']:.3f} | 가까운 유전자 {d['nearest_pc_gene']} (TSS {d['nearest_tss_distance'] / 1e3:.1f} kb), PICALM TSS {d['picalm_tss_distance'] / 1e3:.1f} kb"
      f" | PICALM 순위: 모든 유전자 {d['rank_all']}/{d['n_genes']}, 단백질 암호화 {d['rank_pc']}/{d['n_pc']} (1위 {d['top_pc_gene']}) | 골수계 여섯 트랙 평균 {d['myeloid_mean_risk']:+.3f} (음수 {d['myeloid_n_negative']}/6) | 예측 부류 {d['label']} | 대표 변이 {d['is_rep']}")
genes = Gpc[(Gpc.end >= 85.90e6) & (Gpc.start <= 86.30e6)].sort_values("start"); out["genes"] = [dict(name=r["name"], start=int(r.start), end=int(r.end), strand=r.strand, tss=int(r.tss)) for _, r in genes.iterrows()]
P(f"두 변이의 r² (미세매핑에 쓴 LD 행렬) {r2:.4f}, 거리 {out['distance_bp']} bp | 85.90–86.30 Mb의 단백질 암호화 유전자: " + ", ".join(f"{r['name']}({r.strand})" for _, r in genes.iterrows()))
neff = float(1 / (c.w ** 2).sum()); out["neff"] = neff; out["pip_sum"] = float(c.pip.sum()); P(f"유효 후보 수 {neff:.6f}, 신뢰 집합 안 PIP 합 {out['pip_sum']:.4f}")
(P2/"m16_picalm.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8"); P.save(P2/"m16_picalm.txt")
