"""Extract the SNVs of the 75 windows from the larger GWAS (GCST90704647).
Filter: single-base alleles, effective sample size >= 0.8 x maximum, MAF >= 0.01; one row for each position
and allele pair. Checks the sign of z at the 50 stage I leads.
Reads:  <data>/exp3r/raw/GCST90704647.tsv.gz, results/loci.csv, work/rep25/loci.csv, work/*annot.parquet
Writes: <data>/exp1j/noproxy_snvs.parquet, results/j03_qc.txt, j03_numbers.json
Run:    python j03_noproxy_extract.py
"""
import sys, json
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)
ROOT = HERE.parent; DATA = Path("D:/AD_GWAS_Atlas_data"); W = DATA/"work"; EX = DATA/"exp1j"; EX.mkdir(exist_ok=True)
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)

L50 = pd.read_csv(ROOT/"results"/"loci.csv", dtype={"chr": str}); L25 = pd.read_csv(W/"rep25"/"loci.csv", dtype={"chr": str})
L = pd.concat([L50[["locus", "chr", "start", "end"]], L25[["locus", "chr", "start", "end"]]], ignore_index=True); assert len(L) == 75
win = {c: d[["start", "end", "locus"]].to_numpy() for c, d in L.groupby("chr")}

COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "effect_allele_frequency", "variant_id", "rs_id", "N_cases", "N_controls", "Neff_total"]
n_all = n_snv = 0; nmax = 0.0; parts = []; BASES = {"A", "C", "G", "T"}
for ch in pd.read_csv(DATA/"exp3r"/"raw"/"GCST90704647.tsv.gz", sep="\t", usecols=COLS, dtype={"chromosome": str, "effect_allele": str, "other_allele": str}, chunksize=1_000_000):
    n_all += len(ch)
    ch = ch[ch.effect_allele.isin(BASES) & ch.other_allele.isin(BASES)]; n_snv += len(ch); nmax = max(nmax, float(ch.Neff_total.max()))
    for c, ws in win.items():
        x = ch[ch.chromosome == c]
        if len(x) == 0: continue
        p = x.base_pair_location.to_numpy()
        for a, b, lc in ws:
            k = (p >= a) & (p <= b)
            if k.any(): parts.append(x[k].assign(locus=lc))
X = pd.concat(parts, ignore_index=True)
P(f"파일 {n_all:,}행 → SNV {n_snv:,}행 (최대 Neff_total {nmax:,.0f}) → 75개 창 안 {len(X):,}행")
n0 = len(X); X = X[X.Neff_total >= 0.8 * nmax]; n1 = len(X)
X["maf"] = np.minimum(X.effect_allele_frequency, 1 - X.effect_allele_frequency); X = X[X.maf >= 0.01]; n2 = len(X)
X = X[np.isfinite(X.beta) & np.isfinite(X.standard_error) & (X.standard_error > 0)]; n2b = len(X)
X["akey"] = [min(a, b) + max(a, b) for a, b in zip(X.effect_allele, X.other_allele)]
X = X.sort_values("Neff_total", ascending=False).drop_duplicates(["locus", "base_pair_location", "akey"]).sort_values(["locus", "base_pair_location"]).reset_index(drop=True); n3 = len(X)
P(f"  Neff_total ≥ 80% ({0.8 * nmax:,.0f}): {n0:,} → {n1:,} | MAF ≥ 1%: → {n2:,} | β·SE 유한: → {n2b:,} | 중복 제거: → {n3:,}")
J.update(n_file=n_all, n_snv=n_snv, neff_max=nmax, n_window=n0, n_neff=n1, n_maf=n2, n_finite=n2b, n_dedup=n3)
X["chr"] = X.chromosome; X["pos"] = X.base_pair_location.astype(int); X["z_eff"] = X.beta / X.standard_error; X["N_raw"] = X.N_cases + X.N_controls
P(f"  좌위별 변이 수: 중앙 {int(X.groupby('locus').size().median())}, 범위 {int(X.groupby('locus').size().min())}–{int(X.groupby('locus').size().max())}; 변이가 있는 좌위 {X.locus.nunique()}/75")
P(f"  Neff_total(남은 변이): 중앙 {X.Neff_total.median():,.0f}, 최소 {X.Neff_total.min():,.0f} | 환자+대조 수 중앙 {X.N_raw.median():,.0f}")

K = ["atlas_variant", "variant_id", "locus", "pos", "ref", "alt", "effect_allele", "beta", "standard_error", "maf", "chi2"]
A = pd.concat([pd.read_parquet(W/"locus_snps_annot.parquet")[K], pd.read_parquet(W/"rep25"/"snps_annot.parquet")[K]], ignore_index=True)
A["akey"] = [min(a, b) + max(a, b) for a, b in zip(A.ref, A.alt)]; A["z_alt_old"] = A.beta / A.standard_error * np.where(A.effect_allele == A.alt, 1.0, -1.0)
X = X.merge(A[["locus", "pos", "akey", "atlas_variant", "ref", "alt", "z_alt_old"]].rename(columns={"atlas_variant": "atlas_variant_old", "ref": "ref_old", "alt": "alt_old"}), on=["locus", "pos", "akey"], how="left")
X["in_original"] = X.atlas_variant_old.notna()
io = X.in_original; X["z_alt_new_o"] = np.where(io, X.z_eff * np.where(X.effect_allele == X.alt_old, 1.0, -1.0), np.nan)
P(f"\n원래 분석 SNV {len(A):,}개 가운데 새 자료에 남은 것 {int(io.sum()):,} ({io.sum() / len(A):.1%}); 새 자료에만 있는 변이 {int((~io).sum()):,}")
J.update(n_original=int(len(A)), n_common=int(io.sum()), n_new_only=int((~io).sum()))

P("\n=== 점검: 대립유전자 방향 (ALT 기준 z 부호, Bellenguez 대 새 GWAS) ===")
lead = L50.variant_alternate_id.str.replace(r":([ACGT]+):([ACGT]+)$", lambda m: f":{m.group(1)}>{m.group(2)}", regex=True)
LD_ = X[X.atlas_variant_old.isin(set(lead))]
same = np.sign(LD_.z_alt_new_o) == np.sign(LD_.z_alt_old); n_pres = len(LD_); n_disc = int((~same).sum())
P(f"  1단계 선도 변이 50개 가운데 새 분석 변이에 있는 것 {n_pres}개, 부호가 같은 것 {int(same.sum())}개, 다른 것 {n_disc}개")
miss = sorted(set(lead) - set(LD_.atlas_variant_old)); P("  새 분석 변이에 없는 선도 변이: " + (", ".join(miss) if miss else "없음"))
for r in LD_[~same].itertuples(): P(f"    부호 다름: {r.locus} {r.atlas_variant_old} z {r.z_alt_old:+.2f} → {r.z_alt_new_o:+.2f}")
big = X[io & (X.z_alt_old.abs() >= 4)]; cs_ = float((np.sign(big.z_alt_new_o) == np.sign(big.z_alt_old)).mean())
rz = float(np.corrcoef(X.z_alt_old[io], X.z_alt_new_o[io])[0, 1])
P(f"  기술: 공통 변이의 z 상관 {rz:.3f}; Bellenguez |z| ≥ 4인 공통 변이 {len(big):,}개의 부호 일치 {cs_:.3f}")
J.update(lead_present=n_pres, lead_same=int(same.sum()), lead_discordant=n_disc, z_corr_common=rz, sign_conc_z4=cs_, n_z4=int(len(big)))
STOP = n_disc >= 2
J["stop_allele_orientation"] = bool(STOP)
P("  → " + ("멈춤 조건에 걸림(부호가 다른 선도 변이 2개 이상). 미세매핑을 돌리지 않는다." if STOP else "통과."))
X.drop(columns=["akey"]).to_parquet(EX/"noproxy_snvs.parquet", index=False)
(OUT/"j03_qc.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j03_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
if STOP: sys.exit(2)
