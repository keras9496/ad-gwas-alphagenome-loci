"""Larger GWAS: match to the reference panel, LD matrices (as in scripts/s02_ld_tss.py), checks (recomputed LD
against the stored matrices; allele-frequency differences), and SuSiE-RSS by scripts/s15_susie.R with the
paths replaced (n = median effective sample size of the locus; also with the median number of cases plus
controls).
Reads:  <data>/exp1j/noproxy_snvs.parquet, work/loci_eur.*, work/rep25/eur.*, work/ld/; exp1h/results/h01_signals.csv
Writes: <data>/exp1j/s2_noproxy/, exp1j/s2_noproxy_rawN/, exp1j/noproxy_analysis_snvs.parquet, exp1j/rep_r2.parquet,
        results/j04_qc.txt, j04_susie_log.txt, j04_numbers.json
Run:    python j04_noproxy_ld_susie.py [prep|susie|all]
"""
import sys, json, subprocess, os
import numpy as np, pandas as pd
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; ROOT = HERE.parent
DATA = Path("D:/AD_GWAS_Atlas_data"); W = DATA/"work"; EX = DATA/"exp1j"; S2 = EX/"s2_noproxy"; S2R = EX/"s2_noproxy_rawN"; TMP = EX/"tmp"
for d in (S2, S2R, TMP): d.mkdir(exist_ok=True)
PL = str(DATA/"tools"/"plink2.exe"); RS = "Rscript"; RLIB = os.environ.get("R_LIBS_USER", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
log = []; J = {}
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)

def prep():
    L50 = pd.read_csv(ROOT/"results"/"loci.csv", dtype={"chr": str}); L25 = pd.read_csv(W/"rep25"/"loci.csv", dtype={"chr": str})
    L = pd.concat([L50[["locus", "chr", "start", "end"]].assign(pfile=str(W/"loci_eur")), L25[["locus", "chr", "start", "end"]].assign(pfile=str(W/"rep25"/"eur"))], ignore_index=True)
    X = pd.read_parquet(EX/"noproxy_snvs.parquet")
    SG = pd.read_csv(ROOT/"exp1h"/"results"/"h01_signals.csv")
    out, r2rows, ldchk, nloc = [], [], [], []
    for r in L.itertuples():
        pre = TMP/f"{r.locus}_ld"
        subprocess.run([PL, "--pfile", r.pfile, "--chr", r.chr, "--from-bp", str(r.start), "--to-bp", str(r.end), "--export", "A-transpose", "--out", str(pre), "--silent"], check=True)
        G = pd.read_csv(f"{pre}.traw", sep="\t"); ids = G.SNP.to_numpy(); counted = G.COUNTED.to_numpy(); g = G.iloc[:, 6:].to_numpy(float)
        for f in TMP.glob(f"{r.locus}_ld*"): f.unlink()
        g = np.where(np.isnan(g), np.nanmean(g, 1, keepdims=True), g); ok = g.std(1) > 0; g, ids, counted = g[ok], ids[ok], counted[ok]
        fc = g.mean(1) / 2
        z = (g - g.mean(1, keepdims=True)) / g.std(1, keepdims=True); n = z.shape[1]; Rm = z @ z.T / n
        key, palt = {}, np.empty(len(ids))
        for i, v in enumerate(ids):
            c_, p_, a1, a2 = v.split(":"); key[(p_, a1, a2)] = (i, 1); key[(p_, a2, a1)] = (i, -1)
            palt[i] = fc[i] if counted[i] == a2 else 1 - fc[i]
        d = np.load(W/"ld"/f"{r.locus}.npz", allow_pickle=True); v0 = d["variant"].astype(str)
        m0 = [key.get((v.split(":")[1], v.split(":")[2].split(">")[0], v.split(">")[1]), (-1, 0)) for v in v0]; i0 = np.array([i for i, _ in m0]); f0 = np.array([f for _, f in m0])
        assert (i0 >= 0).all(), r.locus
        ldchk.append((r.locus, float(np.abs(Rm[np.ix_(i0, i0)] * np.outer(f0, f0) - d["R"].astype(float)).max())))
        s = X[X.locus == r.locus].copy()
        mm = [key.get((str(p), a, b), (-1, 0)) for p, a, b in zip(s.pos, s.effect_allele, s.other_allele)]
        s["pix"] = [i for i, _ in mm]; n_before = len(s); s = s[s.pix >= 0].copy()
        pid = [ids[i].split(":") for i in s.pix]
        s["ref"] = np.where(s.in_original, s.ref_old, [p[2] for p in pid]); s["alt"] = np.where(s.in_original, s.alt_old, [p[3] for p in pid])
        s["atlas_variant"] = "chr" + s.chr.astype(str) + ":" + s.pos.astype(str) + ":" + s.ref + ">" + s.alt
        assert (s.atlas_variant[s.in_original] == s.atlas_variant_old[s.in_original]).all()
        s["flip"] = np.where(np.array([p[2] for p in pid]) == s.ref.to_numpy(), 1.0, -1.0)
        s["z"] = s.z_eff * np.where(s.effect_allele == s.alt, 1.0, -1.0); s["chi2"] = s.z ** 2
        s["af_alt_gwas"] = np.where(s.effect_allele == s.alt, s.effect_allele_frequency, 1 - s.effect_allele_frequency)
        s["af_alt_panel"] = np.where(s.flip > 0, palt[s.pix.to_numpy()], 1 - palt[s.pix.to_numpy()])
        s = s.sort_values("pos").reset_index(drop=True); assert not s.atlas_variant.duplicated().any()
        ix = s.pix.to_numpy(); sub = Rm[np.ix_(ix, ix)] * np.outer(s.flip, s.flip)
        sub.astype(np.float32).tofile(S2/f"{r.locus}_R.bin")
        n_eff = int(s.Neff_total.median()); n_raw = int(s.N_raw.median())
        s[["atlas_variant", "z"]].assign(n=n_eff).to_csv(S2/f"{r.locus}_z.csv", index=False); s[["atlas_variant", "z"]].assign(n=n_raw).to_csv(S2R/f"{r.locus}_z.csv", index=False)
        nloc.append(dict(locus=r.locus, n_window=n_before, n_panel=len(s), n_common=int(s.in_original.sum()), n_orig=len(v0), n_susie=n_eff, n_raw=n_raw))
        for sg in SG[SG.locus == r.locus].itertuples():
            v = sg.rep; kv = key.get((v.split(":")[1], v.split(":")[2].split(">")[0], v.split(">")[1]))
            assert kv is not None, v
            r2rows.append(pd.DataFrame({"signal": sg.signal, "rep": v, "atlas_variant": s.atlas_variant.to_numpy(), "r2": (Rm[kv[0], ix] ** 2).astype(np.float32)}))
        out.append(s.drop(columns=["pix"])); print(f"{r.locus}: 창 {n_before} → 패널 대응 {len(s)} (원래 SNV {int(s.in_original.sum())}/{len(v0)}), n {n_eff:,}", flush=True)
    A = pd.concat(out, ignore_index=True); A.to_parquet(EX/"noproxy_analysis_snvs.parquet", index=False); pd.concat(r2rows, ignore_index=True).to_parquet(EX/"rep_r2.parquet", index=False)
    NL = pd.DataFrame(nloc); NL.to_csv(OUT/"j04_loci_counts.csv", index=False)
    P(f"새 분석 변이: 창 안 {int(NL.n_window.sum()):,} → 패널 대응 {len(A):,} (좌위 75) | 원래 분석 SNV {int(NL.n_orig.sum()):,} 가운데 남은 것 {int(NL.n_common.sum()):,}, 새로 들어온 것 {int((~A.in_original).sum()):,}")
    P(f"  좌위별 변이 수 중앙 {int(NL.n_panel.median())} (범위 {int(NL.n_panel.min())}–{int(NL.n_panel.max())}); SuSiE n 중앙 {int(NL.n_susie.median()):,} (범위 {int(NL.n_susie.min()):,}–{int(NL.n_susie.max()):,}); 환자+대조 수 중앙 {int(NL.n_raw.median()):,}")
    J.update(n_window=int(NL.n_window.sum()), n_analysis=int(len(A)), n_common=int(NL.n_common.sum()), n_new_only=int((~A.in_original).sum()), n_orig=int(NL.n_orig.sum()))
    P("\n=== 점검 1: LD 재계산 대 저장된 행렬 ===")
    mx = max(v for _, v in ldchk); bad = [(l, v) for l, v in ldchk if v >= 1e-4]
    P(f"  75개 좌위의 최대 절대 차이 가운데 최댓값 {mx:.2e}; 기준(1e-4)을 넘는 좌위 {len(bad)}개" + ("".join(f"\n    {l} {v:.2e}" for l, v in bad)))
    J["ld_check_max"] = mx; J["ld_check_fail"] = len(bad)
    P("\n=== 점검 2: 가닥(패널 ALT 빈도 대 GWAS ALT 빈도) ===")
    A["pal"] = [a + b in ("AT", "TA", "CG", "GC") for a, b in zip(A.ref, A.alt)]; A["dfreq"] = (A.af_alt_gwas - A.af_alt_panel).abs()
    rf = float(np.corrcoef(A.af_alt_gwas, A.af_alt_panel)[0, 1]); nd = int((A.dfreq > 0.2).sum()); npal = int(A.pal.sum()); ndp = int((A.pal & (A.dfreq > 0.2)).sum())
    P(f"  ALT 빈도 상관 {rf:.4f}; 차이 > 0.2인 변이 {nd}/{len(A):,} ({nd / len(A):.3%}); A/T·C/G 변이 {npal:,}개 가운데 {ndp}개 ({ndp / max(npal, 1):.3%})")
    J.update(freq_corr=rf, n_dfreq=nd, n_pal=npal, n_pal_dfreq=ndp)
    stop = bool(bad) or (ndp / max(npal, 1) > 0.01)
    J["stop"] = stop; P("  → " + ("멈춤 조건에 걸림. SuSiE를 돌리지 않는다." if stop else "두 점검 통과."))
    (OUT/"j04_qc.txt").write_text("\n".join(log), encoding="utf-8"); (OUT/"j04_numbers.json").write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    return not stop

def susie():
    src = (ROOT/"scripts"/"s15_susie.R").read_text(encoding="utf-8"); a = 'W <- "D:/AD_GWAS_Atlas_data/work/s2"'; b = 'readBin(file.path(W, paste0(lc, "_R.bin"))'
    assert src.count(a) == 1 and src.count(b) == 1
    lines = []
    for tag, wd in [("Neff", S2), ("rawN", S2R)]:
        s = src.replace(a, f'W <- "{wd.as_posix()}"; WR <- "{S2.as_posix()}"').replace(b, 'readBin(file.path(WR, paste0(lc, "_R.bin"))')
        f = wd/"s15_susie_noproxy.R"; f.write_text(s, encoding="utf-8")
        r = subprocess.run([RS, str(f), "P0"], capture_output=True, text=True, env=dict(os.environ, R_LIBS_USER=RLIB, LANG="en_US.UTF-8"))
        got = [l for l in r.stdout.splitlines() if l.startswith("P0")]
        print(f"[{tag}] Rscript exit {r.returncode}, 좌위 줄 {len(got)}", flush=True)
        if r.returncode != 0: print(r.stderr[-3000:], flush=True)
        prev = (wd/"susie_log.txt").read_text(encoding="utf-8").splitlines() if (wd/"susie_log.txt").exists() else []
        (wd/"susie_log.txt").write_text("\n".join(prev + got), encoding="utf-8"); lines += [f"[{tag}] {l}" for l in prev + got]
        if r.returncode != 0: (OUT/"j04_susie_log.txt").write_text("\n".join(lines), encoding="utf-8"); sys.exit(3)
    (OUT/"j04_susie_log.txt").write_text("\n".join(lines), encoding="utf-8")
    for tag, wd in [("Neff", S2), ("rawN", S2R)]: print(f"[{tag}] pip 파일 {len(list((wd/'out_P0').glob('*_pip.csv')))}개", flush=True)

if MODE in ("prep", "all"):
    if not prep(): sys.exit(2)
if MODE in ("susie", "all"): susie()
