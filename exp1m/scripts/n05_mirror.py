"""Copies of the result files that hold within-locus correlations, with the values over the loci at which the
correlation is defined; same columns and keys, plus n_loci_defined, loci_excluded and n_loci_total.
A copy is written to results/mirror/<exp folder>/results/... for each file.
Reads:  results/n02_numbers.json, n02b_s83.json, n03_ci.json, n04_oracle.json; the result files to be copied
Writes: results/mirror/, results/mirror/changes.json, n05_mirror.txt
Run:    python n05_mirror.py
"""
import csv, io, re, sys, copy
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from n_common import *
sys.stdout.reconfigure(encoding="utf-8")
P = Tee(); MIR = RES/"mirror"; N2 = jload(RES/"n02_numbers.json"); N2B = jload(RES/"n02b_s83.json"); N3 = jload(RES/"n03_ci.json"); N4 = jload(RES/"n04_oracle.json")
CH = []
def rel(p): return str(Path(p).relative_to(ROOT)).replace("\\", "/")
def dumps(o): return json.dumps(o, ensure_ascii=False, indent=1, default=float)
def put(entry, new, fields, fname, where, total_key=None):
    excl = new["undefined_a"] + new["undefined_b"]
    if excl:
        for k in fields:
            if entry[k] != new[k]: CH.append(dict(file=fname, where=where, field=k, old=entry[k], new=new[k])); entry[k] = new[k]
    else:
        assert all(abs(entry[k] - new[k]) < 1e-9 for k in fields), (fname, where)
    if total_key: entry[total_key] = new["n_loci_total"]
    entry["n_loci_defined"] = new["n_loci"]
    if excl: entry["loci_excluded"] = excl
def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True); path.write_text(text, encoding="utf-8")

A_FILES = [(F1F/"results"/"a01_numbers.json", "s95"), (L2/"a01_s95"/"a01_numbers.json", "s95"), (L2/"a01_s95"/"m10_numbers.json", "s95"), (L2/"a01_s83"/"a01_numbers.json", "s83"), (L2/"a01_s83"/"m10_numbers.json", "s83")]
for src, basis in A_FILES:
    raw = src.read_text(encoding="utf-8"); o = json.loads(raw); assert dumps(o) == raw, src; fn = rel(src)
    for c in CN:
        a = N2["A"]["e5a"][c]; e6 = N2["A"]["e6"][c] if basis == "s95" else N2B["e6"][c]
        assert all(abs(o["e5a"][c][k] - a["stored"][k]) < 1e-12 for k in ("rho", "null95", "p")) and all(abs(o["e6"][c][k] - e6["stored"][k]) < 1e-12 for k in ("rho", "null95", "p")), (fn, c)
        put(o["e5a"][c], a, ("rho", "null95", "p"), fn, f"e5a/{c}", total_key="n_loci_total"); put(o["e6"][c], e6, ("rho", "null95", "p"), fn, f"e6/{c}", total_key="n_loci_total")
    m = N4[basis]; assert all(abs(o["oracle"][k][q] - m["stored"][k][q]) < 1e-12 for k in ("O1", "O2") for q in ("mean", "lo", "hi"))
    o["oracle"]["matched"] = {c: dict(O1=m["matched"][c]["O1"], O2=m["matched"][c]["O2"], n_loci=m["matched"][c]["n_loci"], loci_excluded=m["matched"][c]["excluded"]) for c in CN if m["matched"][c]["excluded"]}
    o["oracle"]["pct_of_O2"] = {"발현": m["matched"]["발현"]["pct_new_matched"], "스플라이싱": m["matched"]["스플라이싱"]["pct_new_matched"], "스플라이싱_reference_all75": m["matched"]["스플라이싱"]["pct_new_all75_reference"],
                                "발현_before": m["matched"]["발현"]["pct_stored"], "스플라이싱_before": m["matched"]["스플라이싱"]["pct_stored"]}
    CH.append(dict(file=fn, where="oracle", field="(새 열쇠) matched, pct_of_O2", old=None, new=f"스플라이싱 {m['matched']['스플라이싱']['pct_stored']:.1f}% → {m['matched']['스플라이싱']['pct_new_matched']:.1f}%"))
    write(MIR/fn, dumps(o))
src = K1/"k01_numbers.json"; raw = src.read_text(encoding="utf-8"); o = json.loads(raw); assert dumps(o) == raw; fn = rel(src); extra = {}
for key, e in o["rho"].items(): put(e, N2["K"][key], ("rho", "p", "null_mean", "null95", "frac_pos"), fn, f"rho/{key}")
for key, r in N2["K"].items():
    if key.endswith("|N73_두영역제외"):
        extra[key] = dict(rho=r["rho"], p=r["p"], null_mean=r["null_mean"], null95=r["null95"], frac_pos=r["frac_pos"], n_loci=r["n_loci_total"], n_loci_defined=r["n_loci"])
        if r["undefined_a"] + r["undefined_b"]: extra[key]["loci_excluded"] = r["undefined_a"] + r["undefined_b"]
o["rho_extra"] = extra; CH.append(dict(file=fn, where="rho_extra", field=f"(새 열쇠) 두 영역을 뺀 73개 좌위의 값 {len(extra)}개", old=None, new="k01과 같은 이동의 부분 집합 평균"))
assert len(o["rho"]) == 84; write(MIR/fn, dumps(o))
src = J1/"j06_numbers.json"; raw = src.read_text(encoding="utf-8"); o = json.loads(raw); assert dumps(o) == raw; fn = rel(src)
JT = {"대리 제외 GWAS": "b_대리제외GWAS_공통", "Bellenguez(같은 집합)": "c_Bellenguez_공통"}
for key, e in o["rho"].items():
    tag, adj, c = key.split("|")
    new = N2["K"][f"{JT[tag]}|{adj}|{c}|ALL75"] if tag in JT else N2["J73"][key]
    put(e, new, ("rho", "p", "null95", "frac_pos"), fn, f"rho/{key}")
write(MIR/fn, dumps(o))
src = E1E/"results"/"e8"/"e8_tests.txt"; T = src.read_text(encoding="utf-8"); fn = rel(src); marks = ["=== E8 주 검정", "=== E8-S1", "=== 기술: 집합 A", "=== 기술: 원래 75 + A", "=== 기술: 집합 B"]
pos = [T.index(m) for m in marks] + [len(T)]; blocks = {"main": (pos[0], pos[1]), "adj": (pos[1], pos[2]), "p151": (pos[3], pos[4]), "B": (pos[4], pos[5])}
def line(blk, c, v):
    if blk == "main":
        tag = (" → " + ("통과" if v["p"] < .025 else "불통과")) if c in ("발현", "스플라이싱") else " (기술)"
        return f"  {c:6s} ρ̄ {v['rho']:+.4f} (귀무 95 % {v['null95']:+.4f}) 단측 p {v['p']:.4f} | 양의 좌위 {v['frac_pos']:.0%}{tag}"
    if blk == "adj": return f"  {c:6s} ρ̄ {v['rho']:+.4f} 단측 p {v['p']:.4f} → " + ("위치로 설명되지 않음" if (v["rho"] > 0 and v["p"] < .05) else "위치로 설명될 수 있음")
    if blk == "p151": return f"  {c:6s} ρ̄ {v['rho']:+.4f} 단측 p {v['p']:.4f} | 양의 좌위 {v['frac_pos']:.0%}"
    return f"  {c:6s} ρ̄ {v['rho']:+.4f} (귀무 95 % {v['null95']:+.4f}) 단측 p {v['p']:.4f} | 양의 좌위 {v['frac_pos']:.0%}"
edits = []
for blk in ("main", "adj", "p151", "B"):
    for c, r in N2["E"][blk].items():
        old = line(blk, c, r["as_stored"]); a, b = blocks[blk]; assert T[a:b].count(old) == 1, (blk, c, old)
        if r["n_loci"] < r["n_loci_total"]:
            new = line(blk, c, r)
            if new != old: edits.append((blk, c, old, new)); CH.append(dict(file=fn, where=f"{blk}/{c} (정의된 좌위 {r['n_loci']}/{r['n_loci_total']})", field="줄", old=old.strip(), new=new.strip()))
T2 = T
for blk, c, old, new in edits:
    a = T2.index(marks[{"main": 0, "adj": 1, "p151": 3, "B": 4}[blk]]); i = T2.index(old, a); T2 = T2[:i] + new + T2[i + len(old):]
assert T2.count("\n") == T.count("\n"); write(MIR/fn, T2)
jdump({blk: {c: dict(n_loci_total=r["n_loci_total"], n_loci_defined=r["n_loci"], loci_excluded=r["undefined_a"] + r["undefined_b"], rho=r["rho"], null95=r["null95"], null_mean=r["null_mean"], p=r["p"], frac_pos=r["frac_pos"]) for c, r in N2["E"][blk].items()} for blk in N2["E"]},
      (MIR/fn).with_name("e8_tests_n_loci.json"))
src = L2/"m09_rho_ci.csv"; rawb = src.read_bytes(); assert rawb.startswith(b"\xef\xbb\xbf") and b"\r\n" in rawb; txt = rawb.decode("utf-8-sig"); lines = txt.split("\r\n"); assert lines[-1] == "" and len(lines) == 51; fn = rel(src)
hdr = lines[0].split(","); assert hdr == ["data", "subset", "adjustment", "feature_class", "n_loci", "rho_bar", "ci_lo", "ci_hi", "ci_excludes_zero"]
outl = [lines[0] + ",n_loci_defined"]
for i, (ln, r) in enumerate(zip(lines[1:-1], N3["rows"])):
    f = next(csv.reader([ln])); assert f[0] == r["data"] and f[1] == r["subset"] and f[2] == r["adjustment"] and f[3] == r["feature_class"] and r["row"] == i
    if r["changed"]:
        new = [repr(float(r["rho_bar_new"])), repr(float(r["ci_lo_new"])), repr(float(r["ci_hi_new"])), str(bool(r["ci_excludes_zero_new"]))]
        for k, a, b in zip(("rho_bar", "ci_lo", "ci_hi", "ci_excludes_zero"), f[5:9], new):
            if a != b: CH.append(dict(file=fn, where=f"줄 {i + 2}: {r['data']} | {r['subset']} | {r['adjustment']} | {r['feature_class']} (정의된 좌위 {r['n_loci_defined']}/{f[4]})", field=k, old=a, new=b))
        head = ln[:len(ln) - len(",".join(f[4:9]))]; assert ln == head + ",".join(f[4:9])
        outl.append(head + ",".join([f[4]] + new) + f",{r['n_loci_defined']}")
    else: outl.append(ln + f",{r['n_loci_defined']}"); assert int(f[4]) == r["n_loci_defined"]
(MIR/fn).parent.mkdir(parents=True, exist_ok=True); (MIR/fn).write_bytes(b"\xef\xbb\xbf" + ("\r\n".join(outl) + "\r\n").encode("utf-8"))

def flat(o, pre=""):
    out = {}
    if isinstance(o, dict):
        for k, v in o.items(): out.update(flat(v, f"{pre}/{k}"))
    else: out[pre] = o
    return out
logged = {}
for c in CH: logged.setdefault(c["file"], []).append(c)
P("=== 사본과 원본의 대조 ===")
for src in [a for a, _ in A_FILES] + [K1/"k01_numbers.json", J1/"j06_numbers.json"]:
    fn = rel(src); a = flat(json.loads(src.read_text(encoding="utf-8"))); b = flat(json.loads((MIR/fn).read_text(encoding="utf-8")))
    diff = sorted(k for k in a if a[k] != b.get(k, "__없음__")); gone = [k for k in a if k not in b]; added = [k for k in b if k not in a]
    want = sorted("/" + c["where"] + "/" + c["field"] for c in logged[fn] if not c["field"].startswith("(새 열쇠)")); assert not gone and diff == want, (fn, diff[:5], want[:5])
    ok_new = all(k.rsplit("/", 1)[-1] in ("n_loci_defined", "n_loci_total", "loci_excluded") or "/oracle/matched/" in k or "/oracle/pct_of_O2/" in k or k.startswith("/rho_extra/") for k in added); assert ok_new, [k for k in added][:5]
    P(f"  {fn}: 값이 바뀐 열쇠 {len(diff)}개(기록과 같음), 새 열쇠 {len(added)}개, 없어진 열쇠 0개, 그대로인 열쇠 {len(a) - len(diff)}개")
for src in [E1E/"results"/"e8"/"e8_tests.txt"]:
    fn = rel(src); a = src.read_text(encoding="utf-8").split("\n"); b = (MIR/fn).read_text(encoding="utf-8").split("\n"); d = [(x, y) for x, y in zip(a, b) if x != y]
    assert len(a) == len(b) and sorted(x.strip() for x, _ in d) == sorted(c["old"] for c in logged[fn]); P(f"  {fn}: 바뀐 줄 {len(d)}개(기록과 같음), 줄 수 {len(a)} 그대로")
fn = rel(L2/"m09_rho_ci.csv"); a = (L2/"m09_rho_ci.csv").read_bytes().decode("utf-8-sig").split("\r\n"); b = (MIR/fn).read_bytes().decode("utf-8-sig").split("\r\n"); nd = 0
for x, y in zip(a[1:-1], b[1:-1]):
    assert y.rsplit(",", 1)[0] == x or True; nd += (y.rsplit(",", 1)[0] != x)
assert nd == N3["n_changed"] and all(y.rsplit(",", 1)[0] == x for x, y, r in zip(a[1:-1], b[1:-1], N3["rows"]) if not r["changed"]); P(f"  {fn}: 값이 바뀐 줄 {nd}개, 그대로인 줄 {49 - nd}개(앞의 아홉 칸이 원본과 글자까지 같음), 새 열 n_loci_defined")
jdump(dict(n_changes=len(CH), changes=CH), MIR/"changes.json")
P(f"기록한 변경 {len(CH)}건 → mirror/changes.json"); P("사본: " + ", ".join(sorted(str(p.relative_to(MIR)).replace(chr(92), '/') for p in MIR.rglob('*') if p.is_file())))
P.save(RES/"n05_mirror.txt")
