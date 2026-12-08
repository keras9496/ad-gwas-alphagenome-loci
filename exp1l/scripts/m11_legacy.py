"""Runs e08, e09, e11, b01 or b02 with replaced lines.
s95: unchanged except for the output folder; the output is compared with the stored output.
s83: credible sets are read from the copy written by m00.
Writes: results/part2/<name>_<basis>/ (outputs of the script), m11_check.txt
Run:    python m11_legacy.py e08|e09|e11|b01|b02 s95|s83
"""
import sys, json
sys.stdout.reconfigure(encoding="utf-8")
from l_common import *
name, basis = sys.argv[1], sys.argv[2]; assert basis in ("s95", "s83")
E1 = ROOT/"exp1e"; F1 = ROOT/"exp1f"
OUTM = RES/"part2"/f"{name}_{basis}"; OUTM.mkdir(parents=True, exist_ok=True)
OLD = '[W/"s2"/"out_P0", W/"s2_rep25"/"out_P0"]'; NEW = '[Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2"), Path("D:/AD_GWAS_Atlas_data/exp1l/out_P0_83/s2_rep25")]'
E08READ = '(E1E/"scripts"/"e08_entropy.py").read_text(encoding="utf-8")'
CFG = {
    "e08": dict(src=E1/"scripts"/"e08_entropy.py", out=('EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results";', f'EXP = Path(__file__).resolve().parents[1]; RES = Path(r"{OUTM}");'), direct=True, stored=[(E1/"results"/"e08_entropy.txt", "e08_entropy.txt")]),
    "e09": dict(src=E1/"scripts"/"e09_mpra_lead.py", out=('EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results";', f'EXP = Path(__file__).resolve().parents[1]; RES = Path(r"{OUTM}");'), direct=True, stored=[(E1/"results"/"e09_mpra_lead.txt", "e09_mpra_lead.txt")]),
    "b01": dict(src=F1/"scripts"/"b01_entropy_lead.py", out=('HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"; OUT.mkdir(exist_ok=True)', f'HERE = Path(__file__).resolve().parents[1]; OUT = Path(r"{OUTM}")'), direct=False, stored=[(F1/"results"/"b01_numbers.json", "b01_numbers.json")]),
    "e11": dict(src=E1/"scripts"/"e11_direction.py", out=('EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results";', f'EXP = Path(__file__).resolve().parents[1]; RES = Path(r"{OUTM}");'), direct=None, stored=[(E1/"results"/"e11_direction.txt", "e11_direction.txt")]),
    "b02": dict(src=F1/"scripts"/"b02_power_fine.py", out=('HERE = Path(__file__).resolve().parents[1]; OUT = HERE/"results"', f'HERE = Path(__file__).resolve().parents[1]; OUT = Path(r"{OUTM}")'), direct=False, stored=[(F1/"results"/"b02_power_fine.json", "b02_power_fine.json")]),
}
c = CFG[name]; src = c["src"].read_text(encoding="utf-8"); src = subst(src, c["out"][0], c["out"][1])
if basis == "s83":
    if c["direct"] is None:
        src = subst(src, 'rng = np.random.default_rng(20261002); rows = []; NULLPOOL = {}', f'V = V[~V.locus.isin({list(TWO)})]; rng = np.random.default_rng(20261002); rows = []; NULLPOOL = {{}}')
    elif c["direct"]: src = subst(src, OLD, NEW)
    else: src = subst(src, E08READ, E08READ + f".replace('{OLD}', '{NEW}')")
ns = {"__file__": str(c["src"]), "__name__": f"{name}_wrapped"}
exec(compile(src, str(c["src"]), "exec"), ns)
msg = []
if basis == "s95":
    for ref, new in c["stored"]:
        a = ref.read_text(encoding="utf-8"); b = (OUTM/new).read_text(encoding="utf-8")
        same = (json.loads(a) == json.loads(b)) if new.endswith(".json") else (a.strip() == b.strip())
        msg.append(f"{new}: 저장된 산출과 같음 {same}")
        if not same and not new.endswith(".json"):
            la, lb = a.strip().splitlines(), b.strip().splitlines(); d = [(i, x, y) for i, (x, y) in enumerate(zip(la, lb)) if x != y][:6]
            msg.append(f"  줄 수 {len(la)} 대 {len(lb)}; 다른 줄 예: " + " || ".join(f"[{i}] {x[:90]} ≠ {y[:90]}" for i, x, y in d))
print("\n".join(f"[{name} {basis} 점검] {m}" for m in msg)); (OUTM/"m11_check.txt").write_text("\n".join(msg), encoding="utf-8")
