"""
Revision JCAMD (R2-11, R2-12 parcial): redocking success with and without a metal ion or an organic
cofactor in the receptor file, from the PoseBusters Astex protein files (waters already removed there).

Rules (explicit, so a reader can disagree with them):
  metal ion      : HETATM residue in METALS
  organic cofactor: any other HETATM residue that is not a glycan, solvent/buffer/anion or detergent
Output: b1_metal_cofactor_por_complejo.csv, b1_metal_cofactor_estratos.csv
"""
import csv, os
from scipy.stats import beta

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "datos_astex", "astex_diverse_set")

METALS = {"ZN", "MG", "CA", "MN", "K", "NA", "HG", "CO", "FE", "CU", "NI", "CD", "YF3"}
EXCLUDE = {  # glycans, solvents/buffers/anions, detergents, carbonate/vanadate
    "NAG", "MAN", "BMA", "NDG", "GLC", "FRU", "FUC",
    "SO4", "GOL", "ACT", "EDO", "PO4", "CL", "BME", "IPA", "EOH", "DMS", "MRD", "CO3", "VO4", "SIN", "BAL",
    "BOG", "MYR",
}


def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi


top = {r["id"]: r for r in csv.DictReader(open(os.path.join(HERE, "a1_automorfismos_por_complejo.csv")))}
rows = []
for cid in sorted(top):
    het = set()
    with open(os.path.join(DATA, cid, f"{cid}_protein.pdb")) as f:
        for l in f:
            if l.startswith("HETATM"):
                het.add(l[17:20].strip())
    het.discard("HOH")
    metal = sorted(h for h in het if h in METALS)
    cof = sorted(h for h in het if h not in METALS and h not in EXCLUDE)
    rows.append(dict(id=cid, metal=";".join(metal), cofactor=";".join(cof), has_metal=int(bool(metal)),
                     has_cofactor=int(bool(cof)),
                     top1_ok=int(float(top[cid]["top_dockcert"]) <= 2.0),
                     best9_ok=int(float(top[cid]["best_dockcert"]) <= 2.0)))
with open(os.path.join(HERE, "b1_metal_cofactor_por_complejo.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

out = []
def line(name, sel):
    g = [r for r in rows if sel(r)]
    n = len(g); k = sum(r["top1_ok"] for r in g); kb = sum(r["best9_ok"] for r in g)
    lo, hi = cp(k, n)
    print(f"  {name:<34} n={n:2d}  top-1={k:2d} ({k/n:.0%}, CP {lo:.0%}-{hi:.0%})  best-of-9={kb} ({kb/n:.0%})")
    out.append(dict(grupo=name, n=n, top1=k, top1_rate=round(k / n, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3),
                    best9=kb, best9_rate=round(kb / n, 3)))

print(f"complejos con metal: {sum(r['has_metal'] for r in rows)} | con cofactor organico: {sum(r['has_cofactor'] for r in rows)}")
print("residuos metal:", sorted({m for r in rows for m in r['metal'].split(';') if m}))
print("residuos cofactor:", sorted({m for r in rows for m in r['cofactor'].split(';') if m}))
line("todos", lambda r: True)
line("con metal", lambda r: r["has_metal"])
line("sin metal", lambda r: not r["has_metal"])
line("con cofactor organico", lambda r: r["has_cofactor"])
line("sin cofactor organico", lambda r: not r["has_cofactor"])
line("sin metal ni cofactor", lambda r: not r["has_metal"] and not r["has_cofactor"])
line("con metal o cofactor", lambda r: r["has_metal"] or r["has_cofactor"])
with open(os.path.join(HERE, "b1_metal_cofactor_estratos.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
