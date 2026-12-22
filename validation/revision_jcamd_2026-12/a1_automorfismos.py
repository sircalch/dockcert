"""
Revision JCAMD (R2-8, R2-9, R1-2): automorphisms of every Astex ligand and success rate
stratified by ligand symmetry and size. Uses only data already in validation/results.

Run:  python a1_automorfismos.py            (writes analisis/a1_*.csv)
"""
import csv, io, os, sys, zipfile, statistics
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)
from dockcert.core.rmsd import infer_bonds, _isomorphisms          # noqa: E402
from dockcert.parsers.structure_io import _parse_pdb_poses          # noqa: E402
from scipy.stats import beta                                        # noqa: E402

RES = os.path.join(REPO, "validation", "results")
LIMIT = 10_000_000


def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi


# 1. automorphisms from the ligand (lig.pdbqt = RDKit start conformer prepared with meeko)
scratch = os.path.join(HERE, "_tmp_lig")
os.makedirs(scratch, exist_ok=True)
aut = {}
with zipfile.ZipFile(os.path.join(RES, "astex_vina_outputs.zip")) as z:
    ids = sorted({n.split("/")[0] for n in z.namelist() if n.endswith("lig.pdbqt")})
    for cid in ids:
        p = os.path.join(scratch, cid + "_lig.pdbqt")
        with open(p, "wb") as f:
            f.write(z.read(f"{cid}/lig.pdbqt"))
        coords, el = _parse_pdb_poses(p, True)[0]
        adj = infer_bonds(coords, el)
        n = sum(1 for _ in _isomorphisms(el, adj, el, adj, LIMIT))
        aut[cid] = (n, len(el))
for f in os.listdir(scratch):
    os.remove(os.path.join(scratch, f))
os.rmdir(scratch)

# 2. poses -> per complex top-1 and best-of-9 under each definition
rows = list(csv.DictReader(open(os.path.join(RES, "astex_poses.csv"))))
by = {}
for r in rows:
    by.setdefault(r["id"], []).append(r)
cases = {}
for cid, ps in by.items():
    ps.sort(key=lambda r: int(r["rank"]))
    top = ps[0]
    cases[cid] = dict(
        id=cid, n_poses=len(ps), n_heavy=int(top["n_heavy"]), n_aut=aut[cid][0],
        top_dockcert=float(top["rmsd_dockcert"]), top_naive=float(top["rmsd_naive"]),
        best_dockcert=min(float(r["rmsd_dockcert"]) for r in ps),
        best_naive=min(float(r["rmsd_naive"]) for r in ps),
    )

with open(os.path.join(HERE, "a1_automorfismos_por_complejo.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(next(iter(cases.values())).keys()))
    w.writeheader()
    for cid in sorted(cases):
        w.writerow(cases[cid])

C = [cases[c] for c in sorted(cases)]
n = len(C)
print(f"complejos={n}; con grupo no trivial (n_aut>1): {sum(c['n_aut'] > 1 for c in C)}")
print("distribucion n_aut:", dict(sorted({k: sum(c['n_aut'] == k for c in C) for k in {c['n_aut'] for c in C}}.items())))
diff = [abs(c["top_naive"] - c["top_dockcert"]) for c in C]
print(f"top-1 donde naive != dockcert (>1e-3 A): {sum(d > 1e-3 for d in diff)}; mediana de la diferencia entre esos: "
      f"{statistics.median([d for d in diff if d > 1e-3]):.2f} A; mediana sobre los 85: {statistics.median(diff):.3f} A")
cross = [c["id"] for c in C if (c["top_dockcert"] <= 2) != (c["top_naive"] <= 2)]
print("cruzan el umbral de 2 A:", len(cross), cross)

# 3. strata
def strat(name, key, edges):
    out = []
    print(f"\n== {name} ==")
    for lo, hi in edges:
        g = [c for c in C if lo <= key(c) <= hi]
        if not g:
            continue
        m = len(g)
        kd = sum(c["top_dockcert"] <= 2 for c in g)
        kn = sum(c["top_naive"] <= 2 for c in g)
        kb = sum(c["best_dockcert"] <= 2 for c in g)
        lo1, hi1 = cp(kd, m)
        lab = f"{lo}-{hi}" if hi < 10**6 else f">={lo}"
        print(f"  {lab:>8}: n={m:2d}  top1 dockcert={kd:2d} ({kd/m:.0%}, CP {lo1:.0%}-{hi1:.0%})  "
              f"top1 naive={kn:2d} ({kn/m:.0%})  delta={kd-kn:+d}  best-of-9={kb} ({kb/m:.0%})")
        out.append(dict(estrato=name, rango=lab, n=m, top1_dockcert=kd, top1_naive=kn, delta=kd - kn,
                        success_dockcert=round(kd / m, 3), ci_lo=round(lo1, 3), ci_hi=round(hi1, 3),
                        best9_dockcert=kb, success_best9=round(kb / m, 3)))
    return out

S = []
S += strat("n_aut (automorfismos)", lambda c: c["n_aut"], [(1, 1), (2, 3), (4, 11), (12, 10**9)])
S += strat("n_heavy (atomos pesados)", lambda c: c["n_heavy"], [(0, 17), (18, 25), (26, 33), (34, 10**9)])
with open(os.path.join(HERE, "a1_estratos.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(S[0].keys()))
    w.writeheader()
    w.writerows(S)
print("\nescrito: a1_automorfismos_por_complejo.csv, a1_estratos.csv")
