"""R1-5 bridging waters and R1-2 resolution, using the original PDB files from RCSB.
Bridging water: HOH oxygen within 3.5 A of a ligand N/O atom and within 3.5 A of a protein N/O atom
(excluding the ligand), taken from the PDB entry of the complex (first model, altlocs A/blank)."""
import csv, os, collections
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
REPO = os.path.abspath(os.path.join(ROOT, ".."))
astex = os.path.join(ROOT, "datos_astex", "astex_diverse_set")
poses = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(REPO, "validation", "results", "astex_poses.csv"))):
    poses[r["id"]].append(r)
meta = {r["id"]: r for r in csv.DictReader(open(os.path.join(ROOT, "datos_rcsb", "rcsb_metadata.csv")))}


def sdf_xyz(p):
    L = open(p).read().splitlines(); n = int(L[3][:3])
    out = []
    for l in L[4:4 + n]:
        out.append((l[31:34].strip(), [float(l[0:10]), float(l[10:20]), float(l[20:30])]))
    return out


rows = []
for cid, ps in sorted(poses.items()):
    pid = cid[:4]
    lig = [(e, x) for e, x in sdf_xyz(os.path.join(astex, cid, f"{cid}_ligand.sdf")) if e != "H"]
    lig_polar = np.array([x for e, x in lig if e in ("N", "O")]); lig_all = np.array([x for e, x in lig])
    prot_polar, waters = [], []
    for l in open(os.path.join(ROOT, "datos_rcsb", "pdb", f"{pid}.pdb")):
        if l[:6] not in ("ATOM  ", "HETATM") or l[16] not in " A":
            continue
        x = [float(l[30:38]), float(l[38:46]), float(l[46:54])]; res = l[17:20].strip(); el = l[76:78].strip() or l[12:14].strip()
        if res in ("HOH", "WAT", "DOD"):
            waters.append(x)
        elif l[:6] == "ATOM  " and el in ("N", "O"):
            prot_polar.append(x)
    waters, prot_polar = np.array(waters), np.array(prot_polar)
    nb = 0; ncontact = 0
    for w in waters:
        dl = np.linalg.norm(lig_all - w, axis=1).min()
        if dl > 4.0:
            continue
        ncontact += dl <= 3.5
        if len(lig_polar) and np.linalg.norm(lig_polar - w, axis=1).min() <= 3.5 and np.linalg.norm(prot_polar - w, axis=1).min() <= 3.5:
            nb += 1
    top1 = float(next(r for r in ps if r["rank"] == "1")["rmsd_dockcert"]) <= 2
    best = min(float(r["rmsd_dockcert"]) for r in ps) <= 2
    rows.append({"id": cid, "res": float(meta[pid]["resolution"]), "n_heavy": int(ps[0]["n_heavy"]), "bridging": nb,
                 "water_contacts": int(ncontact), "top1": int(top1), "best": int(best)})
with open(os.path.join(HERE, "d1_aguas_resolucion.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

R = rows
fail = [r for r in R if not r["best"]]; ok = [r for r in R if r["best"]]
print("complejos sin pose <2 A:", len(fail), "| con bridging>=1:", sum(r["bridging"] >= 1 for r in fail), "de", len(fail),
      "| entre los otros", sum(r["bridging"] >= 1 for r in ok), "de", len(ok))
tab = [[sum(r["bridging"] >= 1 for r in fail), sum(r["bridging"] == 0 for r in fail)],
       [sum(r["bridging"] >= 1 for r in ok), sum(r["bridging"] == 0 for r in ok)]]
print("Fisher exacto (fallos vs resto, >=1 agua puente):", tab, "p =", round(fisher_exact(tab)[1], 3))
print("mediana aguas puente fallos/resto:", np.median([r["bridging"] for r in fail]), np.median([r["bridging"] for r in ok]))
print("fallos:", ", ".join(f"{r['id']}({r['bridging']})" for r in fail))
res = np.array([r["res"] for r in R]);
for lo, hi in ((0, 1.5), (1.5, 2.0), (2.0, 9)):
    s = [r for r in R if lo <= r["res"] < hi] if hi < 9 else [r for r in R if r["res"] >= lo]
    print(f"resolucion {lo}-{hi if hi<9 else '2.5'}: n={len(s)} top1={sum(r['top1'] for r in s)} ({100*sum(r['top1'] for r in s)/len(s):.0f}%) best={sum(r['best'] for r in s)}")
print("resolucion fallos vs resto, mediana:", np.median([r["res"] for r in fail]), np.median([r["res"] for r in ok]),
      "MWU p =", round(mannwhitneyu([r["res"] for r in fail], [r["res"] for r in ok]).pvalue, 3))
