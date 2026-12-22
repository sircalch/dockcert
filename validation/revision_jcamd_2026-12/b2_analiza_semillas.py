"""Summarise the multi-seed Astex redocking (R1-9): per seed, top-1 and best-of-N success (DockCert RMSD <= 2 A).
Runs validation/analyze_astex.py on every completed seed folder, then writes b2_semillas_resumen.csv."""
import csv, os, subprocess, sys, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.abspath(os.path.join(HERE, "..", "..", "validation"))
DATA = os.path.abspath(os.path.join(HERE, "..", "datos_astex", "astex_diverse_set"))
rows = []
for d in sorted(glob.glob(os.path.join(HERE, "_seeds", "seed_*"))):
    seed = os.path.basename(d).split("_")[1]
    n_ok = sum(os.path.exists(os.path.join(d, x, "out.pdbqt")) for x in os.listdir(d) if os.path.isdir(os.path.join(d, x)))
    if n_ok < 85:
        print("seed", seed, "incomplete", n_ok); continue
    out = os.path.join(d, "_analysis")
    if not os.path.exists(os.path.join(out, "astex_poses.csv")):
        subprocess.run([sys.executable, os.path.join(VAL, "analyze_astex.py"), DATA, d, out], check=True,
                       capture_output=True)
    P = list(csv.DictReader(open(os.path.join(out, "astex_poses.csv"))))
    ids = sorted({r["id"] for r in P})
    top1 = best = 0
    for i in ids:
        rs = [r for r in P if r["id"] == i]
        top1 += float(next(r for r in rs if r["rank"] == "1")["rmsd_dockcert"]) <= 2.0
        best += min(float(r["rmsd_dockcert"]) for r in rs) <= 2.0
    rows.append({"seed": seed, "n": len(ids), "top1": top1, "best": best,
                 "top1_rate": round(top1 / len(ids), 3), "best_rate": round(best / len(ids), 3)})
    print(rows[-1])
if rows:
    with open(os.path.join(HERE, "b2_semillas_resumen.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    t = np.array([r["top1"] for r in rows]); b = np.array([r["best"] for r in rows])
    print(f"seeds={len(rows)}  top1 min/median/max = {t.min()}/{np.median(t)}/{t.max()} of 85;  best-of-N = {b.min()}/{np.median(b)}/{b.max()}")
