"""PoseBusters benchmark set (428 complexes): Vina redocking was run with
  VINA_SEED=42 python b2_astex_redock_seed.py <posebusters_benchmark_set> _posebusters --workers 7 --cpu 2 --vina <vina.exe>
then analysed with validation/analyze_astex.py <posebusters_benchmark_set> _posebusters _pb_an. This script computes top-1 and best-of-N success (DockCert RMSD <= 2 A) with Clopper-Pearson intervals."""
import csv, json, os
from scipy.stats import beta
H = os.path.dirname(os.path.abspath(__file__))
P = list(csv.DictReader(open(os.path.join(H, "_pb_an", "astex_poses.csv")))); ids = sorted({r["id"] for r in P}); n = len(ids)
t = b = 0
for i in ids:
    rs = [r for r in P if r["id"] == i]
    t += float(next(r for r in rs if r["rank"] == "1")["rmsd_dockcert"]) <= 2
    b += min(float(r["rmsd_dockcert"]) for r in rs) <= 2
cp = lambda k: (float(beta.ppf(.025, k, n - k + 1)), float(beta.ppf(.975, k + 1, n - k)))
json.dump({"n": n, "top1": t, "best": b, "top1_ci": cp(t), "best_ci": cp(b)}, open(os.path.join(H, "f4_posebusters.json"), "w")); print(n, t, b)
