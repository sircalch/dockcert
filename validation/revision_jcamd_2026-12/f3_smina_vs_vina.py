"""R1-3: smina/Vinardo vs Vina (seed 42) on the same prepared inputs. Top-1 and best-of-9 success (DockCert RMSD <= 2 A)."""
import csv, os, json
H = os.path.dirname(os.path.abspath(__file__))
def load(p):
    P = list(csv.DictReader(open(p)))
    out = {}
    for i in {r["id"] for r in P}:
        rs = [r for r in P if r["id"] == i]
        out[i] = (float(next(r for r in rs if r["rank"] == "1")["rmsd_dockcert"]), min(float(r["rmsd_dockcert"]) for r in rs))
    return out
v = load(os.path.join(H, "_seeds", "seed_42", "_analysis", "astex_poses.csv"))
s = load(os.path.join(H, "_smina83", "_analysis", "astex_poses.csv"))
ids = sorted(set(v) & set(s))
vt = sum(v[i][0] <= 2 for i in ids); st = sum(s[i][0] <= 2 for i in ids)
vb = sum(v[i][1] <= 2 for i in ids); sb = sum(s[i][1] <= 2 for i in ids)
b = sum(v[i][0] <= 2 and s[i][0] > 2 for i in ids); c = sum(v[i][0] > 2 and s[i][0] <= 2 for i in ids)
both_fail = [i for i in ids if v[i][0] > 2 and s[i][0] > 2]
from scipy.stats import binomtest
p = binomtest(min(b, c), b + c, 0.5).pvalue if b + c else 1.0
r = {"n": len(ids), "vina_top1": vt, "smina_top1": st, "vina_best9": vb, "smina_best9": sb,
     "vina_only": b, "smina_only": c, "mcnemar_exact_p": p, "fail_in_both": len(both_fail), "fail_both_ids": both_fail}
json.dump(r, open(os.path.join(H, "f3_smina_vs_vina.json"), "w"), indent=1); print(json.dumps(r, indent=1))
