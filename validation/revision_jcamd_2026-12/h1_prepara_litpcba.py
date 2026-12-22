"""R1-13 (more actives per target): builds DUD-E-style folders from LIT-PCBA (Tran-Nguyen et al. 2020) for ESR1_ant, PPARG, TP53.
Receptor: protein.mol2 of the first template (alphabetical) -> PDB ATOM lines; box from the template ligand; all actives; 1000 inactives drawn with seed 42."""
import os, random
H = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(H, "..", "datos_litpcba", "x"); OUT = os.path.join(H, "_litpcba")
TARGETS = ["ESR1_ant", "PPARG", "TP53"]; N_INACT = 1000
def mol2_to_pdb(path, out):
    lines, on = [], False
    for l in open(path):
        if l.startswith("@<TRIPOS>ATOM"): on = True; continue
        if l.startswith("@<TRIPOS>") and on: break
        if on and l.strip():
            p = l.split(); i, name, x, y, z = int(p[0]), p[1], float(p[2]), float(p[3]), float(p[4]); sub = p[7] if len(p) > 7 else "UNK0"
            res = sub.rstrip("0123456789")[:3]; num = int(sub[len(sub.rstrip("0123456789")):] or 0)
            lines.append("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00" % (i % 100000, name[:4], res, num % 10000, x, y, z))
    open(out, "w").write("\n".join(lines) + "\nEND\n"); return len(lines)
info = {}
for t in TARGETS:
    d = os.path.join(OUT, t); os.makedirs(d, exist_ok=True)
    tmpl = sorted(f[:-len("_protein.mol2")] for f in os.listdir(os.path.join(SRC, t)) if f.endswith("_protein.mol2"))[0]
    n = mol2_to_pdb(os.path.join(SRC, t, tmpl + "_protein.mol2"), os.path.join(d, "receptor.pdb"))
    open(os.path.join(d, "crystal_ligand.mol2"), "w").write(open(os.path.join(SRC, t, tmpl + "_ligand.mol2")).read())
    act = [l.split() for l in open(os.path.join(SRC, t, "actives.smi")) if l.strip()]
    ina = [l.split() for l in open(os.path.join(SRC, t, "inactives.smi")) if l.strip()]
    random.Random(42).shuffle(ina); ina_s = ina[:N_INACT]
    open(os.path.join(d, "actives_final.ism"), "w").write("".join(f"{a[0]} {a[1] if len(a) > 1 else ''}\n" for a in act))
    open(os.path.join(d, "decoys_final.ism"), "w").write("".join(f"{a[0]} {a[1] if len(a) > 1 else ''}\n" for a in ina_s))
    info[t] = {"template": tmpl, "receptor_atoms": n, "actives": len(act), "inactives_total": len(ina), "inactives_used": len(ina_s)}
    print(t, info[t])
import json; json.dump(info, open(os.path.join(H, "h1_litpcba_info.json"), "w"), indent=1)
