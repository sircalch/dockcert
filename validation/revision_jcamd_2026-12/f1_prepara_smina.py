"""Second docking program for the JCAMD revision (R1-3): smina (Vinardo scoring) on the SAME prepared receptors, ligands and
boxes as the Vina seed-42 run. Creates _smina/<id>/ with copies of rec.pdbqt, lig.pdbqt, status.json and a shell script."""
import json, os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "_seeds", "seed_42")
DST = os.path.join(HERE, "_smina")
os.makedirs(DST, exist_ok=True)


def wsl(p):
    p = os.path.abspath(p).replace("\\", "/")
    return "/mnt/" + p[0].lower() + p[2:]


lines = ["#!/bin/bash", "set -u"]
n = 0
for cid in sorted(os.listdir(SRC)):
    s = os.path.join(SRC, cid)
    if not os.path.exists(os.path.join(s, "status.json")):
        continue
    st = json.load(open(os.path.join(s, "status.json")))
    if not st.get("ok"):
        continue
    d = os.path.join(DST, cid); os.makedirs(d, exist_ok=True)
    for f in ("rec.pdbqt", "lig.pdbqt", "status.json"):
        shutil.copy(os.path.join(s, f), os.path.join(d, f))
    c, sz = st["box_centre"], st["box_size"]
    lines.append(f'cd "{wsl(d)}" && smina --receptor rec.pdbqt --ligand lig.pdbqt '
                 f'--center_x {c[0]:.3f} --center_y {c[1]:.3f} --center_z {c[2]:.3f} --size_x {sz:.1f} --size_y {sz:.1f} --size_z {sz:.1f} '
                 f'--exhaustiveness 8 --num_modes 9 --seed 42 --cpu 2 --scoring vinardo --out out.pdbqt > vina.log 2>&1')
    n += 1
open(os.path.join(DST, "cmds.txt"), "w", newline="\n").write("\n".join(lines[2:]) + "\n")
print("complexes:", n)
