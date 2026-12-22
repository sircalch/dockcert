"""R2-4: redock 1YV3_BIT with the four vanadate oxygens (residue VO4) removed from rec.pdbqt, seeds 42,1,2,3,4; writes _vo4_run/ and _vo4_r<seed>/1YV3_BIT
(out.pdbqt, vina.log, status.json); then analyse each with validation/analyze_astex.py ../datos_astex/astex_diverse_set _vo4_r<seed> _vo4_a<seed>.
Result (2026-12-20): top-ranked RMSD 0.57-0.60 A without the oxygens and 0.56-0.60 A with them."""
import json, os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); VINA = os.environ.get("VINA", r"vina_1.2.7_win.exe")
S = os.path.join(H, "_seeds", "seed_42", "1YV3_BIT"); R = os.path.join(H, "_vo4_run", "1YV3_BIT"); os.makedirs(R, exist_ok=True)
open(os.path.join(R, "rec.pdbqt"), "w").writelines(l for l in open(os.path.join(S, "rec.pdbqt")) if "VO4" not in l)
st = json.load(open(os.path.join(S, "status.json"))); c, sz = st["box_centre"], st["box_size"]
for sd in (42, 1, 2, 3, 4):
    d = os.path.join(H, f"_vo4_r{sd}", "1YV3_BIT"); os.makedirs(d, exist_ok=True)
    json.dump(st, open(os.path.join(d, "status.json"), "w"))
    r = subprocess.run([VINA, "--receptor", os.path.join(R, "rec.pdbqt"), "--ligand", os.path.join(S, "lig.pdbqt"), "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                        "--size_x", f"{sz:.1f}", "--size_y", f"{sz:.1f}", "--size_z", f"{sz:.1f}", "--exhaustiveness", "8", "--num_modes", "9", "--seed", str(sd), "--cpu", "8", "--out", os.path.join(d, "out.pdbqt")], capture_output=True, text=True)
    open(os.path.join(d, "vina.log"), "w").write(r.stdout + r.stderr)
