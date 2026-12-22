"""R1-10: kainate with both carboxyl groups as carboxylates (COO-) instead of neutral acids. Writes modified copies of the 1TT1_KAI
SDF files (start conformer and crystal ligand) to _kai_data/1TT1_KAI; the redocking and analysis scripts are then run on that folder."""
import os, shutil
from rdkit import Chem
from rdkit.Chem import AllChem
H = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(H, "..", "datos_astex", "astex_diverse_set", "1TT1_KAI"); DST = os.path.join(H, "_kai_data", "1TT1_KAI")
os.makedirs(DST, exist_ok=True)
rxn = AllChem.ReactionFromSmarts("[CX3:1](=[O:2])[OX2H1:3]>>[C:1](=[O:2])[O-:3]")
rxn2 = AllChem.ReactionFromSmarts("[NX3;H1;!$(NC=O):1]>>[NH2+:1]")
for f in os.listdir(SRC):
    p = os.path.join(SRC, f)
    if f.endswith("_protein.pdb"):
        shutil.copy(p, DST); continue
    if f.endswith(".sdf") and not f.endswith("_ligands.sdf"):
        m = Chem.MolFromMolFile(p, removeHs=True)
        n_before = len(m.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[OH]")))
        while True:
            ps = rxn.RunReactants((m,))
            if not ps: break
            m = ps[0][0]; Chem.SanitizeMol(m)
        ps = rxn2.RunReactants((m,)); m = ps[0][0]; Chem.SanitizeMol(m)
        m = Chem.RemoveHs(m, sanitize=True)
        out = Chem.AddHs(m, addCoords=True) if f.endswith('_start_conf.sdf') else m
        Chem.MolToMolFile(out, os.path.join(DST, f))
        print(f, "acids before:", n_before, "charge after:", Chem.GetFormalCharge(m))
