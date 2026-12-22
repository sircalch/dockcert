"""R2-12: quantitative characterisation of the 85 Astex complexes from RCSB annotations (Pfam, EC class, source organism,
resolution) and from the crystal ligands (heavy atoms, rings, macrocycle). Writes f2_caracterizacion.json."""
import csv, json, os, urllib.request
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
ids = sorted({d[:4] for d in os.listdir(os.path.join(ROOT, "datos_astex", "astex_diverse_set"))})
Q = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_entry_info{resolution_combined}
 polymer_entities{rcsb_polymer_entity{pdbx_description} rcsb_entity_source_organism{ncbi_scientific_name}
 rcsb_polymer_entity_annotation{type annotation_id name}
 rcsb_polymer_entity_container_identifiers{reference_sequence_identifiers{database_name database_accession}}
 rcsb_polymer_entity{rcsb_ec_lineage{id depth}}}}}"""
req = urllib.request.Request("https://data.rcsb.org/graphql", json.dumps({"query": Q, "variables": {"ids": ids}}).encode(),
                             {"Content-Type": "application/json"})
data = json.load(urllib.request.urlopen(req, timeout=120))
if "errors" in data:
    print("ERRORS", data["errors"][:2])
ent = data["data"]["entries"]
pfam, ec1, org = set(), Counter(), set()
per = []
for e in ent:
    pf, ec, og = set(), set(), set()
    for pe in e["polymer_entities"] or []:
        for a in pe.get("rcsb_polymer_entity_annotation") or []:
            if a["type"] == "Pfam":
                pf.add(a["annotation_id"])
        for l in (pe["rcsb_polymer_entity"].get("rcsb_ec_lineage") or []):
            if l["depth"] == 1:
                ec.add(l["id"])
        for o in pe.get("rcsb_entity_source_organism") or []:
            if o.get("ncbi_scientific_name"):
                og.add(o["ncbi_scientific_name"])
    pfam |= pf; org |= og
    for x in ec:
        ec1[x] += 1
    per.append({"id": e["rcsb_id"], "pfam": sorted(pf), "ec1": sorted(ec), "organisms": sorted(og)})
res = {"n_entries": len(ent), "n_pfam": len(pfam), "n_organisms": len(org), "ec_first_level_counts": dict(ec1),
       "n_entries_with_pfam": sum(1 for p in per if p["pfam"]), "n_entries_with_ec": sum(1 for p in per if p["ec1"])}
# ligands: heavy atoms, rings, macrocycle (ring > 8), from the crystal SDF
from rdkit import Chem
hv, mac, covalent_hint = [], [], 0
for d in sorted(os.listdir(os.path.join(ROOT, "datos_astex", "astex_diverse_set"))):
    m = Chem.MolFromMolFile(os.path.join(ROOT, "datos_astex", "astex_diverse_set", d, f"{d}_ligand.sdf"), removeHs=True, sanitize=False)
    hv.append(m.GetNumAtoms())
    m.UpdatePropertyCache(strict=False)
    if any(len(r) > 8 for r in Chem.GetSymmSSSR(m)):
        mac.append(d)
res["heavy_atoms_min_max_median"] = [min(hv), max(hv), sorted(hv)[len(hv) // 2]]
res["macrocycles_ring_gt8"] = mac
json.dump({"summary": res, "per_entry": per}, open(os.path.join(HERE, "f2_caracterizacion.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
