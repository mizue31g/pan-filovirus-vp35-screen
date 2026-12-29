#!/usr/bin/env python3
"""Step 4 pose inspection for the top-10 shortlist.

For each of the top 10 compounds in step3_output/consensus_ranked.csv
(ranking fixed 2026-12-14, before Step 3 results), inspect the docked
pose in each receptor:
  - protein residues with any atom within 4.0 A of the ligand
  - closest ligand-protein heavy-atom distance (clash flag if < 2.2 A)
  - MW, cLogP, TPSA from the library SMILES (RDKit)
Pose file: stage-2 pose (exhaustiveness 32) if present, else stage-1.
Bound strain is NOT estimated: PDBQT poses carry no bond orders, so a
force-field energy would not be comparable across compounds. Recorded
as a deviation from the procedure sheet.

Writes step3_output/shortlist_poses.json and prints a summary table.
Run from the workspace root:  .venv/bin/python step4_pose.py
"""
import csv
import json
import math
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

STEP2 = Path("step2_output")
OUT = Path("step3_output")
RECEPTORS = ["EBOV", "MARV", "BDBV"]
CONTACT_A = 4.0
CLASH_A = 2.2


def parse_pdb_atoms(path):
    """(resname, resseq, element, x, y, z) for ATOM/HETATM lines."""
    atoms = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        resname = line[17:20].strip()
        resseq = line[22:26].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = line[12:16].strip().lstrip("0123456789")[:1]
        atoms.append((resname, resseq, element.upper(), x, y, z))
    return atoms


def parse_pose_atoms(path):
    """Heavy atoms of the first MODEL in a Vina PDBQT pose file."""
    atoms = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("ENDMDL") and atoms:
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        parts = line.split()
        # PDBQT atom type is the last field; element = leading letters
        atype = parts[-1]
        element = "".join(c for c in atype if c.isalpha())[:2].upper()
        if element.startswith("H"):
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        atoms.append((element, x, y, z))
    return atoms


def inspect(receptor_atoms, ligand_atoms):
    contacts = {}
    min_dist = math.inf
    for resname, resseq, el, rx, ry, rz in receptor_atoms:
        if el == "H":
            continue
        for _lel, lx, ly, lz in ligand_atoms:
            d = math.dist((rx, ry, rz), (lx, ly, lz))
            if d < min_dist:
                min_dist = d
            if d <= CONTACT_A:
                key = f"{resname}{resseq}"
                if key not in contacts or d < contacts[key]:
                    contacts[key] = round(d, 2)
    return {
        "contacts_within_4A": dict(sorted(contacts.items(),
                                           key=lambda kv: kv[1])),
        "n_contact_residues": len(contacts),
        "min_heavy_atom_distance_A": round(min_dist, 2),
        "clash_flag": min_dist < CLASH_A,
    }


def descriptors(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    frags = Chem.GetMolFrags(mol, asMols=True)
    parent = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return {
        "MW": round(Descriptors.MolWt(parent), 1),
        "cLogP": round(Crippen.MolLogP(parent), 2),
        "TPSA": round(rdMolDescriptors.CalcTPSA(parent), 1),
    }


def main():
    with open(OUT / "consensus_ranked.csv") as f:
        ranked = list(csv.DictReader(f))[:10]
    library = {c["chembl_id"]: c
               for c in json.loads((OUT / "library.json").read_text())}
    receptors = {name: parse_pdb_atoms(STEP2 / f"receptor_{name}.pdb")
                 for name in RECEPTORS}

    results = []
    for row in ranked:
        cid = row["chembl_id"]
        entry = {"rank": row.get("rank"), "chembl_id": cid,
                 "name": row.get("name"),
                 "descriptors": descriptors(library[cid]["smiles"])
                 if cid in library else {},
                 "receptors": {}}
        for rec in RECEPTORS:
            pose = None
            for exh in (32, 8):
                cand = OUT / f"pose_{cid}_{rec}_{exh}.pdbqt"
                if cand.exists():
                    pose = cand
                    break
            if pose is None:
                entry["receptors"][rec] = {"error": "pose file not found"}
                continue
            lig = parse_pose_atoms(pose)
            info = inspect(receptors[rec], lig)
            info["pose_file"] = pose.name
            info["ligand_heavy_atoms_in_pose"] = len(lig)
            entry["receptors"][rec] = info
        results.append(entry)
        print(f"{entry['rank']}. {entry['name']} ({cid}) "
              f"{entry['descriptors']}")
        for rec in RECEPTORS:
            info = entry["receptors"][rec]
            if "error" in info:
                print(f"   {rec}: {info['error']}")
            else:
                clash = " CLASH" if info["clash_flag"] else ""
                print(f"   {rec}: {info['n_contact_residues']} contact "
                      f"residues, min {info['min_heavy_atom_distance_A']} A"
                      f"{clash}")
                print(f"        {', '.join(info['contacts_within_4A'])}")

    (OUT / "shortlist_poses.json").write_text(
        json.dumps(results, indent=2))
    print("\nWrote step3_output/shortlist_poses.json")


if __name__ == "__main__":
    main()
