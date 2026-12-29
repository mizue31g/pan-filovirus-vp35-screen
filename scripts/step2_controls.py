#!/usr/bin/env python3
"""
Step 2 — Pocket transfer to MARV + BDBV and control-set docking.

- Superposes MARV VP35 (PDB 4GH9, chain A) and BDBV VP35 AlphaFold model
  (AF-B8XCM8, from Step 1 output) onto EBOV VP35 (PDB 4IBB, chain A)
  by sequence-guided C-alpha alignment (Kabsch).
- Prepares all three receptors with Meeko (mk_prepare_receptor.py).
- Builds the control set:
    * co-crystal ligands from PDB 4IBB-4IBK (known VP35 binders)
    * favipiravir, galidesivir, remdesivir (reference / mechanism control)
    * Kudzuisoflavone A, Miquelianin, Rutin, Protopseudohypericin,
      myricetin (Bajrai et al. 2025 plant-derived candidates + reference)
  SMILES for named compounds are fetched from PubChem PUG REST.
- Docks every control into all three receptors (Vina CLI,
  exhaustiveness 16, seed 42, 22 A box at the GA017 site position).
- Writes step2_output/control_scores.csv and step2_output/step2_result.json.

Run from the workspace root (where step1_output/ and ./vina live):
    export PATH="$PWD/.venv/bin:$PWD:$PATH"
    .venv/bin/python step2_controls.py
"""

import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import requests
from Bio import Align
from Bio.Data.IUPACData import protein_letters_3to1

STEP1 = Path("step1_output")
OUT = Path("step2_output")
OUT.mkdir(exist_ok=True)

BOX_CENTRE = np.array([1.637, 21.039, 1.327])   # GA017 site, from Step 1
BOX_SIZE = 22.0
EXHAUSTIVENESS = 16
SEED = 42

NAMED_CONTROLS = [
    "favipiravir", "galidesivir", "remdesivir",
    "Kudzuisoflavone A", "Miquelianin", "Rutin",
    "Protopseudohypericin", "myricetin",
]
COCRYSTAL_CODES = ["4IBB", "4IBC", "4IBD", "4IBE", "4IBF",
                   "4IBG", "4IBH", "4IBI", "4IBJ", "4IBK"]
IGNORE_HET = {"HOH", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "MG",
              "ZN", "CA", "ACT", "TRS", "PEG", "DMS"}


# ---------------------------------------------------------------- utilities
def download(url, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    print(f"[get ] {url}")
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def parse_atoms(path):
    atoms = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "record": line[0:6].strip(),
                "name": line[12:16].strip(),
                "altloc": line[16:17].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21:22].strip(),
                "resseq": int(line[22:26]),
                "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                 float(line[46:54])]),
                "line": line,
            })
    return atoms


def write_pdb(atoms, dest, transform=None):
    lines = []
    for a in atoms:
        xyz = a["xyz"] if transform is None else transform(a["xyz"])
        line = a["line"]
        lines.append(f"{line[:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}"
                     f"{xyz[2]:8.3f}{line[54:]}")
    Path(dest).write_text("\n".join(lines) + "\nEND\n")


def ca_trace(atoms, chain="A"):
    """Ordered (resseq, resname, xyz) for CA atoms, altloc blank/A."""
    seen, out = set(), []
    for a in atoms:
        if (a["record"] == "ATOM" and a["name"] == "CA"
                and a["chain"] == chain and a["altloc"] in ("", "A")
                and a["resseq"] not in seen):
            seen.add(a["resseq"])
            out.append((a["resseq"], a["resname"], a["xyz"]))
    return out


def sequence_of(trace):
    return "".join(protein_letters_3to1.get(r.capitalize(), "X")
                   for _, r, _ in trace)


def kabsch(mobile, ref):
    """Return (R, t, rmsd) mapping mobile -> ref."""
    cm, cr = mobile.mean(0), ref.mean(0)
    m, r = mobile - cm, ref - cr
    u, _, vt = np.linalg.svd(m.T @ r)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1, 1, d]) @ u.T
    trans = cr - rot @ cm
    fitted = (rot @ mobile.T).T + trans
    rmsd = float(np.sqrt(np.mean(np.sum((fitted - ref) ** 2, axis=1))))
    return rot, trans, rmsd


def superpose(mobile_atoms, mobile_trace, ref_trace):
    """Sequence-align traces, Kabsch-fit matched CA, transform atoms."""
    aligner = Align.PairwiseAligner(scoring="blastp")
    aligner.mode = "global"
    aln = aligner.align(sequence_of(ref_trace),
                        sequence_of(mobile_trace))[0]
    ref_idx, mob_idx = [], []
    for (r0, r1), (m0, m1) in zip(aln.aligned[0], aln.aligned[1]):
        ref_idx.extend(range(r0, r1))
        mob_idx.extend(range(m0, m1))
    ref_xyz = np.array([ref_trace[i][2] for i in ref_idx])
    mob_xyz = np.array([mobile_trace[i][2] for i in mob_idx])
    rot, trans, rmsd = kabsch(mob_xyz, ref_xyz)
    # residue correspondence: ref resseq -> mobile (resseq, resname)
    correspondence = {ref_trace[i][0]: (mobile_trace[j][0],
                                        mobile_trace[j][1])
                      for i, j in zip(ref_idx, mob_idx)}
    transformed = [dict(a, xyz=rot @ a["xyz"] + trans)
                   for a in mobile_atoms]
    return transformed, rmsd, len(ref_idx), correspondence


def prepare_receptor(pdb_path):
    exe = shutil.which("mk_prepare_receptor.py")
    if not exe:
        sys.exit("mk_prepare_receptor.py not on PATH "
                 "(add .venv/bin to PATH).")
    base = Path(pdb_path).with_suffix("")
    cmd = [exe, "--read_pdb", str(pdb_path), "-o", str(base), "-p",
           "--default_altloc", "A"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout[-2000:], proc.stderr[-2000:])
        raise RuntimeError(f"Receptor preparation failed: {pdb_path}")
    dest = Path(pdb_path).with_suffix(".pdbqt")
    if not dest.exists():
        rigid = Path(str(base) + "_rigid.pdbqt")
        if rigid.exists():
            rigid.rename(dest)
    return dest


def prepare_ligand_from_mol(mol, name):
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    mol = Chem.AddHs(mol, addCoords=True)
    setups = MoleculePreparation().prepare(mol)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"Ligand preparation failed for {name}: {err}")
    dest = OUT / f"lig_{name}.pdbqt"
    dest.write_text(pdbqt)
    return dest


def dock(receptor_pdbqt, ligand_pdbqt, tag):
    vina = shutil.which("vina") or "./vina"
    out = OUT / f"dock_{tag}.pdbqt"
    cmd = [vina, "--receptor", str(receptor_pdbqt),
           "--ligand", str(ligand_pdbqt),
           "--center_x", f"{BOX_CENTRE[0]:.3f}",
           "--center_y", f"{BOX_CENTRE[1]:.3f}",
           "--center_z", f"{BOX_CENTRE[2]:.3f}",
           "--size_x", str(BOX_SIZE), "--size_y", str(BOX_SIZE),
           "--size_z", str(BOX_SIZE),
           "--exhaustiveness", str(EXHAUSTIVENESS),
           "--num_modes", "1", "--seed", str(SEED),
           "--out", str(out)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout[-1000:], proc.stderr[-1000:])
        return None
    for line in proc.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            try:
                return float(parts[1])
            except ValueError:
                pass
    return None


# ------------------------------------------------------------------- main
def main():
    from rdkit import Chem
    from rdkit.Chem import AllChem

    # --- receptors ---------------------------------------------------------
    ebov_atoms = [a for a in parse_atoms(STEP1 / "4IBB.pdb")
                  if a["record"] == "ATOM" and a["chain"] == "A"
                  and a["altloc"] in ("", "A")]
    ebov_trace = ca_trace(ebov_atoms)
    write_pdb(ebov_atoms, OUT / "receptor_EBOV.pdb")

    marv_all = parse_atoms(STEP1 / "4GH9.pdb")
    marv_atoms = [a for a in marv_all if a["record"] == "ATOM"
                  and a["chain"] == "A" and a["altloc"] in ("", "A")]
    marv_fit, marv_rmsd, marv_n, marv_corr = superpose(
        marv_atoms, ca_trace(marv_atoms), ebov_trace)
    write_pdb(marv_fit, OUT / "receptor_MARV.pdb")
    print(f"[align] MARV -> EBOV: RMSD {marv_rmsd:.2f} A "
          f"over {marv_n} CA pairs")

    bdbv_all = parse_atoms(STEP1 / "AF-B8XCM8-F1.pdb")
    bdbv_atoms = [a for a in bdbv_all if a["record"] == "ATOM"
                  and a["altloc"] in ("", "A")]
    # AlphaFold model may use chain A; normalise chain id for Meeko
    for a in bdbv_atoms:
        a["chain"] = "A"
        a["line"] = a["line"][:21] + "A" + a["line"][22:]
    bdbv_fit, bdbv_rmsd, bdbv_n, bdbv_corr = superpose(
        bdbv_atoms, ca_trace(bdbv_atoms), ebov_trace)
    write_pdb(bdbv_fit, OUT / "receptor_BDBV.pdb")
    print(f"[align] BDBV -> EBOV: RMSD {bdbv_rmsd:.2f} A "
          f"over {bdbv_n} CA pairs")

    pocket_ebov = [241, 251, 221, 244, 302, 294, 248, 297,
                   295, 245, 328, 293, 222, 247, 304, 303]
    for label, corr in (("MARV", marv_corr), ("BDBV", bdbv_corr)):
        mapped = [f"{corr[r][1]}{corr[r][0]}" if r in corr else "?"
                  for r in pocket_ebov]
        print(f"[pocket] {label} residues corresponding to EBOV pocket: "
              + ", ".join(mapped))

    receptors = {}
    for name in ("EBOV", "MARV", "BDBV"):
        receptors[name] = prepare_receptor(OUT / f"receptor_{name}.pdb")
        print(f"[prep ] receptor {name}: {receptors[name]}")

    # --- control compounds ---------------------------------------------------
    controls = {}   # name -> ligand pdbqt path

    for code in COCRYSTAL_CODES:
        try:
            pdb = download(f"https://files.rcsb.org/download/{code}.pdb",
                           OUT / f"{code}.pdb")
        except requests.HTTPError:
            print(f"[warn] {code} not found in PDB — skipping")
            continue
        atoms = parse_atoms(pdb)
        lig = [a for a in atoms if a["record"] == "HETATM"
               and a["chain"] == "A" and a["altloc"] in ("", "A")
               and a["resname"] not in IGNORE_HET]
        if not lig:
            print(f"[warn] no ligand found in {code}")
            continue
        resname = lig[0]["resname"]
        lig = [a for a in lig if a["resname"] == resname]
        name = f"{code}_{resname}"
        lig_pdb = OUT / f"lig_{name}.pdb"
        write_pdb(lig, lig_pdb)
        mol = Chem.MolFromPDBFile(str(lig_pdb), removeHs=False)
        if mol is None:
            print(f"[warn] RDKit could not read ligand {name}")
            continue
        controls[name] = prepare_ligand_from_mol(mol, name)
        print(f"[ctrl ] co-crystal ligand {name} ({len(lig)} atoms)")

    # Fallback identifiers / structures when PubChem name lookup fails.
    # Kudzuisoflavone A: CAS 142299-64-7; embedded SMILES from KNApSAcK
    # C00006566 (formula C30H18O8, InChIKey PQOXGHFIRAKOKL-UHFFFAOYSA-N),
    # used only if both PubChem name and CAS lookups fail.
    FALLBACK = {"Kudzuisoflavone A": "142299-64-7"}  # CAS number
    EMBEDDED_SMILES = {
        "Kudzuisoflavone A":
            "O=c1c(-c2ccc(O)c(-c3cc(-c4coc5cc(O)ccc5c4=O)ccc3O)c2)"
            "coc2cc(O)ccc12",
    }
    for name in NAMED_CONTROLS:
        smiles = None
        queries = [name]
        if name in FALLBACK:
            queries.append(FALLBACK[name])
        for query in queries:
            url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                   f"{requests.utils.quote(query)}/property/"
                   "CanonicalSMILES,ConnectivitySMILES,IsomericSMILES/JSON")
            r = requests.get(url, timeout=60)
            if r.status_code != 200:
                print(f"[warn] PubChem lookup failed for {name} ({query})")
                continue
            props = r.json()["PropertyTable"]["Properties"][0]
            smiles = (props.get("CanonicalSMILES")
                      or props.get("ConnectivitySMILES")
                      or props.get("IsomericSMILES"))
            if smiles:
                break
            print(f"[warn] no SMILES in PubChem response for {name}: "
                  f"{list(props)}")
        if not smiles and name in EMBEDDED_SMILES:
            smiles = EMBEDDED_SMILES[name]
            print(f"[info] {name}: using embedded SMILES (KNApSAcK "
                  "C00006566) after PubChem lookups failed")
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)
        safe = name.replace(" ", "_")
        controls[safe] = prepare_ligand_from_mol(mol, safe)
        print(f"[ctrl ] {name}: {smiles}")

    print(f"[info] control count: {len(controls)}")

    # --- dock all controls into all receptors --------------------------------
    rows = []
    for name, lig_pdbqt in controls.items():
        row = {"compound": name}
        for rec_name, rec_pdbqt in receptors.items():
            score = dock(rec_pdbqt, lig_pdbqt, f"{name}_{rec_name}")
            row[rec_name] = score
            print(f"[dock ] {name:28s} {rec_name}: {score}")
        rows.append(row)

    with open(OUT / "control_scores.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["compound", "EBOV",
                                          "MARV", "BDBV"])
        w.writeheader()
        w.writerows(rows)

    result = {
        "alignment_rmsd_marv_to_ebov": round(marv_rmsd, 2),
        "alignment_pairs_marv": marv_n,
        "alignment_rmsd_bdbv_to_ebov": round(bdbv_rmsd, 2),
        "alignment_pairs_bdbv": bdbv_n,
        "control_count": len(controls),
        "scores": rows,
    }
    (OUT / "step2_result.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False))
    print("\n=== Step 2 done ===")
    print(f"MARV alignment RMSD {marv_rmsd:.2f} A ({marv_n} pairs); "
          f"BDBV alignment RMSD {bdbv_rmsd:.2f} A ({bdbv_n} pairs); "
          f"controls {len(controls)}")
    print("Table: step2_output/control_scores.csv")


if __name__ == "__main__":
    main()
