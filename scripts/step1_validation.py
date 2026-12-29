#!/usr/bin/env python3
"""
Step 1 — Docking setup validation (re-docking test).

Downloads public structure files, prepares the receptor, re-docks the
co-crystallised ligand GA017 (ligand code 1DK in PDB 4IBB), and reports:
  1. RMSD between the top-scoring pose and the crystal pose (pass: <= 2.0 A)
  2. Docking score (kcal/mol)
  3. Receptor residues within 5 A of the crystal ligand
  4. AlphaFold model check for UniProt B8XCM8 (organism + mean pLDDT)

Requirements (install once):
    pip install rdkit meeko biopython requests numpy
    plus the AutoDock Vina command-line binary (vina) on PATH

Run:
    python step1_validation.py

Outputs are written to ./step1_output/ and a summary is printed.
No screening is performed in this step.
"""

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import requests

OUT = Path("step1_output")
OUT.mkdir(exist_ok=True)

PDB_URL = "https://files.rcsb.org/download/{code}.pdb"
AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
LIGAND_CODE = "1DK"          # GA017 in 4IBB
BOX_SIZE = 22.0              # Angstrom, centred on crystal ligand
PASS_RMSD = 2.0              # pre-registered criterion, do not move


def download(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[skip] {dest} already exists")
        return dest
    print(f"[get ] {url}")
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def parse_pdb_atoms(path: Path):
    """Return list of dicts for ATOM/HETATM records."""
    atoms = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "record": line[0:6].strip(),
                "name": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21:22].strip(),
                "altloc": line[16:17].strip(),
                "resseq": int(line[22:26]),
                "xyz": np.array([float(line[30:38]),
                                 float(line[38:46]),
                                 float(line[46:54])]),
                "element": line[76:78].strip() if len(line) > 76 else "",
                "line": line,
            })
    return atoms


def write_pdb(atoms, dest: Path):
    dest.write_text("\n".join(a["line"] for a in atoms) + "\nEND\n")


def heavy(atoms):
    return [a for a in atoms if a["element"] != "H"
            and not a["name"].startswith("H")]


def check_alphafold(accession: str = "B8XCM8"):
    """Confirm organism and report mean pLDDT of the model."""
    r = requests.get(AF_API.format(acc=accession), timeout=60)
    r.raise_for_status()
    entries = r.json()
    if not entries:
        raise RuntimeError(f"No AlphaFold entry for {accession}")
    e = entries[0]
    organism = e.get("organismScientificName", "unknown")
    print(f"[af  ] {accession}: organism = {organism}")
    if "bundibugyo" not in organism.lower():
        print("[warn] Organism is NOT Bundibugyo — stop and check accession.")
    pdb_url = e.get("pdbUrl")
    if pdb_url:
        model = download(pdb_url, OUT / f"AF-{accession}-F1.pdb")
        # pLDDT is stored in the B-factor column of AlphaFold PDB files
        plddts = []
        for line in model.read_text().splitlines():
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                plddts.append(float(line[60:66]))
        if plddts:
            print(f"[af  ] mean pLDDT (CA, whole model) = "
                  f"{np.mean(plddts):.1f} over {len(plddts)} residues")
            return organism, float(np.mean(plddts))
    return organism, None


def prepare_pdbqt(pdb_path: Path, is_ligand: bool) -> Path:
    """Convert PDB to PDBQT with Meeko."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem

    if is_ligand:
        mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False)
        if mol is None:
            raise RuntimeError(f"RDKit could not read {pdb_path}")
        mol = Chem.AddHs(mol, addCoords=True)
        prep = MoleculePreparation()
        setups = prep.prepare(mol)
        pdbqt_string, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            raise RuntimeError(f"Meeko ligand preparation failed: {err}")
    else:
        # Use Meeko's CLI for receptor preparation (API varies by version)
        import shutil
        import subprocess
        import sys as _sys
        exe = shutil.which("mk_prepare_receptor.py")
        base = pdb_path.with_suffix("")
        if exe:
            cmd = [exe, "--read_pdb", str(pdb_path),
                   "-o", str(base), "-p", "--default_altloc", "A"]
        else:
            cmd = [_sys.executable, "-m", "meeko.cli.mk_prepare_receptor",
                   "--read_pdb", str(pdb_path), "-o", str(base), "-p",
                   "--default_altloc", "A"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        print(proc.stdout)
        if proc.returncode != 0:
            print(proc.stderr)
            raise RuntimeError("mk_prepare_receptor failed")
        dest = pdb_path.with_suffix(".pdbqt")
        if not dest.exists():
            # Meeko may write <base>_rigid.pdbqt
            rigid = Path(str(base) + "_rigid.pdbqt")
            if rigid.exists():
                rigid.rename(dest)
        return dest

    dest = pdb_path.with_suffix(".pdbqt")
    dest.write_text(pdbqt_string)
    return dest


def rmsd_heavy(pose_atoms, ref_atoms) -> float:
    """RMSD by matching heavy atoms in file order (same molecule)."""
    p = np.array([a["xyz"] for a in heavy(pose_atoms)])
    q = np.array([a["xyz"] for a in heavy(ref_atoms)])
    if len(p) != len(q):
        raise RuntimeError(
            f"Atom count mismatch: pose {len(p)} vs crystal {len(q)}")
    return float(np.sqrt(np.mean(np.sum((p - q) ** 2, axis=1))))


def main():
    # --- 1. Fetch structures -------------------------------------------------
    pdb_4ibb = download(PDB_URL.format(code="4IBB"), OUT / "4IBB.pdb")
    download(PDB_URL.format(code="4GH9"), OUT / "4GH9.pdb")
    organism, mean_plddt = check_alphafold("B8XCM8")

    atoms = parse_pdb_atoms(pdb_4ibb)
    receptor_atoms = [a for a in atoms if a["record"] == "ATOM"
                      and a["chain"] == "A"
                      and a["altloc"] in ("", "A")]
    ligand_atoms = [a for a in atoms
                    if a["record"] == "HETATM"
                    and a["resname"] == LIGAND_CODE
                    and a["chain"] == "A"
                    and a["altloc"] in ("", "A")]
    if not ligand_atoms:
        sys.exit(f"Ligand {LIGAND_CODE} not found in 4IBB — aborting.")
    print(f"[info] receptor atoms: {len(receptor_atoms)}, "
          f"GA017 atoms: {len(ligand_atoms)}")

    receptor_pdb = OUT / "receptor_4IBB.pdb"
    ligand_pdb = OUT / "ga017_crystal.pdb"
    write_pdb(receptor_atoms, receptor_pdb)
    write_pdb(ligand_atoms, ligand_pdb)

    # --- 2. Pocket residues within 5 A of crystal ligand ---------------------
    lig_xyz = np.array([a["xyz"] for a in heavy(ligand_atoms)])
    centre = lig_xyz.mean(axis=0)
    pocket = {}
    for a in receptor_atoms:
        d = np.min(np.linalg.norm(lig_xyz - a["xyz"], axis=1))
        if d <= 5.0:
            key = f"{a['resname']}{a['resseq']}"
            pocket[key] = min(pocket.get(key, 99.0), float(d))
    pocket_list = sorted(pocket.items(), key=lambda kv: kv[1])
    print("[info] pocket residues (<=5 A): "
          + ", ".join(f"{k} ({v:.1f} A)" for k, v in pocket_list))

    # --- 3. Prepare PDBQT and re-dock ---------------------------------------
    receptor_pdbqt = prepare_pdbqt(receptor_pdb, is_ligand=False)
    ligand_pdbqt = prepare_pdbqt(ligand_pdb, is_ligand=True)

    import shutil
    import subprocess
    vina_bin = shutil.which("vina")
    if not vina_bin:
        sys.exit("AutoDock Vina binary 'vina' not found on PATH. "
                 "Install it and re-run.")
    poses_pdbqt = OUT / "ga017_redocked.pdbqt"
    cmd = [vina_bin,
           "--receptor", str(receptor_pdbqt),
           "--ligand", str(ligand_pdbqt),
           "--center_x", f"{centre[0]:.3f}",
           "--center_y", f"{centre[1]:.3f}",
           "--center_z", f"{centre[2]:.3f}",
           "--size_x", str(BOX_SIZE),
           "--size_y", str(BOX_SIZE),
           "--size_z", str(BOX_SIZE),
           "--exhaustiveness", "32",
           "--num_modes", "5",
           "--seed", "42",
           "--out", str(poses_pdbqt)]
    print("[run ]", " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    print(proc.stdout)
    if proc.returncode != 0:
        print(proc.stderr)
        sys.exit("Vina failed — see output above.")
    # Parse top score from Vina stdout table (mode 1 affinity)
    top_score = None
    for line in proc.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            try:
                top_score = float(parts[1])
                break
            except ValueError:
                pass
    if top_score is None:
        sys.exit("Could not parse Vina score from output.")

    # First MODEL in the poses file = top-scoring pose
    pose_lines, in_model = [], False
    for line in poses_pdbqt.read_text().splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
        elif line.startswith("ENDMDL") and in_model:
            break
        elif in_model or line.startswith(("ATOM", "HETATM")):
            pose_lines.append(line)
    pose_pdb = OUT / "ga017_top_pose.pdb"
    pose_pdb.write_text("\n".join(pose_lines) + "\nEND\n")
    pose_atoms = parse_pdb_atoms(pose_pdb)

    # Match pose atoms to crystal atoms by name before RMSD
    ref_by_name = {a["name"]: a for a in heavy(ligand_atoms)}
    pose_matched = [a for a in heavy(pose_atoms) if a["name"] in ref_by_name]
    ref_matched = [ref_by_name[a["name"]] for a in pose_matched]
    rmsd = rmsd_heavy(pose_matched, ref_matched)

    # --- 4. Report ------------------------------------------------------------
    result = {
        "rmsd_angstrom": round(rmsd, 2),
        "pass_criterion_rmsd_le_2.0": rmsd <= PASS_RMSD,
        "ga017_docking_score_kcal_mol": round(top_score, 2),
        "pocket_residues_within_5A": [k for k, _ in pocket_list],
        "alphafold_accession": "B8XCM8",
        "alphafold_organism": organism,
        "alphafold_mean_plddt_ca": (round(mean_plddt, 1)
                                    if mean_plddt else None),
    }
    (OUT / "step1_result.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False))

    print("\n=== Step 1 result ===")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    if rmsd <= PASS_RMSD:
        print(f"PASS: RMSD {rmsd:.2f} A <= {PASS_RMSD} A. "
              "Setup is valid; proceed to Step 2.")
    else:
        print(f"FAIL: RMSD {rmsd:.2f} A > {PASS_RMSD} A. "
              "Do NOT screen. Fix the setup first.")


if __name__ == "__main__":
    main()
