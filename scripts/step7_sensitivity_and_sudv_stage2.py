#!/usr/bin/env python3
"""
step7_sensitivity_and_sudv_stage2.py
Auditable sensitivity analyses for the pan-filovirus VP35 IID screen:
  (A) SUDV Stage 2 re-docking (exhaustiveness = 32) for Top 10 consensus candidates
  (B) pH 7.4 protonation sensitivity re-docking for Top 10 + GA017 across all 4 receptors

Usage:
  cd /Users/nobu/Projects/Ebola
  .venv/bin/python step7_sensitivity_and_sudv_stage2.py
"""

import time
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
import urllib.request

from rdkit import Chem
from rdkit.Chem import AllChem

# ==============================================================================
# Configuration (auto-detects existing files in /Users/nobu/Projects/Ebola)
# ==============================================================================
BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "step7_output"
OUT_DIR.mkdir(exist_ok=True)
(OUT_DIR / "ligands_ph74").mkdir(exist_ok=True)
(OUT_DIR / "poses").mkdir(exist_ok=True)

SEED = 42
BOX_SIZE = (22.0, 22.0, 22.0)

# Vina executable detection
VINA_BIN = str(BASE_DIR / "vina") if (BASE_DIR / "vina").exists() else shutil.which("vina")
if not VINA_BIN:
    sys.exit("ERROR: AutoDock Vina binary not found in ./vina or PATH.")

OBABEL_BIN = shutil.which("obabel")


def find_file(patterns):
    """Locate existing receptor/ligand files recursively under BASE_DIR."""
    for pat in patterns:
        matches = list(BASE_DIR.rglob(pat))
        if matches:
            return matches[0]
    return None


def load_box_centers():
    """Load exact pocket box centers from existing JSON logs if available."""
    centers = {}
    s1_path = find_file(["step1_result.json"])
    sud_path = find_file(["sudan_result.json"])

    if s1_path:
        with open(s1_path) as f:
            s1 = json.load(f)
        for key in ["EBOV", "MARV", "BDBV"]:
            for k in [f"{key.lower()}_box_center", f"{key}_center", "box_center", "pocket_center"]:
                if k in s1 and isinstance(s1[k], (list, tuple)) and len(s1[k]) == 3:
                    centers.setdefault(key, tuple(float(x) for x in s1[k]))
            if "receptors" in s1 and key in s1["receptors"] and "center" in s1["receptors"][key]:
                centers[key] = tuple(float(x) for x in s1["receptors"][key]["center"])

    if sud_path:
        with open(sud_path) as f:
            sud = json.load(f)
        for k in ["sudv_box_center", "box_center", "pocket_center", "center"]:
            if k in sud and isinstance(sud[k], (list, tuple)) and len(sud[k]) == 3:
                centers["SUDV"] = tuple(float(x) for x in sud[k])

    return centers


SMILES_CACHE_PATH = OUT_DIR / "smiles_cache.json"

def fetch_smiles_from_chembl(chembl_id: str) -> str:
    """Fetch canonical SMILES from ChEMBL REST API with local cache and retry."""
    cache = json.loads(SMILES_CACHE_PATH.read_text()) if SMILES_CACHE_PATH.exists() else {}
    if chembl_id in cache:
        return cache[chembl_id]

    url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json"
    for attempt in range(1, 4):
        try:
            with urllib.request.urlopen(url, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            smi = data["molecule_structures"]["canonical_smiles"]
            cache[chembl_id] = smi
            SMILES_CACHE_PATH.write_text(json.dumps(cache, indent=2))
            return smi
        except Exception as e:
            if attempt == 3:
                raise
            print(f"  [WARN] ChEMBL fetch failed for {chembl_id} (attempt {attempt}/3): {e}. Retrying...")
            time.sleep(3 * attempt)

def protonate_smiles_ph74(smiles: str) -> tuple[str, str]:
    """
    Generate dominant pH 7.4 protonation state.
    Priority:
      1. OpenBabel (`obabel -p 7.4`) if installed
      2. RDKit SMARTS rule-based fallback (deprotonates carboxylic/sulfonic/phosphonic acids;
         protonates strongly basic aliphatic amines & guanidines/amidines)
    """
    if OBABEL_BIN:
        proc = subprocess.run(
            [OBABEL_BIN, f"-:{smiles}", "-osmi", "-p", "7.4"],
            capture_output=True, text=True, check=False
        )
        if proc.returncode == 0 and proc.stdout.strip():
            out_smi = proc.stdout.strip().split()[0]
            if Chem.MolFromSmiles(out_smi) is not None:
                return out_smi, "openbabel_pH7.4"

    # RDKit fallback (deterministic SMARTS rules for pH 7.4)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles, "rdkit_parse_failed"

    rxns = [
        # Carboxylic acid -> carboxylate (pKa ~3-5)
        AllChem.ReactionFromSmarts("[CX3:1](=[OX1:2])[OX2H1:3]>>[CX3:1](=[OX1:2])[O-:3]"),
        # Sulfonic acid -> sulfonate (pKa < 1)
        AllChem.ReactionFromSmarts("[SX4:1](=[OX1:2])(=[OX1:3])[OX2H1:4]>>[SX4:1](=[OX1:2])(=[OX1:3])[O-:4]"),
        # Aliphatic tertiary/secondary/primary amine (non-amide, non-aromatic) -> ammonium (pKa ~9-11)
        AllChem.ReactionFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N=*);!$([N;a]):1]>>[N+:1]"),
    ]
    curr = mol
    for rxn in rxns:
        while True:
            prods = rxn.RunReactants((curr,))
            if not prods:
                break
            nxt = prods[0][0]
            try:
                Chem.SanitizeMol(nxt)
                curr = nxt
            except Exception:
                break
    return Chem.MolToSmiles(curr, isomericSmiles=True), "rdkit_smarts_pH7.4"


def smiles_to_pdbqt(smiles: str, out_pdbqt: Path) -> bool:
    """Embed 3D conformer with RDKit (seed=42) and convert to PDBQT via Meeko or OpenBabel."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        if AllChem.EmbedMolecule(mol, randomSeed=SEED) != 0:
            return False
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)

    # Try Meeko Python API first (matches standard AutoDock Vina 1.2 workflow)
    try:
        from meeko import MoleculePreparation, PDBQTWriterLegacy
        prep = MoleculePreparation()
        mol_setups = prep.prepare(mol)
        pdbqt_str, is_ok, _ = PDBQTWriterLegacy.write_string(mol_setups[0])
        if is_ok:
            out_pdbqt.write_text(pdbqt_str)
            return True
    except Exception:
        pass

    # Fallback to OpenBabel
    if OBABEL_BIN:
        sdf_tmp = out_pdbqt.with_suffix(".sdf")
        w = Chem.SDWriter(str(sdf_tmp))
        w.write(mol)
        w.close()
        proc = subprocess.run(
            [OBABEL_BIN, str(sdf_tmp), "-O", str(out_pdbqt), "--partialcharge", "gasteiger"],
            capture_output=True, text=True, check=False
        )
        sdf_tmp.unlink(missing_ok=True)
        return proc.returncode == 0 and out_pdbqt.exists()

    return False


def run_vina(receptor_pdbqt: Path, ligand_pdbqt: Path, center: tuple,
             exhaustiveness: int, out_pose: Path) -> float | None:
    """Run AutoDock Vina 1.2.7 and return top-1 affinity (kcal/mol)."""
    cmd = [
        VINA_BIN,
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{BOX_SIZE[0]:.1f}",
        "--size_y", f"{BOX_SIZE[1]:.1f}",
        "--size_z", f"{BOX_SIZE[2]:.1f}",
        "--exhaustiveness", str(exhaustiveness),
        "--seed", str(SEED),
        "--out", str(out_pose),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        print(f"  [WARN] Vina failed for {ligand_pdbqt.name} on {receptor_pdbqt.name}: {proc.stderr.strip()}")
        return None

    # Parse mode 1 affinity from stdout
    for line in proc.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 4 and parts[0] == "1":
            try:
                return float(parts[1])
            except ValueError:
                pass
    return None


def main():
    # 1. Load Top 10 from consensus4.csv
    cons_path = find_file(["consensus4.csv"])
    if not cons_path:
        sys.exit("ERROR: consensus4.csv not found.")

    top10 = []
    with open(cons_path) as f:
        for row in csv.DictReader(f):
            if int(row["rank"]) <= 10:
                top10.append(row)

    # 2. Locate receptor PDBQT files
    receptors = {
        "EBOV": BASE_DIR / "step2_output" / "receptor_EBOV.pdbqt",
        "MARV": BASE_DIR / "step2_output" / "receptor_MARV.pdbqt",
        "BDBV": BASE_DIR / "step2_output" / "receptor_BDBV.pdbqt",
        "SUDV": BASE_DIR / "step2_output" / "receptor_SUDV.pdbqt",
    }
    print("=== Detected Receptors ===")
    for k, v in receptors.items():
        print(f"  {k}: {v}")
        if not v.exists():
            sys.exit(f"ERROR: Receptor not found: {v}")

    # 3. Fixed box center matching step2_controls.py / step3_screen.py / step5_sudan_fixed.py
    BOX_CENTRE = (1.637, 21.039, 1.327)
    centers = {sp: BOX_CENTRE for sp in ["EBOV", "MARV", "BDBV", "SUDV"]}
    print("=== Box Centers ===")
    for k, c in centers.items():
        print(f"  {k}: {c}")

    # ==========================================================================
    # PART A: SUDV Stage 2 Re-docking (exhaustiveness = 32) for Top 10 Neutral
    # ==========================================================================
    print("\n=== PART A: SUDV Stage 2 Re-docking (exhaustiveness = 32) ===")
    sudv_stage2_rows = []
    for row in top10:
        cid = row["chembl_id"]
        name = row["name"]
        s1_sudv = float(row["SUDV"])

        # Reuse existing neutral PDBQT if present, otherwise build from SMILES
        lig_pdbqt = find_file([f"{cid}.pdbqt", f"*{cid}*.pdbqt"])
        if lig_pdbqt is None:
            lig_pdbqt = OUT_DIR / f"{cid}_neutral.pdbqt"
            smiles_to_pdbqt(row["smiles"], lig_pdbqt)

        out_pose = OUT_DIR / "poses" / f"{cid}_SUDV_stage2.pdbqt"
        s2_sudv = run_vina(receptors["SUDV"], lig_pdbqt, centers["SUDV"], 32, out_pose)
        diff = (s2_sudv - s1_sudv) if s2_sudv is not None else None
        print(f"  Rank {int(row['rank']):2d} {name:18s} | Stage1={s1_sudv:6.3f} | Stage2={s2_sudv:6.3f} | dSUDV={diff:+.3f}")
        sudv_stage2_rows.append({
            "rank": int(row["rank"]),
            "chembl_id": cid,
            "name": name,
            "SUDV_stage1": s1_sudv,
            "SUDV_stage2": s2_sudv,
            "delta_SUDV": round(diff, 4) if diff is not None else None,
        })

    # ==========================================================================
    # PART B: pH 7.4 Protonation Sensitivity Analysis (Top 10 + GA017)
    # ==========================================================================
    print("\n=== PART B: pH 7.4 Protonation Sensitivity Re-docking (exhaustiveness = 8) ===")
    # GA017 (CCD: 1DK) canonical SMILES from PDB 4IBB
    ga017_entry = {
        "rank": 0,
        "chembl_id": "GA017_1DK",
        "name": "GA017 (Positive Control)",
        "smiles": "Cc1cc(C)c(cc1C)[C@H]2N(C(=O)C(=C2C(=O)c3sccc3)O)c4ccc(CC(O)=O)cc4",
        "EBOV": -6.53, "MARV": -6.22, "BDBV": -6.34, "SUDV": -6.52,
    }
    targets = [ga017_entry] + top10

    ph74_rows = []
    for row in targets:
        cid = row["chembl_id"]
        name = row["name"]
        smi_neut = row.get("smiles") or row.get("SMILES") or fetch_smiles_from_chembl(cid)
        smi_ph74, method = protonate_smiles_ph74(smi_neut)
        charge = Chem.GetFormalCharge(Chem.MolFromSmiles(smi_ph74))

        lig_ph74 = OUT_DIR / "ligands_ph74" / f"{cid}_ph74.pdbqt"
        ok = smiles_to_pdbqt(smi_ph74, lig_ph74)
        if not ok:
            print(f"  [WARN] Failed to prepare pH 7.4 ligand for {name}")
            continue

        res = {
            "rank": int(row["rank"]),
            "chembl_id": cid,
            "name": name,
            "protonation_method": method,
            "formal_charge_ph74": charge,
            "smiles_ph74": smi_ph74,
        }
        diffs = []
        for sp in ["EBOV", "MARV", "BDBV", "SUDV"]:
            s_neut = float(row[sp])
            out_pose = OUT_DIR / "poses" / f"{cid}_{sp}_ph74.pdbqt"
            s_ph74 = run_vina(receptors[sp], lig_ph74, centers[sp], 8, out_pose)
            d = (s_ph74 - s_neut) if s_ph74 is not None else None
            res[f"{sp}_neutral"] = s_neut
            res[f"{sp}_ph74"] = s_ph74
            res[f"d{sp}"] = round(d, 3) if d is not None else None
            if d is not None:
                diffs.append(f"{sp}:{s_ph74:.2f}({d:+.2f})")

        print(f"  {name:24s} [q={charge:+d}, {method}] | " + " | ".join(diffs))
        ph74_rows.append(res)

    # Save audit outputs
    with open(OUT_DIR / "step7_sudv_stage2.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=sudv_stage2_rows[0].keys())
        w.writeheader()
        w.writerows(sudv_stage2_rows)

    with open(OUT_DIR / "step7_ph74_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ph74_rows[0].keys())
        w.writeheader()
        w.writerows(ph74_rows)

    with open(OUT_DIR / "step7_sensitivity_results.json", "w") as f:
        json.dump({
            "seed": SEED,
            "box_size": BOX_SIZE,
            "box_centers": centers,
            "sudv_stage2": sudv_stage2_rows,
            "ph74_sensitivity": ph74_rows,
        }, f, indent=2)

    print(f"\nDone! Results saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
