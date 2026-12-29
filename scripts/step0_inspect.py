#!/usr/bin/env python3
"""
Step 0: Inspect inputs for the Ebola virus VP35 IID (4IBB) / Reston VP35-dsRNA (3KS8)
structural and energetic analysis pipeline.

Inspects:
  - 4IBB.pdb
  - 3KS8.pdb
  - step3_output/pose_CHEMBL2103870_EBOV_32.pdbqt

Outputs:
  - step0_inspection.json
  - Human-readable summary on stdout
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parent
PDB_4IBB_PATH = ROOT / "4IBB.pdb"
PDB_4IBB_EXISTING = ROOT / "step1_output" / "4IBB.pdb"
PDB_3KS8_PATH = ROOT / "3KS8.pdb"
POSE_PATH = ROOT / "step3_output" / "pose_CHEMBL2103870_EBOV_32.pdbqt"
OUT_JSON = ROOT / "step0_inspection.json"

RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"

# Explicit PDBQT atom type -> element mapping (stop on any unlisted type)
PDBQT_TYPE_TO_ELEMENT: dict[str, str] = {
    "C": "C",
    "A": "C",
    "N": "N",
    "NA": "N",
    "O": "O",
    "OA": "O",
    "S": "S",
    "SA": "S",
    "F": "F",
    "Cl": "Cl",
    "Br": "Br",
    "H": "H",
    "HD": "H",
}

RNA_RESNAMES = {"A", "C", "G", "U", "I", "ADE", "CYT", "GUA", "URA"}
PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def file_mtime_utc(path: Path) -> str:
    ts = path.stat().st_mtime
    return datetime.fromtimestamp(ts, tz=timezone.utc).isoformat()


def ensure_pdb(pdb_id: str, dest: Path, local_fallback: Path | None = None) -> dict[str, Any]:
    url = RCSB_URL.format(pdb_id=pdb_id)
    if dest.exists():
        return {
            "path": str(dest.relative_to(ROOT)),
            "sha256": sha256_file(dest),
            "download_url": url,
            "retrieved_utc": file_mtime_utc(dest),
            "retrieval_note": "already present locally",
        }
    if local_fallback is not None and local_fallback.exists():
        shutil.copy2(local_fallback, dest)
        return {
            "path": str(dest.relative_to(ROOT)),
            "sha256": sha256_file(dest),
            "download_url": url,
            "retrieved_utc": file_mtime_utc(local_fallback),
            "retrieval_note": f"copied from existing local file {local_fallback.relative_to(ROOT)}",
        }
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    dest.write_bytes(resp.content)
    now_utc = datetime.now(timezone.utc).isoformat()
    return {
        "path": str(dest.relative_to(ROOT)),
        "sha256": sha256_file(dest),
        "download_url": url,
        "retrieved_utc": now_utc,
        "retrieval_note": "downloaded from RCSB PDB",
    }


def inspect_pdb(path: Path) -> dict[str, Any]:
    atom_chains: set[str] = set()
    hetatm_chains: set[str] = set()
    altlocs_atom: set[str] = set()
    altlocs_hetatm: set[str] = set()

    # chain -> set of (resseq, icode, resname) from ATOM records only
    atom_residues: dict[str, dict[tuple[int, str], str]] = defaultdict(dict)
    # chain -> set of (resseq, icode, resname) from HETATM records
    hetatm_residues_per_chain: dict[str, dict[tuple[int, str], str]] = defaultdict(dict)
    hetatm_atoms_per_res: dict[tuple[str, int, str, str], list[tuple[str, str]]] = defaultdict(list)

    mse_residues: dict[tuple[str, str, int, str], int] = Counter()

    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            altloc = line[16:17]
            resname = line[17:20].strip()
            chain = line[21:22].strip() or "_"
            resseq = int(line[22:26].strip())
            icode = line[26:27].strip()
            element = line[76:78].strip() if len(line) >= 78 else ""

            if resname == "MSE":
                mse_residues[(rec, chain, resseq, icode)] += 1

            if rec == "ATOM":
                atom_chains.add(chain)
                altlocs_atom.add(altloc)
                atom_residues[chain][(resseq, icode)] = resname
            else:
                hetatm_chains.add(chain)
                altlocs_hetatm.add(altloc)
                hetatm_residues_per_chain[chain][(resseq, icode)] = resname
                hetatm_atoms_per_res[(chain, resseq, icode, resname)].append((altloc, element))

    chains_present = sorted(atom_chains | hetatm_chains)

    modelled_per_chain: dict[str, Any] = {}
    nucleotide_counts_per_rna_chain: dict[str, Any] = {}

    for ch in sorted(atom_residues.keys()):
        res_map = atom_residues[ch]
        sorted_keys = sorted(res_map.keys())
        resseqs = [k[0] for k in sorted_keys]
        resnames = [res_map[k] for k in sorted_keys]
        icodes = sorted({k[1] for k in sorted_keys if k[1]})

        n_prot = sum(1 for r in resnames if r in PROTEIN_RESNAMES)
        n_rna = sum(1 for r in resnames if r in RNA_RESNAMES)
        other_res = sorted({r for r in resnames if r not in PROTEIN_RESNAMES and r not in RNA_RESNAMES})

        # Detect gaps in integer resseq
        unique_nums = sorted(set(resseqs))
        gaps = []
        for a, b in zip(unique_nums, unique_nums[1:]):
            if b - a > 1:
                gaps.append([a + 1, b - 1])

        chain_type = "protein" if n_prot >= n_rna and n_prot > 0 else ("rna" if n_rna > 0 else "other")

        modelled_per_chain[ch] = {
            "chain_type": chain_type,
            "residue_count": len(sorted_keys),
            "min_resseq": min(resseqs),
            "max_resseq": max(resseqs),
            "insertion_codes": icodes,
            "internal_resseq_gaps": gaps,
            "protein_residue_count": n_prot,
            "rna_nucleotide_count": n_rna,
            "other_residue_names": other_res,
        }

        if n_rna > 0:
            nucleotide_counts_per_rna_chain[ch] = {
                "nucleotide_count": n_rna,
                "min_resseq": min(resseqs),
                "max_resseq": max(resseqs),
                "base_composition": dict(sorted(Counter(resnames).items())),
            }

    hetatm_counts_total: Counter[str] = Counter()
    hetatm_counts_by_chain: dict[str, dict[str, int]] = {}
    non_water_hetatm_details: list[dict[str, Any]] = []

    for ch in sorted(hetatm_residues_per_chain.keys()):
        c_counts = Counter(hetatm_residues_per_chain[ch].values())
        hetatm_counts_by_chain[ch] = dict(sorted(c_counts.items()))
        hetatm_counts_total.update(c_counts)

        for (resseq, icode), resname in sorted(hetatm_residues_per_chain[ch].items()):
            if resname == "HOH":
                continue
            atoms = hetatm_atoms_per_res[(ch, resseq, icode, resname)]
            altlocs_here = sorted({a for a, _ in atoms})
            heavy_blank_or_A = [el for a, el in atoms if a in (" ", "A") and el.upper() != "H"]
            non_water_hetatm_details.append({
                "chain": ch,
                "resseq": resseq,
                "icode": icode,
                "resname": resname,
                "total_atoms": len(atoms),
                "altlocs": altlocs_here,
                "heavy_atoms_altloc_blank_or_A": len(heavy_blank_or_A),
                "element_counts_altloc_blank_or_A": dict(sorted(Counter(heavy_blank_or_A).items())),
            })

    mse_list = [
        {
            "record_type": rec,
            "chain": ch,
            "resseq": resseq,
            "icode": icode,
            "atom_count": cnt,
        }
        for (rec, ch, resseq, icode), cnt in sorted(mse_residues.items())
    ]

    return {
        "chains_present": chains_present,
        "atom_chains": sorted(atom_chains),
        "hetatm_chains": sorted(hetatm_chains),
        "modelled_residues_per_chain_ATOM_only": modelled_per_chain,
        "hetatm_residue_counts_total": dict(sorted(hetatm_counts_total.items())),
        "hetatm_residue_counts_by_chain": hetatm_counts_by_chain,
        "non_water_hetatm_details": non_water_hetatm_details,
        "altloc_values_present": {
            "all": sorted(altlocs_atom | altlocs_hetatm),
            "ATOM": sorted(altlocs_atom),
            "HETATM": sorted(altlocs_hetatm),
        },
        "nucleotide_counts_per_rna_chain": nucleotide_counts_per_rna_chain,
        "mse_residues": mse_list,
    }


def format_heavy_formula(counts: dict[str, int]) -> str:
    # Standard C-first then alphabetical order for heavy atoms
    parts = []
    if "C" in counts:
        n = counts["C"]
        parts.append(f"C{n if n > 1 else ''}")
    for el in sorted(k for k in counts if k not in ("C", "H")):
        n = counts[el]
        parts.append(f"{el}{n if n > 1 else ''}")
    return "".join(parts)


def inspect_pdbqt_pose(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Missing pose file: {path}")

    model_count = 0
    in_model1 = False
    has_model_records = False
    vina_score: float | None = None
    smiles_remark: str | None = None

    atom_type_counts: Counter[str] = Counter()
    element_counts_all: Counter[str] = Counter()

    with path.open("r", encoding="utf-8") as f:
        for line_no, line in enumerate(f, start=1):
            if line.startswith("MODEL"):
                has_model_records = True
                model_count += 1
                in_model1 = (model_count == 1)
                continue
            if line.startswith("ENDMDL"):
                in_model1 = False
                continue

            active = in_model1 if has_model_records else True
            if not active:
                continue

            if line.startswith("REMARK VINA RESULT:") and vina_score is None:
                parts = line.split()
                if len(parts) >= 4:
                    vina_score = float(parts[3])
            elif line.startswith("REMARK SMILES ") and smiles_remark is None:
                smiles_remark = line[len("REMARK SMILES "):].strip()
            elif line.startswith(("ATOM  ", "HETATM")):
                # In PDBQT, atom type is in columns 78-79 (or last token)
                tokens = line.split()
                ad_type = tokens[-1]
                if ad_type not in PDBQT_TYPE_TO_ELEMENT:
                    raise ValueError(
                        f"Unlisted PDBQT atom type '{ad_type}' at line {line_no} of {path}: {line.rstrip()}"
                    )
                el = PDBQT_TYPE_TO_ELEMENT[ad_type]
                atom_type_counts[ad_type] += 1
                element_counts_all[el] += 1

    element_counts_heavy = {k: v for k, v in sorted(element_counts_all.items()) if k != "H"}
    heavy_atom_count = sum(element_counts_heavy.values())
    total_atom_count = sum(element_counts_all.values())

    return {
        "model_count": model_count if has_model_records else 1,
        "inspected_model": 1,
        "model1_vina_score_kcal_mol": vina_score,
        "model1_smiles_remark": smiles_remark,
        "pdbqt_type_to_element_table": PDBQT_TYPE_TO_ELEMENT,
        "model1_pdbqt_atom_type_counts": dict(sorted(atom_type_counts.items())),
        "model1_element_composition_all": dict(sorted(element_counts_all.items())),
        "model1_element_composition_heavy": element_counts_heavy,
        "model1_total_atom_count": total_atom_count,
        "model1_heavy_atom_count": heavy_atom_count,
        "model1_heavy_formula": format_heavy_formula(element_counts_heavy),
    }


def main() -> int:
    meta_4ibb = ensure_pdb("4IBB", PDB_4IBB_PATH, local_fallback=PDB_4IBB_EXISTING)
    meta_3ks8 = ensure_pdb("3KS8", PDB_3KS8_PATH, local_fallback=None)
    if not POSE_PATH.exists():
        raise FileNotFoundError(f"Required lumacaftor pose not found: {POSE_PATH}")
    meta_pose = {
        "path": str(POSE_PATH.relative_to(ROOT)),
        "sha256": sha256_file(POSE_PATH),
        "download_url": "local (earlier screen output, not downloaded)",
        "retrieved_utc": file_mtime_utc(POSE_PATH),
        "retrieval_note": "pre-existing docked pose from stage 2 screen (EBOV, exhaustiveness 32)",
    }

    result = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": {
            "4IBB.pdb": meta_4ibb,
            "3KS8.pdb": meta_3ks8,
            "lumacaftor_pose": meta_pose,
        },
        "inspection": {
            "4IBB.pdb": inspect_pdb(PDB_4IBB_PATH),
            "3KS8.pdb": inspect_pdb(PDB_3KS8_PATH),
            "lumacaftor_pose": inspect_pdbqt_pose(POSE_PATH),
        },
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    print(f"\nSaved inspection report to {OUT_JSON}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
