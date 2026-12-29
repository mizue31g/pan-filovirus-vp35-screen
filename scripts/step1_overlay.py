#!/usr/bin/env python3
"""
Step 1: Geometric overlay of EBOV VP35 IID (4IBB, Chain A) + ligands (lumacaftor
docked pose and GA017 crystal pose) onto Reston VP35-dsRNA (3KS8, biological
assembly chains A, B, E, F).

Asserts all inputs against frozen expected_inputs.json.
Produces:
  - step1_residue_mapping.csv
  - step1_close_pairs.csv
  - step1_overlay_metrics.json
  - step1_overlay_lumacaftor_on_3KS8_A.pdb
  - step1_overlay_lumacaftor_on_3KS8_B.pdb
  - step1_overlay_GA017_on_3KS8_A.pdb
  - step1_overlay_GA017_on_3KS8_B.pdb
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import Bio
import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import Superimposer

ROOT = Path(__file__).resolve().parent
EXPECTED_JSON = ROOT / "expected_inputs.json"
OUT_MAPPING_CSV = ROOT / "step1_residue_mapping.csv"
OUT_CLOSE_PAIRS_CSV = ROOT / "step1_close_pairs.csv"
OUT_METRICS_JSON = ROOT / "step1_overlay_metrics.json"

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

# Stated van der Waals radii table (Angstroms); stop on any unlisted element
VDW_RADII: dict[str, float] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "P": 1.80,
    "S": 1.80,
    "F": 1.47,
    "Cl": 1.75,
    "Br": 1.85,
}

RNA_RESNAMES = {"A", "C", "G", "U", "I", "ADE", "CYT", "GUA", "URA"}
BACKBONE_ATOMS = {"N", "CA", "C", "O"}


@dataclass
class AtomRec:
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: int
    icode: str
    coord: np.ndarray
    element: str
    record: str = "ATOM"

    @property
    def res_label(self) -> str:
        return f"{self.chain}:{self.resname}{self.resseq}{self.icode}"

    @property
    def atom_label(self) -> str:
        return f"{self.chain}:{self.resname}{self.resseq}{self.icode}:{self.name}"


class SimpleAtomWrapper:
    """Minimal wrapper providing get_coord() for Bio.PDB.Superimposer."""
    def __init__(self, coord: np.ndarray) -> None:
        self._coord = np.asarray(coord, dtype=float)

    def get_coord(self) -> np.ndarray:
        return self._coord


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def normalize_element(raw_el: str, atom_name: str) -> str:
    el = raw_el.strip()
    if not el:
        # Fallback from atom name if PDB element column is blank
        el = "".join(ch for ch in atom_name.strip() if ch.isalpha())[:2]
    if len(el) == 2:
        el = el[0].upper() + el[1].lower()
    elif len(el) == 1:
        el = el.upper()
    return el


def vdw_radius(el: str) -> float:
    if el not in VDW_RADII:
        raise ValueError(f"Element '{el}' is not in the stated VDW_RADII table: {sorted(VDW_RADII.keys())}")
    return VDW_RADII[el]


def res3_to_1(resname: str) -> str:
    key = resname.strip().capitalize()
    if key in protein_letters_3to1:
        return protein_letters_3to1[key]
    raise ValueError(f"Unexpected non-standard amino acid residue name: '{resname}'")


def parse_pdb_atoms(
    path: Path,
    allowed_records: tuple[str, ...] = ("ATOM",),
    allowed_chains: set[str] | None = None,
    allowed_altlocs: set[str] | None = None,
    allowed_resnames: set[str] | None = None,
    heavy_only: bool = True,
) -> list[AtomRec]:
    atoms: list[AtomRec] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in allowed_records:
                continue
            altloc = line[16:17]
            if allowed_altlocs is not None and altloc not in allowed_altlocs:
                continue
            resname = line[17:20].strip()
            if allowed_resnames is not None and resname not in allowed_resnames:
                continue
            chain = line[21:22].strip() or "_"
            if allowed_chains is not None and chain not in allowed_chains:
                continue
            serial = int(line[6:11].strip())
            name = line[12:16].strip()
            resseq = int(line[22:26].strip())
            icode = line[26:27].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            raw_el = line[76:78] if len(line) >= 78 else ""
            el = normalize_element(raw_el, name)
            if heavy_only and el == "H":
                continue
            atoms.append(
                AtomRec(
                    serial=serial,
                    name=name,
                    altloc=altloc,
                    resname=resname,
                    chain=chain,
                    resseq=resseq,
                    icode=icode,
                    coord=np.array([x, y, z], dtype=float),
                    element=el,
                    record=rec,
                )
            )
    return atoms


def parse_pdbqt_model1_heavy(path: Path) -> list[AtomRec]:
    atoms: list[AtomRec] = []
    model_idx = 0
    in_model1 = False
    has_models = False
    with path.open("r", encoding="utf-8") as f:
        for line_no, line in enumerate(f, start=1):
            if line.startswith("MODEL"):
                has_models = True
                model_idx += 1
                in_model1 = (model_idx == 1)
                continue
            if line.startswith("ENDMDL"):
                in_model1 = False
                continue
            if has_models and not in_model1:
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            tokens = line.split()
            ad_type = tokens[-1]
            if ad_type not in PDBQT_TYPE_TO_ELEMENT:
                raise ValueError(f"Unlisted PDBQT atom type '{ad_type}' at {path}:{line_no}")
            el = PDBQT_TYPE_TO_ELEMENT[ad_type]
            if el == "H":
                continue
            serial = int(line[6:11].strip())
            name = line[12:16].strip()
            resname = "LUM"
            chain = "L"
            resseq = 1
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            atoms.append(
                AtomRec(
                    serial=serial,
                    name=f"{name}{serial}" if len(name) <= 2 else name,
                    altloc=" ",
                    resname=resname,
                    chain=chain,
                    resseq=resseq,
                    icode="",
                    coord=np.array([x, y, z], dtype=float),
                    element=el,
                    record="HETATM",
                )
            )
    return atoms


def get_modelled_residues_from_atoms(atoms: list[AtomRec]) -> list[tuple[int, str, str]]:
    """Return ordered unique (resseq, icode, resname) from ATOM records."""
    seen: dict[tuple[int, str], str] = {}
    for a in atoms:
        key = (a.resseq, a.icode)
        if key not in seen:
            seen[key] = a.resname
    return [(k[0], k[1], seen[k]) for k in sorted(seen.keys())]


def build_ca_map(atoms: list[AtomRec]) -> dict[tuple[int, str], AtomRec]:
    ca_map: dict[tuple[int, str], AtomRec] = {}
    for a in atoms:
        if a.name == "CA":
            key = (a.resseq, a.icode)
            if key in ca_map:
                raise ValueError(f"Duplicate CA for residue {a.res_label}")
            ca_map[key] = a
    return ca_map


def align_chains(
    ref_residues: list[tuple[int, str, str]],
    tgt_residues: list[tuple[int, str, str]],
    tgt_chain: str,
) -> dict[str, Any]:
    ref_seq = "".join(res3_to_1(r[2]) for r in ref_residues)
    tgt_seq = "".join(res3_to_1(r[2]) for r in tgt_residues)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    aln = aligner.align(ref_seq, tgt_seq)[0]

    # Walk aligned blocks to build residue-level correspondence
    ref_blocks, tgt_blocks = aln.aligned
    pairs: list[dict[str, Any]] = []
    identical = 0
    for (r_start, r_end), (t_start, t_end) in zip(ref_blocks, tgt_blocks):
        assert (r_end - r_start) == (t_end - t_start)
        for offset in range(r_end - r_start):
            ri = r_start + offset
            ti = t_start + offset
            r_resseq, r_icode, r_resname = ref_residues[ri]
            t_resseq, t_icode, t_resname = tgt_residues[ti]
            r_aa = ref_seq[ri]
            t_aa = tgt_seq[ti]
            is_id = (r_aa == t_aa)
            if is_id:
                identical += 1
            pairs.append({
                "chain": tgt_chain,
                "ebov_resseq": r_resseq,
                "ebov_icode": r_icode,
                "ebov_resname": r_resname,
                "ebov_aa": r_aa,
                "reston_resseq": t_resseq,
                "reston_icode": t_icode,
                "reston_resname": t_resname,
                "reston_aa": t_aa,
                "identical": is_id,
            })

    aligned_len = len(pairs)
    identity_over_aligned = identical / aligned_len if aligned_len > 0 else 0.0
    identity_over_shorter = identical / min(len(ref_seq), len(tgt_seq))

    return {
        "aligner_params": {
            "mode": "global",
            "substitution_matrix": "BLOSUM62",
            "open_gap_score": -10.0,
            "extend_gap_score": -0.5,
            "biopython_version": Bio.__version__,
        },
        "alignment_score": float(aln.score),
        "ebov_length": len(ref_seq),
        "reston_length": len(tgt_seq),
        "aligned_pairs_count": aligned_len,
        "identical_pairs_count": identical,
        "sequence_identity_over_aligned_pct": round(identity_over_aligned * 100.0, 2),
        "sequence_identity_over_shorter_pct": round(identity_over_shorter * 100.0, 2),
        "pairs": pairs,
    }


def apply_transform(atoms: list[AtomRec], rot: np.ndarray, tran: np.ndarray) -> list[AtomRec]:
    out: list[AtomRec] = []
    for a in atoms:
        # Bio.PDB.Superimposer applies: new_coord = np.dot(coord, rot) + tran
        new_coord = np.dot(a.coord, rot) + tran
        out.append(
            AtomRec(
                serial=a.serial,
                name=a.name,
                altloc=a.altloc,
                resname=a.resname,
                chain=a.chain,
                resseq=a.resseq,
                icode=a.icode,
                coord=new_coord,
                element=a.element,
                record=a.record,
            )
        )
    return out


def compute_contact_metrics(
    src_atoms: list[AtomRec],
    tgt_atoms: list[AtomRec],
    src_label: str,
    tgt_group_label: str,
    protomer: str,
    close_pairs_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    src_coords = np.array([a.coord for a in src_atoms], dtype=float)
    tgt_coords = np.array([a.coord for a in tgt_atoms], dtype=float)

    # Validate elements against VDW_RADII upfront
    src_radii = np.array([vdw_radius(a.element) for a in src_atoms], dtype=float)
    tgt_radii = np.array([vdw_radius(a.element) for a in tgt_atoms], dtype=float)

    # Pairwise distance matrix (N_src x N_tgt)
    diff = src_coords[:, None, :] - tgt_coords[None, :, :]
    dists = np.sqrt(np.sum(diff * diff, axis=-1))

    min_idx = np.unravel_index(int(np.argmin(dists)), dists.shape)
    min_dist = float(dists[min_idx])
    min_src = src_atoms[min_idx[0]]
    min_tgt = tgt_atoms[min_idx[1]]

    vdw_sum = src_radii[:, None] + tgt_radii[None, :]
    severe_mask = dists < (0.75 * vdw_sum)
    close_mask = dists <= 4.0

    severe_indices = np.argwhere(severe_mask)
    close_indices = np.argwhere(close_mask)

    distinct_src_atoms_close = sorted({src_atoms[i].atom_label for i, _ in close_indices})
    distinct_tgt_residues_close = sorted({tgt_atoms[j].res_label for _, j in close_indices})

    severe_pairs_list = []
    for i, j in severe_indices:
        sa, ta = src_atoms[i], tgt_atoms[j]
        d = float(dists[i, j])
        vsum = float(vdw_sum[i, j])
        severe_pairs_list.append({
            "src_atom": sa.atom_label,
            "src_element": sa.element,
            "tgt_atom": ta.atom_label,
            "tgt_element": ta.element,
            "distance_A": round(d, 4),
            "vdw_sum_A": round(vsum, 4),
            "ratio_to_vdw_sum": round(d / vsum, 4),
        })

    if close_pairs_rows is not None:
        for i, j in close_indices:
            sa, ta = src_atoms[i], tgt_atoms[j]
            d = float(dists[i, j])
            vsum = float(vdw_sum[i, j])
            close_pairs_rows.append({
                "protomer": protomer,
                "ligand_or_src": src_label,
                "target_group": tgt_group_label,
                "src_atom": sa.atom_label,
                "src_element": sa.element,
                "tgt_atom": ta.atom_label,
                "tgt_element": ta.element,
                "distance_A": round(d, 4),
                "vdw_sum_A": round(vsum, 4),
                "is_severe_overlap": bool(d < 0.75 * vsum),
            })

    return {
        "min_dist_A": round(min_dist, 4),
        "min_dist_pair": {
            "src_atom": min_src.atom_label,
            "src_element": min_src.element,
            "tgt_atom": min_tgt.atom_label,
            "tgt_element": min_tgt.element,
        },
        "severe_overlap_count": int(len(severe_indices)),
        "severe_overlaps": severe_pairs_list,
        "close_contact_pair_count_le_4A": int(len(close_indices)),
        "distinct_src_atoms_le_4A": len(distinct_src_atoms_close),
        "distinct_tgt_residues_le_4A": len(distinct_tgt_residues_close),
        "distinct_tgt_residue_list_le_4A": distinct_tgt_residues_close,
    }


def write_ligand_pdb(atoms: list[AtomRec], path: Path, remark: str) -> None:
    lines = [f"REMARK   1 {remark}\n"]
    for idx, a in enumerate(atoms, start=1):
        name_fmt = f" {a.name:<3s}" if len(a.name) < 4 else f"{a.name[:4]:<4s}"
        lines.append(
            f"HETATM{idx:5d} {name_fmt} {a.resname:>3s} {a.chain:1s}{a.resseq:4d}    "
            f"{a.coord[0]:8.3f}{a.coord[1]:8.3f}{a.coord[2]:8.3f}"
            f"  1.00  0.00          {a.element:>2s}\n"
        )
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")


def assert_eq(actual: Any, expected: Any, label: str) -> None:
    if actual != expected:
        raise AssertionError(f"Assertion failed for {label}: expected={expected!r}, actual={actual!r}")


def main() -> int:
    if not EXPECTED_JSON.exists():
        raise FileNotFoundError(f"Frozen expected_inputs.json not found: {EXPECTED_JSON}")
    expected = json.loads(EXPECTED_JSON.read_text(encoding="utf-8"))

    pdb_4ibb = ROOT / expected["inputs"]["4IBB.pdb"]["path"]
    pdb_3ks8 = ROOT / expected["inputs"]["3KS8.pdb"]["path"]
    pose_lum = ROOT / expected["inputs"]["lumacaftor_pose"]["path"]

    # --- Assert file existence & SHA-256 against expected_inputs.json ---
    for key, p in [("4IBB.pdb", pdb_4ibb), ("3KS8.pdb", pdb_3ks8), ("lumacaftor_pose", pose_lum)]:
        if not p.exists():
            raise FileNotFoundError(f"Missing required input {key}: {p}")
        actual_sha = sha256_file(p)
        assert_eq(actual_sha, expected["inputs"][key]["sha256"], f"{key} SHA-256")

    # --- Verify 3KS8 chain composition against expected_inputs.json ---
    all_3ks8_atom = parse_pdb_atoms(pdb_3ks8, allowed_records=("ATOM",), heavy_only=True)
    chains_3ks8_atom = sorted({a.chain for a in all_3ks8_atom})
    assert_eq(
        chains_3ks8_atom,
        expected["inputs"]["3KS8.pdb"]["chains_present"],
        "3KS8 ATOM chains present",
    )
    protein_chains_found = sorted({a.chain for a in all_3ks8_atom if a.resname not in RNA_RESNAMES})
    rna_chains_found = sorted({a.chain for a in all_3ks8_atom if a.resname in RNA_RESNAMES})
    assert_eq(protein_chains_found, expected["inputs"]["3KS8.pdb"]["protein_chains"], "3KS8 protein chains")
    assert_eq(rna_chains_found, expected["inputs"]["3KS8.pdb"]["rna_chains"], "3KS8 RNA chains")

    # Check MSE absence in both PDBs
    mse_4ibb = parse_pdb_atoms(pdb_4ibb, allowed_records=("ATOM", "HETATM"), allowed_resnames={"MSE"}, heavy_only=False)
    mse_3ks8 = parse_pdb_atoms(pdb_3ks8, allowed_records=("ATOM", "HETATM"), allowed_resnames={"MSE"}, heavy_only=False)
    assert_eq(len(mse_4ibb), expected["inputs"]["4IBB.pdb"]["mse_count"], "4IBB MSE count")
    assert_eq(len(mse_3ks8), expected["inputs"]["3KS8.pdb"]["mse_count"], "3KS8 MSE count")

    # --- Task 1: Extract 4IBB Chain A protein, GA017 (1DK Chain A), Lumacaftor pose ---
    ebov_A_atoms = parse_pdb_atoms(
        pdb_4ibb,
        allowed_records=("ATOM",),
        allowed_chains={"A"},
        allowed_altlocs={" ", "A"},
        heavy_only=True,
    )
    ebov_B_atoms = parse_pdb_atoms(
        pdb_4ibb,
        allowed_records=("ATOM",),
        allowed_chains={"B"},
        allowed_altlocs={" ", "A"},
        heavy_only=True,
    )
    ebov_A_res = get_modelled_residues_from_atoms(ebov_A_atoms)
    ebov_A_resseqs = [r[0] for r in ebov_A_res]
    assert_eq(len(ebov_A_res), expected["inputs"]["4IBB.pdb"]["chain_A"]["residue_count"], "4IBB Chain A residue count")
    assert_eq(min(ebov_A_resseqs), expected["inputs"]["4IBB.pdb"]["chain_A"]["min_resseq"], "4IBB Chain A min_resseq")
    assert_eq(max(ebov_A_resseqs), expected["inputs"]["4IBB.pdb"]["chain_A"]["max_resseq"], "4IBB Chain A max_resseq")
    tag_lo, tag_hi = expected["inputs"]["4IBB.pdb"]["chain_A"]["forbidden_tag_range"]
    ebov_tag_found = [r for r in ebov_A_resseqs if tag_lo <= r <= tag_hi]
    assert_eq(ebov_tag_found, [], f"4IBB Chain A forbidden tag residues {tag_lo}-{tag_hi}")

    ga017_atoms = parse_pdb_atoms(
        pdb_4ibb,
        allowed_records=("HETATM",),
        allowed_chains={"A"},
        allowed_altlocs={" ", "A"},
        allowed_resnames={"1DK"},
        heavy_only=True,
    )
    assert_eq(len(ga017_atoms), expected["inputs"]["4IBB.pdb"]["ga017_chain_A"]["heavy_atom_count"], "GA017 (1DK) heavy atom count")
    ga017_el_counts = dict(sorted(Counter(a.element for a in ga017_atoms).items()))
    assert_eq(ga017_el_counts, expected["inputs"]["4IBB.pdb"]["ga017_chain_A"]["element_counts_heavy"], "GA017 (1DK) element composition")

    lum_atoms = parse_pdbqt_model1_heavy(pose_lum)
    assert_eq(len(lum_atoms), expected["inputs"]["lumacaftor_pose"]["heavy_atom_count"], "Lumacaftor heavy atom count")
    lum_el_counts = dict(sorted(Counter(a.element for a in lum_atoms).items()))
    assert_eq(lum_el_counts, expected["inputs"]["lumacaftor_pose"]["element_counts_heavy"], "Lumacaftor element composition")

    # Extract 3KS8 biological assembly chains A, B (protein) and E, F (dsRNA)
    reston_atoms: dict[str, list[AtomRec]] = {}
    reston_res: dict[str, list[tuple[int, str, str]]] = {}
    for ch in ("A", "B"):
        ch_atoms = parse_pdb_atoms(
            pdb_3ks8,
            allowed_records=("ATOM",),
            allowed_chains={ch},
            allowed_altlocs={" ", "A"},
            heavy_only=True,
        )
        ch_res = get_modelled_residues_from_atoms(ch_atoms)
        ch_resseqs = [r[0] for r in ch_res]
        exp_ch = expected["inputs"]["3KS8.pdb"][f"chain_{ch}"]
        assert_eq(len(ch_res), exp_ch["residue_count"], f"3KS8 Chain {ch} residue count")
        assert_eq(min(ch_resseqs), exp_ch["min_resseq"], f"3KS8 Chain {ch} min_resseq")
        assert_eq(max(ch_resseqs), exp_ch["max_resseq"], f"3KS8 Chain {ch} max_resseq")
        r_tag_lo, r_tag_hi = exp_ch["forbidden_tag_range"]
        r_tag_found = [r for r in ch_resseqs if r_tag_lo <= r <= r_tag_hi]
        assert_eq(r_tag_found, [], f"3KS8 Chain {ch} forbidden expression tag residues {r_tag_lo}-{r_tag_hi}")
        reston_atoms[ch] = ch_atoms
        reston_res[ch] = ch_res

    rna_atoms = parse_pdb_atoms(
        pdb_3ks8,
        allowed_records=("ATOM",),
        allowed_chains={"E", "F"},
        allowed_altlocs={" ", "A"},
        heavy_only=True,
    )
    rna_E_res = get_modelled_residues_from_atoms([a for a in rna_atoms if a.chain == "E"])
    rna_F_res = get_modelled_residues_from_atoms([a for a in rna_atoms if a.chain == "F"])
    assert_eq(len(rna_E_res), expected["inputs"]["3KS8.pdb"]["chain_E_nucleotide_count"], "3KS8 Chain E nucleotide count")
    assert_eq(len(rna_F_res), expected["inputs"]["3KS8.pdb"]["chain_F_nucleotide_count"], "3KS8 Chain F nucleotide count")

    # --- Task 2: Sequence alignment & residue correspondence for protomers A and B ---
    mapping_rows: list[dict[str, Any]] = []
    alignments: dict[str, dict[str, Any]] = {}
    ebov_ca_map = build_ca_map(ebov_A_atoms)

    for ch in ("A", "B"):
        aln_info = align_chains(ebov_A_res, reston_res[ch], ch)
        if aln_info["sequence_identity_over_aligned_pct"] < 70.0:
            raise AssertionError(
                f"Sequence identity for 4IBB A vs 3KS8 {ch} is "
                f"{aln_info['sequence_identity_over_aligned_pct']}% (< 70%)"
            )
        # Sanity-check known CBP offset (R305->R294, K309->K298, R312->R301)
        pair_by_ebov = {p["ebov_resseq"]: p for p in aln_info["pairs"]}
        for ebov_num_str, exp_map in expected["known_ebov_to_reston_cbp_offset"].items():
            ebov_num = int(ebov_num_str)
            if ebov_num not in pair_by_ebov:
                raise AssertionError(f"EBOV residue {ebov_num} missing from 3KS8 Chain {ch} alignment")
            p = pair_by_ebov[ebov_num]
            assert_eq(p["ebov_aa"], exp_map["ebov_aa"], f"Chain {ch} EBOV {ebov_num} AA")
            assert_eq(p["reston_resseq"], exp_map["reston_resseq"], f"Chain {ch} EBOV {ebov_num} -> Reston resseq")
            assert_eq(p["reston_aa"], exp_map["reston_aa"], f"Chain {ch} EBOV {ebov_num} -> Reston AA")

        alignments[ch] = aln_info
        mapping_rows.extend(aln_info["pairs"])

    # Write combined step1_residue_mapping.csv
    with OUT_MAPPING_CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "chain", "ebov_resseq", "ebov_icode", "ebov_resname", "ebov_aa",
                "reston_resseq", "reston_icode", "reston_resname", "reston_aa", "identical",
            ],
        )
        writer.writeheader()
        writer.writerows(mapping_rows)

    # --- Task 3 & 4 & 5 (per protomer): Superposition, distances, sensitivity control ---
    close_pairs_rows: list[dict[str, Any]] = []
    protomer_results: dict[str, Any] = {}
    core_ebov_sets: dict[str, set[int]] = {}

    cbp_ebov_resseqs = {int(k) for k in expected["known_ebov_to_reston_cbp_offset"].keys()}
    ebov_A_cbp_atoms = [a for a in ebov_A_atoms if a.resseq in cbp_ebov_resseqs]

    for ch in ("A", "B"):
        partner_ch = "B" if ch == "A" else "A"
        reston_ca_map = build_ca_map(reston_atoms[ch])

        mapped_ca_pairs: list[tuple[dict[str, Any], AtomRec, AtomRec]] = []
        for p in alignments[ch]["pairs"]:
            ek = (p["ebov_resseq"], p["ebov_icode"])
            rk = (p["reston_resseq"], p["reston_icode"])
            if ek in ebov_ca_map and rk in reston_ca_map:
                mapped_ca_pairs.append((p, ebov_ca_map[ek], reston_ca_map[rk]))

        # Pass 1: align on all mapped CA pairs
        sup1 = Superimposer()
        fixed1 = [SimpleAtomWrapper(r_ca.coord) for _, _, r_ca in mapped_ca_pairs]
        moving1 = [SimpleAtomWrapper(e_ca.coord) for _, e_ca, _ in mapped_ca_pairs]
        sup1.set_atoms(fixed1, moving1)
        rot1, tran1 = sup1.rotran
        initial_rmsd = float(sup1.rms)

        # Compute post-alignment CA distances and filter <= 2.5 A
        core_pairs = []
        dropped_residues = []
        for p, e_ca, r_ca in mapped_ca_pairs:
            moved = np.dot(e_ca.coord, rot1) + tran1
            d = float(np.linalg.norm(moved - r_ca.coord))
            if d > 2.5:
                dropped_residues.append({
                    "ebov": f"{p['ebov_resname']}{p['ebov_resseq']}",
                    "reston": f"{p['reston_resname']}{p['reston_resseq']}",
                    "ca_dist_after_pass1_A": round(d, 4),
                })
            else:
                core_pairs.append((p, e_ca, r_ca))

        # Pass 2: realign once on core set
        sup2 = Superimposer()
        fixed2 = [SimpleAtomWrapper(r_ca.coord) for _, _, r_ca in core_pairs]
        moving2 = [SimpleAtomWrapper(e_ca.coord) for _, e_ca, _ in core_pairs]
        sup2.set_atoms(fixed2, moving2)
        rot2, tran2 = sup2.rotran
        core_rmsd = float(sup2.rms)

        core_ebov_resseqs = sorted(p["ebov_resseq"] for p, _, _ in core_pairs)
        core_ebov_sets[ch] = set(core_ebov_resseqs)

        # Transform ligands and 4IBB protein into 3KS8 protomer frame
        lum_xf = apply_transform(lum_atoms, rot2, tran2)
        ga017_xf = apply_transform(ga017_atoms, rot2, tran2)
        ebov_A_xf = apply_transform(ebov_A_atoms, rot2, tran2)
        ebov_A_cbp_xf = apply_transform(ebov_A_cbp_atoms, rot2, tran2)

        # Write transformed ligand PDBs (Task 7)
        write_ligand_pdb(
            lum_xf,
            ROOT / f"step1_overlay_lumacaftor_on_3KS8_{ch}.pdb",
            f"Lumacaftor docked pose (4IBB Chain A frame) superposed onto 3KS8 Chain {ch} (core CA RMSD {core_rmsd:.3f} A)",
        )
        write_ligand_pdb(
            ga017_xf,
            ROOT / f"step1_overlay_GA017_on_3KS8_{ch}.pdb",
            f"GA017 crystal pose (4IBB Chain A 1DK) superposed onto 3KS8 Chain {ch} (core CA RMSD {core_rmsd:.3f} A)",
        )

        # Ligand vs dsRNA (E+F) and vs partner protomer
        lum_vs_rna = compute_contact_metrics(lum_xf, rna_atoms, "lumacaftor", "dsRNA_EF", ch, close_pairs_rows)
        lum_vs_partner = compute_contact_metrics(lum_xf, reston_atoms[partner_ch], "lumacaftor", f"partner_3KS8_{partner_ch}", ch, close_pairs_rows)

        ga017_vs_rna = compute_contact_metrics(ga017_xf, rna_atoms, "GA017", "dsRNA_EF", ch, close_pairs_rows)
        ga017_vs_partner = compute_contact_metrics(ga017_xf, reston_atoms[partner_ch], "GA017", f"partner_3KS8_{partner_ch}", ch, close_pairs_rows)

        # Task 5: Sensitivity control (4IBB protein & CBP residues vs dsRNA E+F)
        prot_vs_rna = compute_contact_metrics(ebov_A_xf, rna_atoms, "4IBB_ChainA", "dsRNA_EF", ch, None)
        cbp_vs_rna = compute_contact_metrics(ebov_A_cbp_xf, rna_atoms, "4IBB_ChainA_CBP_R305_K309_R312", "dsRNA_EF", ch, None)

        if prot_vs_rna["close_contact_pair_count_le_4A"] == 0:
            raise AssertionError(
                f"Sensitivity control FAILED on protomer {ch}: superposed 4IBB protein has 0 close contacts (<= 4.0 A) "
                f"with dsRNA E+F (min_dist={prot_vs_rna['min_dist_A']} A). Overlay or metrics are broken."
            )

        # Pre-fixed interpretation per ligand per protomer
        def interpret_dsrna(m: dict[str, Any]) -> str:
            if m["severe_overlap_count"] > 0:
                return "severe vdW overlap with dsRNA (direct dsRNA competition plausible)"
            return "consistent with FBP-side action (no severe vdW overlap with dsRNA)"

        protomer_results[ch] = {
            "partner_protomer": partner_ch,
            "sequence_alignment": {
                "aligner_params": alignments[ch]["aligner_params"],
                "alignment_score": alignments[ch]["alignment_score"],
                "ebov_modelled_range": [ebov_A_res[0][0], ebov_A_res[-1][0]],
                "ebov_modelled_count": len(ebov_A_res),
                "reston_modelled_range": [reston_res[ch][0][0], reston_res[ch][-1][0]],
                "reston_modelled_count": len(reston_res[ch]),
                "aligned_pairs_count": alignments[ch]["aligned_pairs_count"],
                "sequence_identity_over_aligned_pct": alignments[ch]["sequence_identity_over_aligned_pct"],
                "sequence_identity_over_shorter_pct": alignments[ch]["sequence_identity_over_shorter_pct"],
                "cbp_offset_sanity_check_passed": True,
            },
            "superposition": {
                "initial_ca_pairs": len(mapped_ca_pairs),
                "initial_rmsd_A": round(initial_rmsd, 4),
                "core_cutoff_A": 2.5,
                "core_ca_pairs": len(core_pairs),
                "core_rmsd_A": round(core_rmsd, 4),
                "dropped_residues": dropped_residues,
                "core_ebov_resseqs": core_ebov_resseqs,
            },
            "lumacaftor": {
                "vs_dsRNA_EF": lum_vs_rna,
                "vs_partner_protomer": lum_vs_partner,
                "interpretation": interpret_dsrna(lum_vs_rna),
            },
            "GA017": {
                "vs_dsRNA_EF": ga017_vs_rna,
                "vs_partner_protomer": ga017_vs_partner,
                "interpretation": interpret_dsrna(ga017_vs_rna),
            },
            "sensitivity_control_4IBB_protein_vs_dsRNA_EF": {
                "full_protein": {
                    "min_dist_A": prot_vs_rna["min_dist_A"],
                    "min_dist_pair": prot_vs_rna["min_dist_pair"],
                    "close_contact_pair_count_le_4A": prot_vs_rna["close_contact_pair_count_le_4A"],
                    "distinct_tgt_residues_le_4A": prot_vs_rna["distinct_tgt_residues_le_4A"],
                    "severe_overlap_count": prot_vs_rna["severe_overlap_count"],
                },
                "cbp_R305_K309_R312": {
                    "min_dist_A": cbp_vs_rna["min_dist_A"],
                    "min_dist_pair": cbp_vs_rna["min_dist_pair"],
                    "close_contact_pair_count_le_4A": cbp_vs_rna["close_contact_pair_count_le_4A"],
                    "distinct_tgt_residues_le_4A": cbp_vs_rna["distinct_tgt_residues_le_4A"],
                    "severe_overlap_count": cbp_vs_rna["severe_overlap_count"],
                },
                "passed": True,
            },
        }

    core_intersection_ebov = sorted(core_ebov_sets["A"] & core_ebov_sets["B"])

    # --- Task 5 (original 4IBB frame): Ligand centre to CBP side-chain centroids & GA017 vs 4IBB Chain B ---
    lum_center = np.mean([a.coord for a in lum_atoms], axis=0)
    ga017_center = np.mean([a.coord for a in ga017_atoms], axis=0)

    cbp_centroids: dict[str, np.ndarray] = {}
    for resnum in sorted(cbp_ebov_resseqs):
        sc_atoms = [a for a in ebov_A_atoms if a.resseq == resnum and a.name not in BACKBONE_ATOMS]
        if not sc_atoms:
            raise AssertionError(f"No side-chain heavy atoms found for 4IBB Chain A residue {resnum}")
        resname = sc_atoms[0].resname
        cbp_centroids[f"{resname}{resnum}"] = np.mean([a.coord for a in sc_atoms], axis=0)

    dist_to_cbp_4ibb_frame = {
        "lumacaftor_centre_to_cbp_sidechain_centroids_A": {
            k: round(float(np.linalg.norm(lum_center - c)), 4) for k, c in cbp_centroids.items()
        },
        "GA017_centre_to_cbp_sidechain_centroids_A": {
            k: round(float(np.linalg.norm(ga017_center - c)), 4) for k, c in cbp_centroids.items()
        },
    }

    ga017_vs_4ibb_B = compute_contact_metrics(
        ga017_atoms, ebov_B_atoms, "GA017", "4IBB_ChainB_asymmetric_unit", "4IBB_orig", close_pairs_rows
    )

    # --- Task 6: Pose-frame check in original 4IBB Chain A frame ---
    pocket_labels = expected["ebov_ga017_pocket_residues"]
    pocket_resseqs = [int("".join(ch for ch in lbl if ch.isdigit())) for lbl in pocket_labels]

    def count_pocket_contacts(lig_atoms: list[AtomRec]) -> tuple[int, list[str]]:
        lig_coords = np.array([a.coord for a in lig_atoms], dtype=float)
        hit_residues = []
        for lbl, rnum in zip(pocket_labels, pocket_resseqs):
            r_atoms = [a for a in ebov_A_atoms if a.resseq == rnum]
            if not r_atoms:
                raise AssertionError(f"Pocket residue {lbl} missing from 4IBB Chain A")
            r_coords = np.array([a.coord for a in r_atoms], dtype=float)
            d_min = float(np.min(np.linalg.norm(lig_coords[:, None, :] - r_coords[None, :, :], axis=-1)))
            if d_min <= 4.0:
                hit_residues.append(lbl)
        return len(hit_residues), hit_residues

    ga017_pocket_count, ga017_pocket_hits = count_pocket_contacts(ga017_atoms)
    lum_pocket_count, lum_pocket_hits = count_pocket_contacts(lum_atoms)
    min_required_lum_contacts = max(8, 0.5 * ga017_pocket_count)

    # Min heavy-atom distance from lumacaftor to 4IBB Chain A receptor
    lum_vs_rec = compute_contact_metrics(lum_atoms, ebov_A_atoms, "lumacaftor", "4IBB_ChainA_receptor", "4IBB_orig", None)
    ga017_vs_rec = compute_contact_metrics(ga017_atoms, ebov_A_atoms, "GA017", "4IBB_ChainA_receptor", "4IBB_orig", None)
    centre_dist_lum_ga017 = float(np.linalg.norm(lum_center - ga017_center))

    if lum_pocket_count < min_required_lum_contacts:
        raise AssertionError(
            f"Pose-frame check FAILED: lumacaftor pocket contact count {lum_pocket_count} < "
            f"max(8, 0.5 * {ga017_pocket_count}) = {min_required_lum_contacts}"
        )
    if lum_vs_rec["min_dist_A"] < 2.2:
        raise AssertionError(
            f"Pose-frame check FAILED: lumacaftor has heavy-atom distance {lum_vs_rec['min_dist_A']} A (< 2.2 A) "
            f"to 4IBB Chain A ({lum_vs_rec['min_dist_pair']})"
        )
    if centre_dist_lum_ga017 > 8.0:
        raise AssertionError(
            f"Pose-frame check FAILED: lumacaftor-to-GA017 centre distance {centre_dist_lum_ga017:.3f} A > 8.0 A "
            f"(pose not in 4IBB Chain A frame)"
        )

    # Write step1_close_pairs.csv
    with OUT_CLOSE_PAIRS_CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "protomer", "ligand_or_src", "target_group",
                "src_atom", "src_element", "tgt_atom", "tgt_element",
                "distance_A", "vdw_sum_A", "is_severe_overlap",
            ],
        )
        writer.writeheader()
        writer.writerows(close_pairs_rows)

    # Overall comparison note (lumacaftor vs GA017)
    lum_any_severe = any(protomer_results[ch]["lumacaftor"]["vs_dsRNA_EF"]["severe_overlap_count"] > 0 for ch in ("A", "B"))
    ga017_any_severe = any(protomer_results[ch]["GA017"]["vs_dsRNA_EF"]["severe_overlap_count"] > 0 for ch in ("A", "B"))
    behaves_like_ga017 = (lum_any_severe == ga017_any_severe)

    metrics = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "inputs_verified_against": "expected_inputs.json",
        "input_sha256": {
            "4IBB.pdb": expected["inputs"]["4IBB.pdb"]["sha256"],
            "3KS8.pdb": expected["inputs"]["3KS8.pdb"]["sha256"],
            "lumacaftor_pose": expected["inputs"]["lumacaftor_pose"]["sha256"],
        },
        "vdw_radii_table_A": VDW_RADII,
        "severe_overlap_rule": "distance < 0.75 * (vdw_r1 + vdw_r2)",
        "close_contact_cutoff_A": 4.0,
        "protomers": protomer_results,
        "core_ebov_resseqs_intersection_AB": {
            "count": len(core_intersection_ebov),
            "resseqs": core_intersection_ebov,
        },
        "original_4IBB_frame_geometry": {
            **dist_to_cbp_4ibb_frame,
            "GA017_vs_4IBB_ChainB_asymmetric_unit": {
                "min_dist_A": ga017_vs_4ibb_B["min_dist_A"],
                "min_dist_pair": ga017_vs_4ibb_B["min_dist_pair"],
                "close_contact_pair_count_le_4A": ga017_vs_4ibb_B["close_contact_pair_count_le_4A"],
                "distinct_tgt_residues_le_4A": ga017_vs_4ibb_B["distinct_tgt_residues_le_4A"],
                "note": "Checked against 4IBB Chain B in the asymmetric unit only; crystallographic symmetry mates were not checked.",
            },
        },
        "pose_frame_check": {
            "passed": True,
            "ga017_pocket_contact_count_of_16": ga017_pocket_count,
            "ga017_pocket_contacts": ga017_pocket_hits,
            "lumacaftor_pocket_contact_count_of_16": lum_pocket_count,
            "lumacaftor_pocket_contacts": lum_pocket_hits,
            "min_required_lumacaftor_contacts": min_required_lum_contacts,
            "lumacaftor_min_dist_to_4IBB_ChainA_A": lum_vs_rec["min_dist_A"],
            "lumacaftor_min_dist_pair_to_4IBB_ChainA": lum_vs_rec["min_dist_pair"],
            "ga017_min_dist_to_4IBB_ChainA_A": ga017_vs_rec["min_dist_A"],
            "lumacaftor_to_GA017_centre_dist_A": round(centre_dist_lum_ga017, 4),
            "thresholds": {
                "min_heavy_atom_dist_to_receptor_A": 2.2,
                "max_centre_dist_to_GA017_A": 8.0,
            },
        },
        "overall_step1_summary": {
            "lumacaftor_any_severe_dsRNA_overlap": lum_any_severe,
            "GA017_any_severe_dsRNA_overlap": ga017_any_severe,
            "lumacaftor_behaves_like_GA017": behaves_like_ga017,
            "verdict": (
                "Both lumacaftor and GA017 show no severe van der Waals overlap with dsRNA in either protomer A or B; "
                "both are consistent with FBP-side action (no direct steric collision with CBP-bound dsRNA)."
                if (not lum_any_severe and not ga017_any_severe)
                else "DIFFERENCE OR OVERLAP DETECTED — inspect per-protomer metrics."
            ),
        },
    }

    OUT_METRICS_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metrics, indent=2))
    print(f"\nWrote {OUT_METRICS_JSON}, {OUT_MAPPING_CSV}, {OUT_CLOSE_PAIRS_CSV}, and 4 transformed ligand PDBs.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
