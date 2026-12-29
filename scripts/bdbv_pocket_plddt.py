#!/usr/bin/env python3
"""
BDBV VP35 AlphaFold model: pLDDT of the IID and of the pocket residues.

Why: the whole-model mean pLDDT (71.9 over 341 residues, Step 1) mixes
the N-terminal oligomerisation region with the C-terminal IID that this
screen actually uses. This script reports pLDDT for
  (1) the whole model            (sanity check against Step 1: 71.9)
  (2) the part aligned to EBOV VP35 IID (PDB 4IBB chain A) -- the IID
      portion used as the BDBV receptor in Steps 2-3
  (3) the 16 BDBV residues corresponding to the EBOV GA017 pocket
      residues from Step 1 (within 5 A of the crystal ligand)
  (4) the rest of the model (not aligned to the IID), for contrast

Method is identical to step2_controls.py: CA traces, global pairwise
alignment with Bio.Align PairwiseAligner(scoring="blastp"), residue
correspondence from the aligned blocks. pLDDT is read from the B-factor
column of the CA atoms in the AlphaFold PDB file.

Inputs (already on disk from Steps 1-2, nothing is downloaded):
    step1_output/4IBB.pdb
    step1_output/AF-B8XCM8-F1.pdb
Output:
    bdbv_plddt.json in the current directory, plus a printed summary.

Run from the workspace root (where step1_output/ lives):
    .venv/bin/python bdbv_pocket_plddt.py
Takes a few seconds. It does not touch the Step 3 run.
"""

import json
import statistics
import sys
from pathlib import Path

# --- preflight: report every missing dependency in one message -----------
_missing = []
try:
    from Bio import Align
    from Bio.Data.IUPACData import protein_letters_3to1
except ImportError:
    _missing.append("biopython (Bio) -- already in the .venv used for "
                    "Steps 1-3; run with .venv/bin/python")
if _missing:
    sys.exit("Missing dependencies:\n  - " + "\n  - ".join(_missing))

STEP1 = Path("step1_output")
EBOV_PDB = STEP1 / "4IBB.pdb"
BDBV_PDB = STEP1 / "AF-B8XCM8-F1.pdb"
OUT_JSON = Path("bdbv_plddt.json")

# EBOV pocket residues within 5 A of GA017 (Step 1 record, 2026-12-14).
# Same list as step2_controls.py.
POCKET_EBOV = [241, 251, 221, 244, 302, 294, 248, 297,
               295, 245, 328, 293, 222, 247, 304, 303]


def ca_trace(path, chain=None):
    """Ordered [(resseq, resname, bfactor)] for CA atoms, altloc blank/A.

    chain=None keeps every chain (AlphaFold model); pass "A" for 4IBB.
    First occurrence wins for a repeated resseq (altloc duplicates).
    """
    if not path.exists():
        sys.exit("Input not found: {} (run from the workspace root, "
                 "where step1_output/ lives)".format(path))
    seen, out = set(), []
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        if line[12:16].strip() != "CA":
            continue
        if line[16:17].strip() not in ("", "A"):
            continue
        if chain is not None and line[21:22].strip() != chain:
            continue
        resseq = int(line[22:26])
        if resseq in seen:
            continue
        seen.add(resseq)
        out.append((resseq, line[17:20].strip(), float(line[60:66])))
    if not out:
        sys.exit("No CA atoms found in {}".format(path))
    return out


def sequence_of(trace):
    return "".join(protein_letters_3to1.get(r.capitalize(), "X")
                   for _, r, _ in trace)


def summarise(values):
    n = len(values)
    return {
        "n": n,
        "mean": round(statistics.fmean(values), 1),
        "median": round(statistics.median(values), 1),
        "min": round(min(values), 1),
        "max": round(max(values), 1),
        "frac_ge_90": round(sum(1 for v in values if v >= 90) / n, 3),
        "frac_70_to_90": round(
            sum(1 for v in values if 70 <= v < 90) / n, 3),
        "frac_50_to_70": round(
            sum(1 for v in values if 50 <= v < 70) / n, 3),
        "frac_lt_50": round(sum(1 for v in values if v < 50) / n, 3),
    }


def main():
    ebov = ca_trace(EBOV_PDB, chain="A")
    bdbv = ca_trace(BDBV_PDB)  # AlphaFold model: single chain

    # Same alignment as step2_controls.py superpose().
    aligner = Align.PairwiseAligner(scoring="blastp")
    aligner.mode = "global"
    aln = aligner.align(sequence_of(ebov), sequence_of(bdbv))[0]
    ebov_idx, bdbv_idx = [], []
    for (e0, e1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        ebov_idx.extend(range(e0, e1))
        bdbv_idx.extend(range(b0, b1))
    # EBOV resseq -> (BDBV resseq, resname, pLDDT)
    correspondence = {ebov[i][0]: bdbv[j]
                      for i, j in zip(ebov_idx, bdbv_idx)}
    aligned_bdbv_resseq = set(bdbv[j][0] for j in bdbv_idx)

    whole = [bf for _, _, bf in bdbv]
    iid = [bf for resseq, _, bf in bdbv
           if resseq in aligned_bdbv_resseq]
    rest = [bf for resseq, _, bf in bdbv
            if resseq not in aligned_bdbv_resseq]

    pocket_rows = []
    for resseq in POCKET_EBOV:
        ebov_res = next((r for n, r, _ in ebov if n == resseq), "?")
        if resseq in correspondence:
            b_resseq, b_res, b_plddt = correspondence[resseq]
            pocket_rows.append({
                "ebov": "{}{}".format(ebov_res, resseq),
                "bdbv": "{}{}".format(b_res, b_resseq),
                "plddt": round(b_plddt, 1),
            })
        else:
            pocket_rows.append({
                "ebov": "{}{}".format(ebov_res, resseq),
                "bdbv": None,
                "plddt": None,
            })
    pocket_values = [r["plddt"] for r in pocket_rows
                     if r["plddt"] is not None]

    result = {
        "model": "AF-B8XCM8-F1 (Bundibugyo ebolavirus VP35)",
        "method": ("CA B-factor = pLDDT; IID = BDBV residues aligned to "
                   "EBOV 4IBB chain A by Bio.Align blastp global "
                   "alignment, same as step2_controls.py; pocket = "
                   "BDBV equivalents of the 16 EBOV residues within "
                   "5 A of GA017 (Step 1)"),
        "aligned_pairs": len(ebov_idx),
        "whole_model": summarise(whole),
        "iid_aligned_to_ebov": summarise(iid),
        "rest_not_aligned": summarise(rest) if rest else None,
        "pocket_residues": pocket_rows,
        "pocket_summary": summarise(pocket_values)
        if pocket_values else None,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2, ensure_ascii=False))

    def show(label, s):
        print("{:<28s} n={:<4d} mean={:5.1f}  median={:5.1f}  "
              "min={:5.1f}  >=90: {:.0%}  70-90: {:.0%}  "
              "50-70: {:.0%}  <50: {:.0%}".format(
                  label, s["n"], s["mean"], s["median"], s["min"],
                  s["frac_ge_90"], s["frac_70_to_90"],
                  s["frac_50_to_70"], s["frac_lt_50"]))

    print("=== BDBV VP35 (AF-B8XCM8) pLDDT ===")
    show("whole model", result["whole_model"])
    print("  (Step 1 record: mean 71.9 over 341 residues -- "
          "whole-model line should match)")
    show("IID (aligned to EBOV)", result["iid_aligned_to_ebov"])
    if result["rest_not_aligned"]:
        show("rest (not aligned)", result["rest_not_aligned"])
    print("\nPocket residues (EBOV -> BDBV, pLDDT):")
    for r in pocket_rows:
        if r["bdbv"] is None:
            print("  {:<8s} -> (no aligned BDBV residue)".format(r["ebov"]))
        else:
            print("  {:<8s} -> {:<8s} {:5.1f}".format(
                r["ebov"], r["bdbv"], r["plddt"]))
    if result["pocket_summary"]:
        print()
        show("pocket (16 residues)", result["pocket_summary"])
    print("\nAligned CA pairs: {} (Step 2 record: 123 -- "
          "should match)".format(len(ebov_idx)))
    print("Wrote {}".format(OUT_JSON))


if __name__ == "__main__":
    main()
