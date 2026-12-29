#!/usr/bin/env python3
"""
Step 4 triage — rank the Step 3 consensus set for pose inspection.

This does NOT change the pre-registered candidate definition
(top 10% in all three receptors). It only fixes, before the Step 3
results are seen, the order in which consensus compounds are
inspected and shortlisted (at most 10), so the shortlist is not
chosen by looking at the results first.

Ranking fixed by the user on 2026-12-14, before Step 3 results
were read:
1. Worst percentile across EBOV/MARV/BDBV, ascending.
   A pan-filovirus candidate is only as strong as its weakest
   receptor, so the worst rank comes before any average.
2. Mean ligand efficiency, descending, as tie-break and as a
   size-bias check: mean(-score) / heavy atoms.
   Raw Vina scores favour large molecules; ligand efficiency
   shows whether a strong score is just a big molecule.
   It is reported for every compound, not used as a cut-off.
3. Mean stage-1 score, ascending, as final tie-break.

MW and heavy-atom count are reported, never used to exclude.
Stage-2 (exhaustiveness 32) scores are carried through where
available but do not change the ranking, because not every
consensus compound has a stage-2 score for every receptor
(stage 2 re-docked only the top 100 per receptor).

Run from the workspace root after Step 3:
    .venv/bin/python step4_triage.py
Reads step3_output/stage1_scores.csv, step3_output/consensus.csv
and step3_output/library.json.
Writes step3_output/consensus_ranked.csv (all consensus compounds)
and prints the top 10 inspection list.
"""

import csv
import json
from pathlib import Path

OUT = Path("step3_output")
RECEPTORS = ("EBOV", "MARV", "BDBV")


def parent_smiles(smiles):
    """Same standardisation as step3_screen.py: largest fragment,
    neutralised, canonical isomeric SMILES."""
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    try:
        mol = rdMolStandardize.Uncharger().uncharge(mol)
    except Exception:
        pass
    return Chem.MolToSmiles(mol)


def heavy_atoms_and_mw(smiles):
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return mol.GetNumHeavyAtoms(), round(Descriptors.MolWt(mol), 1)


def main():
    library_list = json.loads((OUT / "library.json").read_text())
    library = {c["chembl_id"]: c for c in library_list}

    # Percentile distribution = prepared parent compounds only, exactly
    # as in step3_screen.py. The checkpoint CSV can hold rows from an
    # earlier script version (salt forms docked before parent dedupe);
    # counting them would shift every percentile. Prefer the prepared
    # ID list step3 now records; fall back to re-deriving the parent
    # set from library.json (first entry per parent, as step3 does).
    allowed = None
    result_path = OUT / "step3_result.json"
    if result_path.exists():
        result = json.loads(result_path.read_text())
        if result.get("prepared_ids"):
            allowed = set(result["prepared_ids"])
    if allowed is None:
        allowed, seen_parents = set(), set()
        for c in library_list:
            ps = parent_smiles(c["smiles"])
            if ps is None:
                allowed.add(c["chembl_id"])
            elif ps not in seen_parents:
                seen_parents.add(ps)
                allowed.add(c["chembl_id"])
        print("[info] step3_result.json has no prepared_ids; "
              "distribution filtered to parent compounds re-derived "
              "from library.json")

    stage1 = {rec: {} for rec in RECEPTORS}
    excluded = 0
    with open(OUT / "stage1_scores.csv") as f:
        for row in csv.DictReader(f):
            if row["chembl_id"] not in allowed:
                excluded += 1
            elif row["score"]:
                stage1[row["receptor"]][row["chembl_id"]] = float(row["score"])
    if excluded:
        print(f"[info] excluded {excluded} checkpoint rows not in the "
              f"prepared parent library (distribution n per receptor: "
              f"{ {rec: len(stage1[rec]) for rec in RECEPTORS} })")

    # Percentile of every compound in each receptor distribution:
    # top X% means X% of the library scored this well or better.
    sorted_scores = {rec: sorted(stage1[rec].values()) for rec in RECEPTORS}

    def percentile(rec, score):
        vals = sorted_scores[rec]
        rank = sum(1 for v in vals if v <= score)
        return round(100 * rank / len(vals), 2)

    with open(OUT / "consensus.csv") as f:
        consensus = list(csv.DictReader(f))

    rows = []
    for row in consensus:
        cid = row["chembl_id"]
        scores = {rec: float(row[f"{rec}_stage1"]) for rec in RECEPTORS}
        pcts = {rec: percentile(rec, scores[rec]) for rec in RECEPTORS}
        mean_score = sum(scores.values()) / 3
        heavy, mw = (None, None)
        if cid in library:
            heavy, mw = heavy_atoms_and_mw(library[cid]["smiles"])
        ligand_efficiency = (round(-mean_score / heavy, 3)
                             if heavy else None)
        rows.append({
            "chembl_id": cid,
            "name": row["name"],
            "worst_percentile": max(pcts.values()),
            "EBOV_percentile": pcts["EBOV"],
            "MARV_percentile": pcts["MARV"],
            "BDBV_percentile": pcts["BDBV"],
            "mean_stage1_score": round(mean_score, 3),
            "ligand_efficiency": ligand_efficiency,
            "heavy_atoms": heavy,
            "mw": mw,
            **{f"{rec}_stage1": scores[rec] for rec in RECEPTORS},
            **{f"{rec}_stage2": row.get(f"{rec}_stage2", "")
               for rec in RECEPTORS},
        })

    rows.sort(key=lambda r: (
        r["worst_percentile"],
        -(r["ligand_efficiency"] or 0),
        r["mean_stage1_score"],
    ))
    for i, r in enumerate(rows, 1):
        r["triage_rank"] = i

    fieldnames = (["triage_rank"] +
                  [k for k in rows[0] if k != "triage_rank"]
                  if rows else ["triage_rank"])
    with open(OUT / "consensus_ranked.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    print(f"Consensus compounds ranked: {len(rows)}")
    print("Top 10 for pose inspection "
          "(worst percentile, then ligand efficiency):")
    for r in rows[:10]:
        print(f"  {r['triage_rank']:>2}. {r['name']} ({r['chembl_id']}) "
              f"worst top {r['worst_percentile']}% "
              f"mean {r['mean_stage1_score']} kcal/mol "
              f"LE {r['ligand_efficiency']} "
              f"heavy {r['heavy_atoms']} MW {r['mw']}")
    print("Full table: step3_output/consensus_ranked.csv")


if __name__ == "__main__":
    main()
