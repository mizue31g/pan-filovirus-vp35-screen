#!/usr/bin/env python3
"""Step 5 — Add Sudan ebolavirus (SUDV) VP35 as a fourth receptor.

Criteria fixed 2026-12-17, before any SUDV results:
  candidate = top 10% in ALL FOUR receptors (EBOV/MARV/BDBV/SUDV)
  ranking   = smallest worst percentile across the four, then
              ligand efficiency, then mean score (as fixed 2026-12-14)
  LE / MW reported only, never exclusion criteria.

SUDV VP35 has no experimental IID structure. Receptor is the
AlphaFold model AF-Q5XX07 (Sudan ebolavirus VP35, UniProt Q5XX07),
superposed onto EBOV 4IBB chain A exactly as BDBV was in Step 2.
Pocket pLDDT is reported the same way as for BDBV.

Work:
  1. Download AF-Q5XX07, align + superpose, prepare receptor.
  2. Dock the 17 Step-2 controls (exhaustiveness 16, seed 42).
  3. Dock the full prepared library (step3_output/ligands/*.pdbqt,
     exhaustiveness 8, seed 42, same 22 A box). Checkpointed to
     step3_output/sudan_scores.csv; interrupted runs resume.
  4. Four-receptor consensus + ranking from stage1_scores.csv
     (EBOV/MARV/BDBV) and sudan_scores.csv.
Writes step3_output/sudan_result.json and consensus4.csv.

Fixed version 2026-12-17 evening (pre-run audit): distributions are
limited to the prepared parent compounds recorded in
step3_result.json (prepared_ids), exactly as step3/step4 do, so any
old checkpoint rows cannot re-enter the percentiles. Ranking applies
the full fixed rule (worst percentile, then ligand efficiency, then
mean score) and reports name / LE / heavy atoms / MW. The result
JSON carries a version marker. Checkpoint files are unchanged, so
re-running this version after the original finishes reuses every
docking already done; only the 17 controls and the analysis repeat.

Run from the workspace root:
    export PATH="$PWD/.venv/bin:$PWD:$PATH"
    caffeinate -i .venv/bin/python step5_sudan.py
Expect roughly one third of the Step 3 stage-1 time.
"""
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import requests

sys.path.insert(0, ".")
from step2_controls import (BOX_CENTRE, BOX_SIZE, ca_trace, parse_atoms,
                            prepare_receptor, superpose, write_pdb)

STEP1 = Path("step1_output")
STEP2 = Path("step2_output")
OUT = Path("step3_output")
SEED = 42
POCKET_EBOV = [241, 251, 221, 244, 302, 294, 248, 297, 295, 245,
               328, 293, 222, 247, 304, 303]


def dock_one(args):
    chembl_id, ligand, receptor, exhaustiveness, out_name = args
    cmd = ["./vina", "--receptor", receptor, "--ligand", ligand,
           "--center_x", f"{BOX_CENTRE[0]:.3f}",
           "--center_y", f"{BOX_CENTRE[1]:.3f}",
           "--center_z", f"{BOX_CENTRE[2]:.3f}",
           "--size_x", str(BOX_SIZE), "--size_y", str(BOX_SIZE),
           "--size_z", str(BOX_SIZE),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", "1", "--seed", str(SEED),
           "--out", out_name]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        return chembl_id, None
    for line in proc.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            try:
                return chembl_id, float(parts[1])
            except ValueError:
                pass
    return chembl_id, None


def main():
    # --- receptor -----------------------------------------------------
    api = requests.get(
        "https://alphafold.ebi.ac.uk/api/prediction/Q5XX07",
        timeout=60).json()
    entry = api[0]
    print(f"[info] {entry.get('uniprotDescription')} / "
          f"{entry.get('organismScientificName')}")
    pdb_path = STEP1 / "AF-Q5XX07-F1.pdb"
    if not pdb_path.exists():
        r = requests.get(entry["pdbUrl"], timeout=60)
        r.raise_for_status()
        pdb_path.write_bytes(r.content)

    ebov_atoms = [a for a in parse_atoms(STEP1 / "4IBB.pdb")
                  if a["record"] == "ATOM" and a["chain"] == "A"
                  and a["altloc"] in ("", "A")]
    sudv_atoms = [a for a in parse_atoms(pdb_path)
                  if a["record"] == "ATOM" and a["altloc"] in ("", "A")]
    fitted, rmsd, n_pairs, corr = superpose(
        sudv_atoms, ca_trace(sudv_atoms), ca_trace(ebov_atoms))
    print(f"[align] SUDV -> EBOV RMSD {rmsd:.2f} A over {n_pairs} CA")

    # pocket pLDDT (B-factor column of the AlphaFold model)
    plddt = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            plddt[int(line[22:26])] = float(line[60:66])
    pocket = []
    for ebov_res in POCKET_EBOV:
        if ebov_res in corr:
            resseq, resname = corr[ebov_res]
            pocket.append({"ebov": ebov_res, "sudv": f"{resname}{resseq}",
                           "plddt": plddt.get(resseq)})
    vals = [p["plddt"] for p in pocket if p["plddt"] is not None]
    print(f"[plddt] pocket mean {np.mean(vals):.1f} min {min(vals):.1f}")

    receptor_pdb = STEP2 / "receptor_SUDV.pdb"
    write_pdb(fitted, receptor_pdb)
    receptor = str(prepare_receptor(receptor_pdb))
    print(f"[prep ] receptor SUDV: {receptor}")

    # --- controls -----------------------------------------------------
    controls = {}
    for lig in sorted(STEP2.glob("lig_*.pdbqt")):
        name = lig.stem[4:]
        _, score = dock_one((name, str(lig), receptor, 16,
                             str(STEP2 / f"dock_{name}_SUDV.pdbqt")))
        controls[name] = score
        print(f"[ctrl] {name}: {score}")

    # Prepared parent compounds only, as recorded by fixed step3.
    allowed = None
    result_path = OUT / "step3_result.json"
    if result_path.exists():
        prev = json.loads(result_path.read_text())
        if prev.get("prepared_ids"):
            allowed = set(prev["prepared_ids"])
    if allowed is None:
        raise SystemExit(
            "step3_result.json has no prepared_ids; run the fixed "
            "step3_screen.py first so the distribution is defined")

    # --- full library -------------------------------------------------
    ligands = [lig for lig in sorted((OUT / "ligands").glob("*.pdbqt"))
               if lig.stem in allowed]
    ckpt = OUT / "sudan_scores.csv"
    done = {}
    if ckpt.exists():
        with open(ckpt) as f:
            for row in csv.DictReader(f):
                if row["score"]:
                    done[row["chembl_id"]] = float(row["score"])
    todo = [lig for lig in ligands if lig.stem not in done]
    print(f"[stage] library {len(ligands)}, done {len(done)}, "
          f"todo {len(todo)}")
    mode = "a" if ckpt.exists() else "w"
    with open(ckpt, mode, newline="") as f:
        w = csv.writer(f)
        if mode == "w":
            w.writerow(["chembl_id", "score"])
        jobs = [(lig.stem, str(lig), receptor, 8,
                 str(OUT / f"pose_{lig.stem}_SUDV_8.pdbqt"))
                for lig in todo]
        with ProcessPoolExecutor(
                max_workers=os.cpu_count()) as pool:
            futs = [pool.submit(dock_one, j) for j in jobs]
            for i, fut in enumerate(as_completed(futs), 1):
                cid, score = fut.result()
                if score is not None:
                    done[cid] = score
                    w.writerow([cid, score])
                    f.flush()
                if i % 100 == 0:
                    print(f"[stage] {i}/{len(todo)}")

    # --- four-receptor consensus --------------------------------------
    scores = {}
    excluded = 0
    with open(OUT / "stage1_scores.csv") as f:
        for row in csv.DictReader(f):
            if row["chembl_id"] not in allowed:
                excluded += 1
            elif row["score"]:
                scores.setdefault(row["chembl_id"], {})[
                    row["receptor"]] = float(row["score"])
    for cid, score in done.items():
        if cid in allowed:
            scores.setdefault(cid, {})["SUDV"] = score
    if excluded:
        print(f"[info] excluded {excluded} checkpoint rows not in "
              f"the prepared parent library")
    receptors = ["EBOV", "MARV", "BDBV", "SUDV"]
    dist = {r: sorted(v[r] for v in scores.values() if r in v)
            for r in receptors}
    threshold = {r: dist[r][int(0.10 * len(dist[r]))] for r in receptors}
    print(f"[info] distribution n: "
          f"{ {r: len(dist[r]) for r in receptors} }")
    print(f"[info] top-10% thresholds: {threshold}")

    def percentile(rec, score):
        arr = dist[rec]
        return 100.0 * sum(1 for x in arr if x <= score) / len(arr)

    library = {c["chembl_id"]: c for c in
               json.loads((OUT / "library.json").read_text())}

    def heavy_and_mw(smiles):
        from rdkit import Chem
        from rdkit.Chem import Descriptors
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None, None
        frags = Chem.GetMolFrags(mol, asMols=True)
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
        return mol.GetNumHeavyAtoms(), round(Descriptors.MolWt(mol), 1)

    consensus = []
    for cid, v in scores.items():
        if all(r in v and v[r] <= threshold[r] for r in receptors):
            pcts = {r: round(percentile(r, v[r]), 2) for r in receptors}
            mean_score = sum(v[r] for r in receptors) / 4
            heavy, mw = (heavy_and_mw(library[cid]["smiles"])
                         if cid in library else (None, None))
            consensus.append({
                "chembl_id": cid,
                "name": library.get(cid, {}).get("name", ""),
                **{r: v[r] for r in receptors},
                "worst_percentile": max(pcts.values()),
                **{f"{r}_pct": pcts[r] for r in receptors},
                "mean_score": round(mean_score, 3),
                "ligand_efficiency": (round(-mean_score / heavy, 3)
                                      if heavy else None),
                "heavy_atoms": heavy, "mw": mw})
    # Full fixed ranking: worst percentile, then LE, then mean score.
    consensus.sort(key=lambda c: (c["worst_percentile"],
                                  -(c["ligand_efficiency"] or 0),
                                  c["mean_score"]))
    for i, c in enumerate(consensus, 1):
        c["rank"] = i
    with open(OUT / "consensus4.csv", "w", newline="") as f:
        if consensus:
            w = csv.DictWriter(f, fieldnames=list(consensus[0]))
            w.writeheader()
            w.writerows(consensus)
    result = {"version": "step5_fixed_2026-12-17",
              "excluded_checkpoint_rows": excluded,
              "align_rmsd_A": round(rmsd, 2), "aligned_pairs": n_pairs,
              "pocket_plddt_mean": round(float(np.mean(vals)), 1),
              "pocket_plddt_min": min(vals), "pocket": pocket,
              "controls_sudv": controls,
              "distribution_n": {r: len(dist[r]) for r in receptors},
              "top10_thresholds": threshold,
              "consensus4_count": len(consensus),
              "consensus4": consensus}
    (OUT / "sudan_result.json").write_text(json.dumps(result, indent=2))
    print(f"=== Step 5 done === consensus (4 receptors): "
          f"{len(consensus)}")
    for c in consensus[:10]:
        print(f"  {c['rank']:>2}. {c['name']} ({c['chembl_id']}) "
              f"worst {c['worst_percentile']:.2f}% "
              f"mean {c['mean_score']} LE {c['ligand_efficiency']} "
              f"heavy {c['heavy_atoms']} MW {c['mw']}")
    print("Files: step3_output/consensus4.csv, "
          "step3_output/sudan_result.json")


if __name__ == "__main__":
    main()
