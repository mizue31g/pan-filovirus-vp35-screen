#!/usr/bin/env python3
"""
Step 3 — Screen approved small molecules against EBOV/MARV/BDBV VP35.

- Library: ChEMBL approved drugs (max_phase = 4, small molecules;
  approved somewhere, not strictly FDA-only), fetched via the ChEMBL
  REST API. Salts stripped (largest fragment), neutralised where
  possible, one entry per parent compound (deduped by standardised
  parent SMILES, stereochemistry kept distinct).
  NOTE: this is neutral standardised form, NOT pH 7.4 protonation
  states as the original procedure sheet said. Kept neutral for
  comparability with the Step 2 controls, which were also prepared
  from neutral SMILES. State this plainly in the article.
- Explicit size filter: compounds with <5 or >80 heavy atoms are
  skipped and counted in step3_result.json (not silent).
- Stage 1: dock full library into all three receptors,
  Vina exhaustiveness 8, seed 42. Parallel across CPU cores.
  Results are appended to step3_output/stage1_scores.csv as they finish,
  so the run can be interrupted and resumed (finished compounds skipped).
- Stage 2: top 100 per receptor re-docked at exhaustiveness 32.
- Report: library size, percentile of known VP35 binders in the EBOV
  stage-1 distribution, and the consensus set (top 10% of the stage-1
  distribution in ALL THREE receptors; stage-2 scores reported
  alongside) -> step3_output/consensus.csv.
  Known binders are RE-DOCKED at exhaustiveness 8 (same as stage 1)
  from step2_output/lig_*.pdbqt for a like-for-like percentile;
  their Step 2 scores were at exhaustiveness 16. If those ligand
  files are missing, falls back to Step 2 scores with a warning.

Pre-registered criteria (fixed before the run):
- Known binders should rank in the top 25% against EBOV.
- Candidate = top 10% for all three receptors.

Run from the workspace root:
    export PATH="$PWD/.venv/bin:$PWD:$PATH"
    .venv/bin/python step3_screen.py
Stage 1 is ~2,000 compounds x 3 receptors; expect it to take a while.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import requests

STEP2 = Path("step2_output")
OUT = Path("step3_output")
OUT.mkdir(exist_ok=True)
LIGDIR = OUT / "ligands"
LIGDIR.mkdir(exist_ok=True)

BOX_CENTRE = (1.637, 21.039, 1.327)
BOX_SIZE = 22.0
SEED = 42
RECEPTORS = {name: str(STEP2 / f"receptor_{name}.pdbqt")
             for name in ("EBOV", "MARV", "BDBV")}

# Known VP35 binders: Step 2 ligand files and EBOV scores at
# exhaustiveness 16 (kcal/mol). Re-docked at exhaustiveness 8 in
# Step 3 for a like-for-like percentile vs the stage-1 distribution.
KNOWN_BINDERS = [
    ("4IBB_1DK", -6.526), ("4IBC_12G", -6.886), ("4IBD_1DL", -6.803),
    ("4IBE_11Y", -6.783), ("4IBF_1D5", -6.288), ("4IBG_1D6", -6.960),
    ("4IBI_1D8", -7.910), ("4IBJ_1D9", -7.202), ("4IBK_1DE", -7.461),
]


# ------------------------------------------------------------------ library
def fetch_library():
    cache = OUT / "library.json"
    if cache.exists():
        return json.loads(cache.read_text())
    print("[get ] ChEMBL approved small molecules ...")
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
           "?max_phase=4&molecule_type=Small%20molecule&limit=1000")
    compounds = []
    while url:
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        data = r.json()
        for m in data["molecules"]:
            smi = (m.get("molecule_structures") or {}).get(
                "canonical_smiles")
            if smi:
                compounds.append({
                    "chembl_id": m["molecule_chembl_id"],
                    "name": m.get("pref_name") or m["molecule_chembl_id"],
                    "smiles": smi,
                })
        nxt = data["page_meta"].get("next")
        url = ("https://www.ebi.ac.uk" + nxt) if nxt else None
        print(f"[info] fetched {len(compounds)} so far")
    # one entry per parent: dedupe by standardised SMILES later;
    # here dedupe by ChEMBL id
    seen, uniq = set(), []
    for c in compounds:
        if c["chembl_id"] not in seen:
            seen.add(c["chembl_id"])
            uniq.append(c)
    cache.write_text(json.dumps(uniq))
    print(f"[info] library size (raw): {len(uniq)}")
    return uniq


def parent_smiles(smiles):
    """Standardised parent: largest fragment, neutralised, canonical
    isomeric SMILES. None if unparseable. Used to keep one entry per
    parent compound (salt forms collapse; stereoisomers stay distinct)."""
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


def prepare_ligand(compound):
    """Standardise, embed (seeded), write PDBQT.
    Returns (path, None) or (None, skip_reason)."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    dest = LIGDIR / f"{compound['chembl_id']}.pdbqt"
    if dest.exists():
        return str(dest), None
    mol = Chem.MolFromSmiles(compound["smiles"])
    if mol is None:
        return None, "unparseable_smiles"
    # largest fragment (salt stripping), neutralise where possible
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    try:
        mol = rdMolStandardize.Uncharger().uncharge(mol)
    except Exception:
        pass
    if mol.GetNumHeavyAtoms() < 5:
        return None, "too_small_lt5_heavy"
    if mol.GetNumHeavyAtoms() > 80:
        return None, "too_large_gt80_heavy"
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None, "embed_failed"
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    except Exception:
        pass
    try:
        setups = MoleculePreparation().prepare(mol)
        pdbqt, ok, _ = PDBQTWriterLegacy.write_string(setups[0])
    except Exception:
        return None, "meeko_failed"
    if not ok:
        return None, "pdbqt_write_failed"
    dest.write_text(pdbqt)
    return str(dest), None


# ------------------------------------------------------------------ docking
def dock_one(args):
    chembl_id, ligand_pdbqt, receptor_name, exhaustiveness = args
    vina = shutil.which("vina") or "./vina"
    out = OUT / f"pose_{chembl_id}_{receptor_name}_{exhaustiveness}.pdbqt"
    cmd = [vina, "--receptor", RECEPTORS[receptor_name],
           "--ligand", ligand_pdbqt,
           "--center_x", str(BOX_CENTRE[0]),
           "--center_y", str(BOX_CENTRE[1]),
           "--center_z", str(BOX_CENTRE[2]),
           "--size_x", str(BOX_SIZE), "--size_y", str(BOX_SIZE),
           "--size_z", str(BOX_SIZE),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", "1", "--seed", str(SEED),
           "--cpu", "1",
           "--out", str(out)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    score = None
    if proc.returncode == 0:
        for line in proc.stdout.splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[0] == "1":
                try:
                    score = float(parts[1])
                    break
                except ValueError:
                    pass
    return chembl_id, receptor_name, score


def run_stage(tasks, csv_path, label):
    """Dock with checkpointing: skip rows already in csv_path."""
    done = {}
    if csv_path.exists():
        with open(csv_path) as f:
            for row in csv.DictReader(f):
                done[(row["chembl_id"], row["receptor"])] = \
                    float(row["score"]) if row["score"] else None
    todo = [t for t in tasks if (t[0], t[2]) not in done]
    print(f"[{label}] {len(done)} done, {len(todo)} to dock")
    new_file = not csv_path.exists()
    with open(csv_path, "a", newline="") as f:
        w = csv.writer(f)
        if new_file:
            w.writerow(["chembl_id", "receptor", "score"])
        workers = max(1, (os.cpu_count() or 4) - 1)
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futures = [ex.submit(dock_one, t) for t in todo]
            for i, fut in enumerate(as_completed(futures), 1):
                chembl_id, receptor, score = fut.result()
                done[(chembl_id, receptor)] = score
                w.writerow([chembl_id, receptor,
                            "" if score is None else score])
                f.flush()
                if i % 100 == 0:
                    print(f"[{label}] {i}/{len(todo)}")
    return done


# --------------------------------------------------------------------- main
def main():
    for name, path in RECEPTORS.items():
        if not Path(path).exists():
            sys.exit(f"Missing receptor file: {path} (run Step 2 first)")

    library = fetch_library()
    # One entry per parent compound: salt forms of the same parent
    # are separate ChEMBL IDs, so dedupe on standardised parent SMILES.
    seen_parents, parents, dup_parents = {}, [], []
    for c in library:
        ps = parent_smiles(c["smiles"])
        if ps is None:
            parents.append(c)  # prepare_ligand will log the skip
        elif ps in seen_parents:
            dup_parents.append({"chembl_id": c["chembl_id"],
                                "name": c["name"],
                                "kept": seen_parents[ps]})
        else:
            seen_parents[ps] = c["chembl_id"]
            parents.append(c)
    print(f"[info] {len(library)} fetched, {len(parents)} parents, "
          f"{len(dup_parents)} salt/duplicate forms dropped")

    prepared, skipped = {}, []
    for i, c in enumerate(parents, 1):
        path, reason = prepare_ligand(c)
        if path:
            prepared[c["chembl_id"]] = (c, path)
        else:
            skipped.append({"chembl_id": c["chembl_id"],
                            "name": c["name"], "reason": reason})
        if i % 500 == 0:
            print(f"[prep ] {i}/{len(parents)}")
    print(f"[info] library size: {len(library)} fetched, "
          f"{len(parents)} parents, {len(prepared)} prepared, "
          f"{len(skipped)} skipped")

    # Stage 1
    tasks = [(cid, path, rec, 8)
             for cid, (_, path) in prepared.items()
             for rec in RECEPTORS]
    stage1 = run_stage(tasks, OUT / "stage1_scores.csv", "stage1")

    # Distribution = prepared parent compounds ONLY. The checkpoint CSV
    # can hold rows from an earlier version of this script (e.g. salt
    # forms docked before parent dedupe was added); those rows must not
    # enter the percentiles or the top-10% thresholds.
    scores = {rec: {} for rec in RECEPTORS}
    excluded_checkpoint_rows = 0
    for (cid, rec), score in stage1.items():
        if cid not in prepared:
            excluded_checkpoint_rows += 1
        elif score is not None:
            scores[rec][cid] = score
    if excluded_checkpoint_rows:
        print(f"[info] excluded {excluded_checkpoint_rows} checkpoint "
              f"rows not in the prepared parent library "
              f"(distribution n per receptor: "
              f"{ {rec: len(scores[rec]) for rec in RECEPTORS} })")

    # Known-binder percentile in EBOV distribution. Re-dock the nine
    # co-crystal ligands at exhaustiveness 8 (stage-1 conditions);
    # Step 2 scores were exhaustiveness 16, not like-for-like.
    binder_scores, binder_source = [], "redocked_exhaustiveness_8"
    for name, step2_score in KNOWN_BINDERS:
        lig = STEP2 / f"lig_{name}.pdbqt"
        if lig.exists():
            _, _, s = dock_one((name, str(lig), "EBOV", 8))
        else:
            s = None
        if s is None:
            print(f"[warn] {name}: no Step 2 ligand file or re-dock "
                  f"failed; using Step 2 exhaustiveness-16 score")
            s = step2_score
            binder_source = "mixed_step2_exhaustiveness_16_fallback"
        binder_scores.append(s)
    print(f"[check] known binder EBOV scores ({binder_source}): "
          f"{binder_scores}")
    ebov_sorted = sorted(scores["EBOV"].values())
    n = len(ebov_sorted)
    percentiles = []
    for s in binder_scores:
        rank = sum(1 for v in ebov_sorted if v <= s)
        percentiles.append(round(100 * rank / n, 1))
    print(f"[check] known binders' EBOV percentiles "
          f"(top X%): {percentiles}")
    print(f"[check] criterion top 25%: "
          f"{'PASS' if max(percentiles) <= 25 else 'FAIL'}")

    # Stage 2: top 100 per receptor at exhaustiveness 32
    top = set()
    for rec in RECEPTORS:
        best = sorted(scores[rec].items(), key=lambda kv: kv[1])[:100]
        top.update(cid for cid, _ in best)
    tasks2 = [(cid, prepared[cid][1], rec, 32)
              for cid in top for rec in RECEPTORS]
    stage2 = run_stage(tasks2, OUT / "stage2_scores.csv", "stage2")

    # Consensus: top 10% in all three (stage-1 distribution),
    # scores reported from stage 2 where available
    thresholds = {}
    for rec in RECEPTORS:
        vals = sorted(scores[rec].values())
        thresholds[rec] = vals[int(0.10 * len(vals))]
    print(f"[info] top-10% thresholds: {thresholds}")

    consensus = []
    for cid in prepared:
        if all(cid in scores[rec]
               and scores[rec][cid] <= thresholds[rec]
               for rec in RECEPTORS):
            row = {"chembl_id": cid,
                   "name": prepared[cid][0]["name"]}
            for rec in RECEPTORS:
                row[f"{rec}_stage1"] = scores[rec][cid]
                row[f"{rec}_stage2"] = stage2.get((cid, rec))
            consensus.append(row)
    consensus.sort(key=lambda r: sum(r[f"{rec}_stage1"]
                                     for rec in RECEPTORS))
    with open(OUT / "consensus.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(consensus[0].keys())
                           if consensus else ["chembl_id"])
        w.writeheader()
        w.writerows(consensus)

    result = {
        "library_fetched": len(library),
        "library_parents": len(parents),
        "duplicate_parent_forms_dropped": dup_parents,
        "library_prepared": len(prepared),
        "prepared_ids": sorted(prepared),
        "distribution_n": {rec: len(scores[rec]) for rec in RECEPTORS},
        "excluded_checkpoint_rows": excluded_checkpoint_rows,
        "skipped": skipped,
        "known_binder_ebov_scores": binder_scores,
        "known_binder_score_source": binder_source,
        "known_binder_ebov_percentiles": percentiles,
        "top10_thresholds": thresholds,
        "consensus_count": len(consensus),
        "consensus": consensus,
    }
    (OUT / "step3_result.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False))
    print("\n=== Step 3 done ===")
    print(f"Library {len(prepared)} compounds; "
          f"consensus set {len(consensus)} compounds")
    print("Files: step3_output/consensus.csv, "
          "step3_output/step3_result.json")


if __name__ == "__main__":
    main()
