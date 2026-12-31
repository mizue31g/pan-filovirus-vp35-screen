import csv
import json
import shutil
import statistics
import subprocess
import time
import urllib.request
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from meeko import MoleculePreparation, PDBQTWriterLegacy

BASE_DIR = Path.cwd()
OUT_DIR = BASE_DIR / "step7_output"
LIG_DIR = OUT_DIR / "ligands_matched_200"
POSE_DIR = OUT_DIR / "poses_matched_5seed"
SMILES_CACHE_PATH = OUT_DIR / "smiles_cache.json"

SPECIES = ["EBOV", "MARV", "BDBV", "SUDV"]
BOX_CENTER = (1.637, 21.039, 1.327)
BOX_SIZE = 22
THRESHOLDS = {"EBOV": -7.249, "MARV": -7.016, "BDBV": -6.735, "SUDV": -6.813}
SEEDS = [42, 101, 202, 303, 404]
MAX_ITERS = 200
EXH = 8

REAL_GA017_SMILES = "Cc1cc(C)c(cc1C)[C@H]2N(C(=O)C(=C2C(=O)c3sccc3)O)c4ccc(CC(O)=O)cc4"

PH74_REACTIONS = [
    AllChem.ReactionFromSmarts("[CX3:1](=[OX1:2])[OX2H1:3]>>[CX3:1](=[OX1:2])[O-:3]"),
    AllChem.ReactionFromSmarts("[SX4:1](=[OX1:2])(=[OX1:3])[OX2H1:4]>>[SX4:1](=[OX1:2])(=[OX1:3])[O-:4]"),
    AllChem.ReactionFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N=*);!$([N;a]):1]>>[N+:1]"),
]


def fetch_smiles_from_chembl(chembl_id: str) -> str:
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


def standardize_neutral_parent(smiles: str) -> str:
    """Strip salts (keep largest fragment) and uncharge, matching step3_screen.py."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    mol = rdMolStandardize.Uncharger().uncharge(mol)
    assert len(Chem.GetMolFrags(mol)) == 1, f"Still >1 fragment after salt stripping: {smiles}"
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def protonate_smiles_ph74(smiles: str):
    curr = Chem.MolFromSmiles(smiles)
    if curr is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    for rxn in PH74_REACTIONS:
        for _ in range(10):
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


def smiles_to_pdbqt_matched(smiles: str, out_path: Path, seed: int = 42, max_iters: int = MAX_ITERS):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    assert len(Chem.GetMolFrags(mol)) == 1, f"Molecule has multiple fragments: {smiles}"
    ha = mol.GetNumHeavyAtoms()
    q = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol_h, params) != 0:
        if AllChem.EmbedMolecule(mol_h, randomSeed=seed) != 0:
            raise RuntimeError(f"3D embedding failed: {smiles}")
    AllChem.MMFFOptimizeMolecule(mol_h, maxIters=max_iters)
    setups = MoleculePreparation().prepare(mol_h)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko failed: {err}")
    out_path.write_text(pdbqt_str)
    return ha, q


def run_vina_seed(receptor: Path, ligand: Path, center, exh: int, seed: int, out_pose: Path) -> float:
    cmd = [
        "vina",
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(BOX_SIZE), "--size_y", str(BOX_SIZE), "--size_z", str(BOX_SIZE),
        "--exhaustiveness", str(exh),
        "--seed", str(seed),
        "--out", str(out_pose),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in res.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            return float(parts[1])
    raise RuntimeError(f"Could not parse Vina score for {ligand.name}:\n{res.stdout}")


def main():
    assert shutil.which("vina") is not None, "AutoDock Vina ('vina') not found on PATH."
    receptors = {sp: BASE_DIR / "step2_output" / f"receptor_{sp}.pdbqt" for sp in SPECIES}
    for sp, p in receptors.items():
        assert p.exists(), f"Missing receptor file: {p}"
    cons_matches = list(BASE_DIR.rglob("consensus4.csv"))
    assert cons_matches, "consensus4.csv not found under current directory."
    cons_path = cons_matches[0]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LIG_DIR.mkdir(parents=True, exist_ok=True)
    POSE_DIR.mkdir(parents=True, exist_ok=True)

    top10 = list(csv.DictReader(open(cons_path)))[:10]
    assert len(top10) == 10, f"Expected 10 rows from {cons_path}, got {len(top10)}"

    entries = [{
        "rank": 0,
        "chembl_id": "GA017_1DK",
        "name": "GA017 (Positive Control)",
        "smiles": REAL_GA017_SMILES,
    }]
    for r in top10:
        cid = r.get("chembl_id") or r.get("id")
        smi = r.get("smiles") or r.get("SMILES") or fetch_smiles_from_chembl(cid)
        entries.append({
            "rank": int(r["rank"]),
            "chembl_id": cid,
            "name": r["name"],
            "smiles": smi,
        })

    # === PART 1: Matched-Condition Neutral vs pH 7.4 (maxIters=200, exh=8, seed=42) ===
    print("=== PART 1: Matched-Condition Neutral vs pH 7.4 (MMFF maxIters=200, exh=8, seed=42) ===")
    matched_results = []
    neutral_pdbqts = {}

    for e in entries:
        cid = e["chembl_id"]
        smi_neut = standardize_neutral_parent(e["smiles"])
        smi_ph74, method = protonate_smiles_ph74(smi_neut)

        lig_neut = LIG_DIR / f"{cid}_neutral_200.pdbqt"
        lig_ph74 = LIG_DIR / f"{cid}_ph74_200.pdbqt"
        ha_n, q_n = smiles_to_pdbqt_matched(smi_neut, lig_neut)
        ha_p, q_p = smiles_to_pdbqt_matched(smi_ph74, lig_ph74)
        assert ha_n == ha_p, f"Heavy atom mismatch for {cid}: {ha_n} vs {ha_p}"
        if cid == "GA017_1DK":
            assert ha_n == 33, f"GA017 heavy atom count must be 33, got {ha_n}"
        neutral_pdbqts[cid] = lig_neut

        neut_scores, ph74_scores, deltas = {}, {}, {}
        for sp in SPECIES:
            sc_n = run_vina_seed(receptors[sp], lig_neut, BOX_CENTER, EXH, 42, POSE_DIR / f"{cid}_{sp}_neut_s42.pdbqt")
            sc_p = run_vina_seed(receptors[sp], lig_ph74, BOX_CENTER, EXH, 42, POSE_DIR / f"{cid}_{sp}_ph74_s42.pdbqt")
            neut_scores[sp] = sc_n
            ph74_scores[sp] = sc_p
            deltas[sp] = round(sc_p - sc_n, 3)

        mean_n = statistics.mean(neut_scores.values())
        mean_p = statistics.mean(ph74_scores.values())
        all_pass_ph74 = all(ph74_scores[sp] <= THRESHOLDS[sp] for sp in SPECIES)

        rec = {
            "rank": e["rank"],
            "chembl_id": cid,
            "name": e["name"],
            "heavy_atoms": ha_n,
            "q_neutral": q_n,
            "q_ph74": q_p,
            "method": method,
            "neutral": neut_scores,
            "ph74": ph74_scores,
            "delta": deltas,
            "mean_neutral": round(mean_n, 3),
            "mean_ph74": round(mean_p, 3),
            "all_pass_top10_thresh_ph74": all_pass_ph74,
        }
        matched_results.append(rec)
        print(
            f"  Rank {e['rank']:2d} {e['name']:<24s} [HA={ha_n:2d}, q={q_n:+d}->{q_p:+d}] | "
            + " | ".join(f"{sp}:{ph74_scores[sp]:6.2f}({deltas[sp]:+5.2f})" for sp in SPECIES)
            + f" | Mean:{mean_n:6.2f}->{mean_p:6.2f} | Pass:{all_pass_ph74}"
        )

    # === PART 2: 5-Seed Stability for Top 10 (matched neutral, exh=8, seeds=42,101,202,303,404) ===
    print(f"\n=== PART 2: 5-Seed Stability for Top 10 (seeds={SEEDS}, exh={EXH}) ===")
    top10_entries = [m for m in matched_results if m["rank"] > 0]
    seed_matrix = {m["chembl_id"]: {sp: {} for sp in SPECIES} for m in top10_entries}

    for m in top10_entries:
        cid = m["chembl_id"]
        lig = neutral_pdbqts[cid]
        for sp in SPECIES:
            seed_matrix[cid][sp][42] = m["neutral"][sp]
            for sd in SEEDS[1:]:
                sc = run_vina_seed(receptors[sp], lig, BOX_CENTER, EXH, sd, POSE_DIR / f"{cid}_{sp}_neut_s{sd}.pdbqt")
                seed_matrix[cid][sp][sd] = sc

    per_seed_ranks = {m["chembl_id"]: [] for m in top10_entries}
    for sd in SEEDS:
        scored = []
        for m in top10_entries:
            cid = m["chembl_id"]
            ms = statistics.mean(seed_matrix[cid][sp][sd] for sp in SPECIES)
            scored.append((ms, cid))
        scored.sort(key=lambda x: x[0])
        for idx, (_, cid) in enumerate(scored, 1):
            per_seed_ranks[cid].append(idx)

    seed_summary = []
    for m in top10_entries:
        cid = m["chembl_id"]
        sp_stats = {}
        for sp in SPECIES:
            vals = [seed_matrix[cid][sp][sd] for sd in SEEDS]
            sp_stats[sp] = {
                "mean": round(statistics.mean(vals), 3),
                "sd": round(statistics.stdev(vals), 3),
                "min": round(min(vals), 3),
                "max": round(max(vals), 3),
            }
        per_seed_means = [statistics.mean(seed_matrix[cid][sp][sd] for sp in SPECIES) for sd in SEEDS]
        all_seeds_pass = all(
            seed_matrix[cid][sp][sd] <= THRESHOLDS[sp]
            for sp in SPECIES for sd in SEEDS
        )
        ranks = per_seed_ranks[cid]
        srec = {
            "stage1_rank": m["rank"],
            "chembl_id": cid,
            "name": m["name"],
            "per_species": sp_stats,
            "four_species_mean": round(statistics.mean(per_seed_means), 3),
            "four_species_sd": round(statistics.stdev(per_seed_means), 3),
            "mean_score_rank_min": min(ranks),
            "mean_score_rank_max": max(ranks),
            "mean_score_ranks_by_seed": ranks,
            "all_5seeds_pass_top10_thresh": all_seeds_pass,
        }
        seed_summary.append(srec)
        print(
            f"  Rank {m['rank']:2d} {m['name']:<18s} | "
            + " | ".join(f"{sp}:{sp_stats[sp]['mean']:6.2f}±{sp_stats[sp]['sd']:.2f}" for sp in SPECIES)
            + f" | 4sp:{srec['four_species_mean']:6.2f}±{srec['four_species_sd']:.2f} | MeanRank:{min(ranks)}-{max(ranks)} | AllPass:{all_seeds_pass}"
        )

    out_json = OUT_DIR / "step7b_matched_and_5seed.json"
    out_json.write_text(json.dumps({
        "config": {"max_iters": MAX_ITERS, "exhaustiveness": EXH, "seeds": SEEDS, "box_center": BOX_CENTER, "box_size": BOX_SIZE},
        "part1_matched_ph74": matched_results,
        "part2_5seed_stability": seed_summary,
    }, indent=2))

    with open(OUT_DIR / "step7b_matched_ph74.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "chembl_id", "name", "HA", "q_neut", "q_ph74",
                    "EBOV_neut", "EBOV_ph74", "dEBOV", "MARV_neut", "MARV_ph74", "dMARV",
                    "BDBV_neut", "BDBV_ph74", "dBDBV", "SUDV_neut", "SUDV_ph74", "dSUDV",
                    "mean_neut", "mean_ph74", "pass_all_top10_thresh"])
        for m in matched_results:
            w.writerow([
                m["rank"], m["chembl_id"], m["name"], m["heavy_atoms"], m["q_neutral"], m["q_ph74"],
                m["neutral"]["EBOV"], m["ph74"]["EBOV"], m["delta"]["EBOV"],
                m["neutral"]["MARV"], m["ph74"]["MARV"], m["delta"]["MARV"],
                m["neutral"]["BDBV"], m["ph74"]["BDBV"], m["delta"]["BDBV"],
                m["neutral"]["SUDV"], m["ph74"]["SUDV"], m["delta"]["SUDV"],
                m["mean_neutral"], m["mean_ph74"], m["all_pass_top10_thresh_ph74"],
            ])

    with open(OUT_DIR / "step7b_5seed_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stage1_rank", "chembl_id", "name",
                    "EBOV_mean", "EBOV_sd", "MARV_mean", "MARV_sd",
                    "BDBV_mean", "BDBV_sd", "SUDV_mean", "SUDV_sd",
                    "four_species_mean", "four_species_sd", "mean_rank_range", "all_5seeds_pass"])
        for s in seed_summary:
            ps = s["per_species"]
            w.writerow([
                s["stage1_rank"], s["chembl_id"], s["name"],
                ps["EBOV"]["mean"], ps["EBOV"]["sd"],
                ps["MARV"]["mean"], ps["MARV"]["sd"],
                ps["BDBV"]["mean"], ps["BDBV"]["sd"],
                ps["SUDV"]["mean"], ps["SUDV"]["sd"],
                s["four_species_mean"], s["four_species_sd"],
                f"{s['mean_score_rank_min']}-{s['mean_score_rank_max']}",
                s["all_5seeds_pass_top10_thresh"],
            ])

    print(f"\nDone! Saved JSON and CSVs to {OUT_DIR}")


if __name__ == "__main__":
    main()
