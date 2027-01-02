import csv
import hashlib
import json
import platform
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import rdkit
from rdkit import Chem
from rdkit.Chem import FilterCatalog
from rdkit.Chem.MolStandardize import rdMolStandardize

BASE_DIR = Path.cwd()
OUT_DIR = BASE_DIR / "step8_output"
SMILES_CACHE_PATH = BASE_DIR / "step7_output" / "smiles_cache.json"

REAL_GA017_SMILES = "Cc1cc(C)c(cc1C)[C@H]2N(C(=O)C(=C2C(=O)c3sccc3)O)c4ccc(CC(O)=O)cc4"
USER_AGENT = "pan-filovirus-vp35-screen/step8"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def build_catalog(catalog_enum):
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(catalog_enum)
    cat = FilterCatalog.FilterCatalog(params)
    assert cat.GetNumEntries() > 0, f"Failed to load FilterCatalog: {catalog_enum}"
    return cat


def load_cache() -> dict:
    if SMILES_CACHE_PATH.exists():
        return json.loads(SMILES_CACHE_PATH.read_text(encoding="utf-8"))
    return {}


def save_cache(cache: dict) -> None:
    SMILES_CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    SMILES_CACHE_PATH.write_text(json.dumps(cache, indent=2), encoding="utf-8")


def fetch_smiles_from_chembl(chembl_id: str, cache: dict) -> str:
    if chembl_id in cache:
        return cache[chembl_id]

    url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(1, 6):
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            structs = data.get("molecule_structures") or {}
            smi = structs.get("canonical_smiles")
            if not smi:
                raise RuntimeError(
                    f"Missing canonical_smiles in ChEMBL response for {chembl_id}"
                )
            cache[chembl_id] = smi
            save_cache(cache)
            time.sleep(0.2)
            return smi
        except Exception as e:
            if attempt == 5:
                raise RuntimeError(f"ChEMBL fetch failed for {chembl_id}: {e}") from e
            wait_s = min(5 * (2 ** (attempt - 1)), 30)
            print(f"  [WARN] Retry {attempt}/5 for {chembl_id}: {e} (wait {wait_s}s)", flush=True)
            time.sleep(wait_s)


def fetch_smiles_batch(chembl_ids: list[str], cache: dict) -> None:
    missing = list(dict.fromkeys(cid for cid in chembl_ids if cid not in cache))
    if not missing:
        print("All consensus SMILES are already cached.", flush=True)
        return

    print(
        f"Fetching {len(missing)} uncached SMILES from ChEMBL (batch size=20, timeout=60s)...",
        flush=True,
    )
    for start in range(0, len(missing), 20):
        chunk = missing[start : start + 20]
        ids_param = ",".join(chunk)
        url = (
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
            f"?molecule_chembl_id__in={ids_param}&limit=50"
        )
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        fetched = 0
        batch_ok = False
        for attempt in range(1, 4):
            try:
                with urllib.request.urlopen(req, timeout=60) as resp:
                    data = json.loads(resp.read().decode("utf-8"))
                for mol_obj in data.get("molecules") or []:
                    cid = mol_obj.get("molecule_chembl_id")
                    smi = (mol_obj.get("molecule_structures") or {}).get("canonical_smiles")
                    if cid and smi:
                        cache[cid] = smi
                        fetched += 1
                save_cache(cache)
                batch_ok = True
                break
            except Exception as e:
                wait_s = min(5 * (2 ** (attempt - 1)), 20)
                print(
                    f"  [WARN] Batch {start + 1}-{start + len(chunk)} retry {attempt}/3: "
                    f"{e} (wait {wait_s}s)",
                    flush=True,
                )
                time.sleep(wait_s)
        if batch_ok:
            print(
                f"  Batch {start + 1}-{start + len(chunk)} done: got {fetched}/{len(chunk)}",
                flush=True,
            )
        for cid in chunk:
            if cid not in cache:
                fetch_smiles_from_chembl(cid, cache)
        time.sleep(0.2)


def standardize_neutral_parent(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    mol = rdMolStandardize.Uncharger().uncharge(mol)
    Chem.SanitizeMol(mol)
    assert len(Chem.GetMolFrags(mol)) == 1, (
        f"Multiple fragments remain after salt stripping: {smiles}"
    )
    return mol


def get_alerts(catalog, mol):
    matches = catalog.GetMatches(mol)
    return sorted({m.GetDescription() for m in matches})


def main():
    cons_matches = sorted(BASE_DIR.rglob("consensus4.csv"))
    assert cons_matches, "consensus4.csv not found under current directory."
    cons_path = cons_matches[0]
    cons_sha256 = sha256_file(cons_path)

    with open(cons_path, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows, f"No rows found in {cons_path}"
    cols = set(rows[0].keys())
    assert "rank" in cols, f"Column 'rank' not found in {cons_path}; available: {sorted(cols)}"
    assert "chembl_id" in cols or "id" in cols, (
        f"No chembl_id/id column in {cons_path}; available: {sorted(cols)}"
    )

    run_ts = datetime.now(timezone.utc).isoformat()
    py_ver = platform.python_version()
    rdkit_ver = rdkit.__version__

    print(f"Run timestamp (UTC): {run_ts}", flush=True)
    print(f"Python version     : {py_ver}", flush=True)
    print(f"RDKit version      : {rdkit_ver}", flush=True)
    print(f"Loaded {len(rows)} rows from {cons_path} (SHA-256: {cons_sha256})", flush=True)

    pains_cat = build_catalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    brenk_cat = build_catalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    print(
        f"Catalogs loaded    : PAINS={pains_cat.GetNumEntries()} rules, "
        f"BRENK={brenk_cat.GetNumEntries()} rules",
        flush=True,
    )

    cache = load_cache()
    print(f"Loaded {len(cache)} cached SMILES from {SMILES_CACHE_PATH}", flush=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    need_fetch = []
    parsed_rows = []
    for r in rows:
        cid = (r.get("chembl_id") or r.get("id") or "").strip()
        assert cid, f"Empty compound ID in row: {r}"
        name = (r.get("name") or "").strip() or cid
        smi = (r.get("smiles") or r.get("SMILES") or "").strip()
        if not smi:
            need_fetch.append(cid)
        parsed_rows.append((int(float(r["rank"])), cid, name, smi))

    if need_fetch:
        fetch_smiles_batch(need_fetch, cache)

    entries = [
        {
            "rank": 0,
            "chembl_id": "GA017_1DK",
            "name": "GA017 (Positive Control)",
            "smiles": REAL_GA017_SMILES,
        }
    ]
    for rank, cid, name, smi in parsed_rows:
        entries.append(
            {
                "rank": rank,
                "chembl_id": cid,
                "name": name,
                "smiles": smi or cache[cid],
            }
        )

    results = []
    for e in entries:
        mol = standardize_neutral_parent(e["smiles"])
        ha = mol.GetNumHeavyAtoms()
        if e["chembl_id"] == "GA017_1DK":
            assert ha == 33, f"GA017 heavy atom count must be 33, got {ha}"

        pains = get_alerts(pains_cat, mol)
        brenk = get_alerts(brenk_cat, mol)
        results.append(
            {
                "rank": e["rank"],
                "chembl_id": e["chembl_id"],
                "name": e["name"],
                "heavy_atoms": ha,
                "pains_count": len(pains),
                "pains_alerts": "; ".join(pains),
                "brenk_count": len(brenk),
                "brenk_alerts": "; ".join(brenk),
                "clean_both": (len(pains) == 0 and len(brenk) == 0),
            }
        )

    csv_path = OUT_DIR / "step8_pains_brenk.csv"
    with open(csv_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "rank",
                "chembl_id",
                "name",
                "heavy_atoms",
                "pains_count",
                "pains_alerts",
                "brenk_count",
                "brenk_alerts",
                "clean_both",
            ],
        )
        w.writeheader()
        w.writerows(results)

    cons_res = [r for r in results if r["rank"] > 0]
    top10_res = [r for r in cons_res if r["rank"] <= 10]
    n_total = len(cons_res)
    n_pains_clean = sum(1 for r in cons_res if r["pains_count"] == 0)
    n_brenk_clean = sum(1 for r in cons_res if r["brenk_count"] == 0)
    n_both_clean = sum(1 for r in cons_res if r["clean_both"])
    pains_flagged = [r for r in cons_res if r["pains_count"] > 0]
    brenk_flagged = [r for r in cons_res if r["brenk_count"] > 0]

    summary = {
        "run_timestamp_utc": run_ts,
        "python_version": py_ver,
        "rdkit_version": rdkit_ver,
        "input_consensus_csv": str(cons_path.relative_to(BASE_DIR)),
        "input_consensus_sha256": cons_sha256,
        "annotation_only": True,
        "n_consensus_rows": n_total,
        "pains_rules": pains_cat.GetNumEntries(),
        "brenk_rules": brenk_cat.GetNumEntries(),
        "pains_clean": n_pains_clean,
        "pains_flagged": len(pains_flagged),
        "brenk_clean": n_brenk_clean,
        "brenk_flagged": len(brenk_flagged),
        "both_clean": n_both_clean,
        "ga017": results[0],
        "top10": top10_res,
        "all_pains_flagged": pains_flagged,
        "all_brenk_flagged": brenk_flagged,
    }
    json_path = OUT_DIR / "step8_pains_brenk_summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== GA017 & TOP 10 PAINS / BRENK RESULTS ===")
    for r in [results[0]] + top10_res:
        p_txt = r["pains_alerts"] if r["pains_alerts"] else "PASS"
        b_txt = r["brenk_alerts"] if r["brenk_alerts"] else "PASS"
        print(
            f"  Rank {r['rank']:2d} {r['name']:<24s} ({r['chembl_id']:<13s}, "
            f"HA={r['heavy_atoms']:2d}) | PAINS: {p_txt} | BRENK: {b_txt}"
        )

    print(f"\n=== SUMMARY ACROSS ALL {n_total} CONSENSUS ENTRIES ===")
    print(f"  PAINS clean : {n_pains_clean}/{n_total} (flagged: {len(pains_flagged)})")
    print(f"  BRENK clean : {n_brenk_clean}/{n_total} (flagged: {len(brenk_flagged)})")
    print(f"  Both clean  : {n_both_clean}/{n_total}")

    if pains_flagged:
        print("\n=== ALL PAINS-FLAGGED CONSENSUS ENTRIES ===")
        for r in pains_flagged:
            print(f"  Rank {r['rank']:2d} {r['name']} ({r['chembl_id']}): {r['pains_alerts']}")

    if brenk_flagged:
        print("\n=== ALL BRENK-FLAGGED CONSENSUS ENTRIES ===")
        for r in brenk_flagged:
            print(f"  Rank {r['rank']:2d} {r['name']} ({r['chembl_id']}): {r['brenk_alerts']}")

    print(f"\nSaved:\n  {csv_path}\n  {json_path}")


if __name__ == "__main__":
    main()
