# Pan-Filovirus VP35 IID *In Silico* Drug-Repurposing Screen

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25736033.svg)](https://doi.org/10.5281/zenodo.25736033)

Code, raw docking outputs, sensitivity analyses, and audit logs for:

> **An Auditable, AI-Agent-Assisted *In Silico* Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors Across Ebola, Marburg, Bundibugyo, and Sudan Viruses**  
> Nobuhisa Mizue (ORCID: [0009-0001-9685-0952](https://orcid.org/0009-0001-9685-0952))

---

## Overview

This repository provides a pre-specified, auditable *in silico* screen of **2,149 standardized approved drugs** (ChEMBL `max_phase=4`, retrieved December 2026) against the conserved VP35 interferon-inhibitory domain (IID) small-molecule pocket across four filoviruses:

* **EBOV:** X-ray crystal structure PDB `4IBB` (chain A; co-crystallized with GA017 / CCD `1DK`)
* **MARV:** X-ray crystal structure PDB `4GH9` (apo RBD; aligned to `4IBB` at 1.11 Å C-alpha RMSD)
* **BDBV:** AlphaFold DB model `AF-B8XCM8-F1` (aligned at 0.80 Å C-alpha RMSD; pocket mean pLDDT 91.8)
* **SUDV:** AlphaFold DB model `AF-Q5XX07-F1` (aligned at 0.78 Å C-alpha RMSD; pocket mean pLDDT 92.1)

All docking runs were executed locally with **AutoDock Vina 1.2.7** (`seed = 42`, 22 × 22 × 22 Å grid box centered at `(1.637, 21.039, 1.327)`).

---

## Key Results Summary

* **Setup Validation (Rule 1):** Redocking GA017 into EBOV `4IBB` achieved **0.81 Å heavy-atom RMSD** (−6.53 kcal/mol).
* **Control Enrichment (Rule 2):** 7 of 9 co-crystallized EBOV VP35 binders ranked in the top 25% of the 2,149-compound library under Stage 1 conditions (`exhaustiveness = 8`; EF10% = 2.22, EF25% = 3.11).
* **Four-Species Consensus:** **83 entries (82 unique parent drugs)** ranked in the top 10% across all four receptors (EBOV ≤ −7.249, MARV ≤ −7.016, BDBV ≤ −6.735, SUDV ≤ −6.813 kcal/mol).
* **Top-10 Shortlist:** Led under the pre-specified worst-percentile rule by **midostaurin** (rank 1; worst 0.47%, mean −8.43 kcal/mol) and **zavegepant** (rank 2; worst 0.60%, mean −8.40 kcal/mol). **Lumacaftor** (rank 10; worst 1.58%, mean −8.17 kcal/mol) stands out as an exploratory priority candidate for its compact size (MW 452.4 Da, 33 heavy atoms) and highest ligand efficiency (**LE = 0.248**).
* **Geometric dsRNA Overlay (PDB `3KS8`):** Neither lumacaftor (min distance **10.30 Å** in protomer A; **14.73 Å** in protomer B) nor GA017 (15.39 Å; 18.30 Å) shows van der Waals overlap with dsRNA under the rigid docking pose.
* **Step 7 Sensitivity & Stage 2 Stability (`step7_sensitivity_and_sudv_stage2.py`):**
  * **SUDV Stage 2 (`exhaustiveness = 32`):** All top-10 candidates reproduced Stage 1 SUDV scores within **−0.189 to +0.203 kcal/mol** (lumacaftor ΔSUDV = −0.093; midostaurin ΔSUDV = −0.004 kcal/mol), completing Stage 2 verification across all four species.
  * **pH 7.4 Protonation Sensitivity (`exhaustiveness = 8`, RDKit SMARTS rules):** All top-10 candidates remained well beyond Stage 1 top-10% thresholds across all four receptors. Deprotonated **lumacaftor** (`q = −1`) maintained a four-species mean score of **−8.19 kcal/mol** (EBOV −8.45, MARV −8.36, BDBV −7.55, SUDV −8.41 kcal/mol) versus −8.17 kcal/mol neutral.

---

## Repository Contents

### Scripts
| Script | Purpose |
| :--- | :--- |
| `step0_inspect.py` – `step6_pose4.py` | Core screening pipeline: input inspection, GA017 redocking, control benchmarking, 2,149-drug Stage 1/2 docking across EBOV/MARV/BDBV/SUDV, pose contact checks, and Reston `3KS8` dsRNA geometric overlay. |
| `step7_sensitivity_and_sudv_stage2.py` | Sensitivity analysis script: (A) SUDV Stage 2 re-docking (`exhaustiveness = 32`) for Top 10 consensus candidates; (B) pH 7.4 protonation sensitivity re-docking (`exhaustiveness = 8`, RDKit SMARTS rules) for Top 10 + GA017 across all 4 receptors. |

### Key Output & Audit Files
* `consensus4.csv` — Ranked four-species consensus hits (83 entries; 82 unique parent drugs).
* `control_scores.csv` — Cross-species scores for 17 control compounds.
* `step1_result.json`, `bdbv_plddt.json`, `step3_result.json`, `sudan_result.json`, `step1_overlay_metrics.json` — Raw structured JSON outputs for validation, pocket mappings/pLDDT, screening, and dsRNA overlay metrics.
* `step7_sensitivity_results.json`, `step7_sudv_stage2.csv`, `step7_ph74_comparison.csv` — Raw outputs from Step 7 (SUDV Stage 2 reproducibility and pH 7.4 protonation sensitivity analysis).
* `expected_inputs.json` — SHA-256 checksums for input integrity verification.
* `deviations.md` — Transparent log of protocol deviations (including neutral-state library docking and fosnetupitant deduplication note).

---

## Reproducing Step 7 Sensitivity Analyses

```bash
# Requires Python 3.10+, RDKit, Meeko (or OpenBabel), and AutoDock Vina 1.2.7
python step7_sensitivity_and_sudv_stage2.py

```

Outputs are written to `step7_output/` (`step7_sensitivity_results.json`, `step7_sudv_stage2.csv`, and `step7_ph74_comparison.csv`).

---

## Scope & Biosecurity Statement

These *in silico* results are strictly hypothesis-generating and require direct biophysical validation (e.g., SPR, ITC, or DSF against purified recombinant VP35 IID proteins). This repository contains only computational virtual screening scripts and data for publicly available approved drugs and viral protein structures; it contains no protocols, sequences, or materials related to pathogen synthesis, culturing, or gain-of-function modification.

---

## Citation

If you use the scripts, docking results, or audit logs from this repository, please cite:

> Mizue, N. (2026). *pan-filovirus-vp35-screen: An Auditable, AI-Agent-Assisted In Silico Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25736033

```bibtex
@software{mizue_2026_25736033,
  author       = {Mizue, Nobuhisa},
  title        = {{pan-filovirus-vp35-screen: An Auditable, AI-Agent-Assisted In Silico Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25736033},
  url          = {[https://doi.org/10.5281/zenodo.25736033](https://doi.org/10.5281/zenodo.25736033)}
}

```
