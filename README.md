# Pan-Filovirus VP35 IID *In Silico* Drug-Repurposing Screen

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25736033.svg)](https://doi.org/10.5281/zenodo.25736033)

Code, raw docking outputs, sensitivity analyses, and audit logs for:

> **An Auditable, AI-Agent-Assisted *In Silico* Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors Across Ebola, Marburg, Bundibugyo, and Sudan Viruses**  
> Nobuhisa Mizue (ORCID: [0009-0001-9685-0952](https://orcid.org/0009-0001-9685-0952))

---

## Overview

This repository provides a pre-specified, auditable *in silico* screen of **2,149 standardized approved drugs** (ChEMBL `max_phase=4`, retrieved December 2026) against the VP35 interferon-inhibitory domain (IID) small-molecule binding pocket—highly conserved across *Orthoebolavirus* species (EBOV, BDBV, SUDV) and partially diverged in *Orthomarburgvirus* (MARV; 9/16 pocket sequence identity vs. EBOV):

- **EBOV:** X-ray crystal structure PDB `4IBB` (chain A; co-crystallized with GA017 / CCD `1DK`)
- **MARV:** X-ray crystal structure PDB `4GH9` (apo RBD; aligned to `4IBB` at 1.11 Å C-alpha RMSD)
- **BDBV:** AlphaFold DB model `AF-B8XCM8-F1` (aligned at 0.80 Å C-alpha RMSD; pocket mean pLDDT 91.8; 16/16 pocket identity vs. EBOV)
- **SUDV:** AlphaFold DB model `AF-Q5XX07-F1` (UniProtKB reviewed full-length 329 aa, strain Human/Uganda/Gulu/2000; aligned at 0.78 Å C-alpha RMSD; pocket mean pLDDT 92.1; 14/16 pocket identity vs. EBOV)

All docking runs were executed locally with **AutoDock Vina 1.2.7** (`seed = 42`, 22 × 22 × 22 Å grid box centered at `(1.637, 21.039, 1.327)`), with receptor and ligand PDBQT preparation via **RDKit** (`ETKDGv3`, `MMFF94`) and **Meeko**.

---

## Key Results Summary

- **Setup Validation (Rule 1):** Redocking GA017 into EBOV `4IBB` achieved **0.81 Å heavy-atom RMSD** (−6.53 kcal/mol).
- **Control Enrichment (Rule 2):** 7 of 9 co-crystallized EBOV VP35 binders (single congeneric series) ranked in the top 25% of the 2,149-compound library under Stage 1 conditions (`exhaustiveness = 8`; EF10% = 2.22, EF25% = 3.11; not fully meeting the 9/9 target).
- **Four-Species Consensus:** **83 entries (82 unique parent drugs)** ranked in the top 10% across all four receptors (EBOV ≤ −7.249, MARV ≤ −7.016, BDBV ≤ −6.735, SUDV ≤ −6.813 kcal/mol).
- **Top-10 Shortlist & Exploratory LE Prioritization:** The top-10 consensus shortlist (worst percentiles 0.47%–1.58%; four-species mean scores −7.87 to −8.47 kcal/mol) spans only 0.60 kcal/mol, remaining unresolved within the ~1 kcal/mol scoring-function error margin (Rule 4). In a post-hoc exploratory prioritization within this top-10 set, **lumacaftor** (rank 10 under pre-specified rules; mean −8.17 kcal/mol, MW 452.4 Da, 33 heavy atoms) achieved the highest top-10 ligand efficiency (**LE = 0.248**; 8th overall across all 83 consensus hits; vs. **LE = 0.205** for size-matched GA017 under identical ligand preparation).
- **Geometric dsRNA Overlay (PDB `3KS8`):** Neither lumacaftor (min distance **10.30 Å** in protomer A; **14.73 Å** in protomer B) nor GA017 (15.39 Å; 18.30 Å) shows direct steric clash with dsRNA in this rigid single-dimer overlay.
- **Step 7 / Step 7b Robustness Checks:**
  - **SUDV Stage 2 (`step7_sensitivity_and_sudv_stage2.py`, `exhaustiveness = 32`):** All top-10 candidates reproduced Stage 1 SUDV scores within **−0.189 to +0.203 kcal/mol** (lumacaftor ΔSUDV = −0.093; midostaurin ΔSUDV = −0.004 kcal/mol).
  - **Matched-Condition pH 7.4 Sensitivity (`step7b_matched_ph74_and_5seed.py`, `MMFF94 maxIters = 200`, `exhaustiveness = 8`, `seed = 42`):** All top-10 candidates remained beyond Stage 1 top-10% thresholds across all four receptors. Deprotonated **lumacaftor** (`q = −1`) maintained a four-species mean score of **−8.18 kcal/mol** (EBOV −8.75, MARV −8.03, BDBV −7.57, SUDV −8.39 kcal/mol) vs. −8.20 kcal/mol matched neutral; deprotonated **GA017** (CCD `1DK`, 33 HA, `q = −1`) was essentially unchanged (mean −6.78 → −6.80 kcal/mol). Protonated **ergotamine** (`q = +1`) weakened across all four receptors (mean −8.52 → −7.81 kcal/mol), underscoring the need for full-library pH 7.4 re-docking in future work.
  - **5-Seed Stochastic Stability (`step7b_matched_ph74_and_5seed.py`, `seeds = 42, 101, 202, 303, 404`, `exhaustiveness = 8`):** All top-10 candidates passed the four-species top-10% thresholds in **200/200 runs** (four-species mean SD **0.01–0.08 kcal/mol**; lumacaftor **−8.17 ± 0.02 kcal/mol**, mean-score rank 7–7).

---

## Repository Contents

### Scripts
| Script | Purpose |
| :--- | :--- |
| `step0_inspect.py` – `step6_pose4.py` | Core screening pipeline: input inspection, GA017 redocking, control benchmarking, 2,149-drug Stage 1/2 docking across EBOV/MARV/BDBV/SUDV, pose contact checks, and Reston `3KS8` dsRNA geometric overlay. |
| `step7_sensitivity_and_sudv_stage2.py` | SUDV Stage 2 re-docking (`exhaustiveness = 32`) for Top 10 consensus candidates (initial pH 7.4 draft superseded by `step7b`; see `deviations.md`). |
| `step7b_matched_ph74_and_5seed.py` | Standalone matched-condition (`MMFF94 maxIters = 200`, `exhaustiveness = 8`) neutral vs. pH 7.4 sensitivity analysis (Top 10 + verified 33-HA GA017) and 5-seed stability evaluation (`seeds = 42, 101, 202, 303, 404`). |

### Key Output & Audit Files
- `consensus4.csv` — Ranked four-species consensus hits (83 entries; 82 unique parent drugs).
- `control_scores.csv` — Cross-species scores for 17 control compounds.
- `step1_result.json`, `bdbv_plddt.json`, `step3_result.json`, `sudan_result.json`, `step1_overlay_metrics.json` — Raw structured JSON outputs for validation, pocket mappings/pLDDT, screening, and dsRNA overlay metrics.
- `step7_output/step7_sensitivity_results.json` — Raw SUDV Stage 2 reproducibility output.
- `step7_output/step7b_matched_and_5seed.json`, `step7_output/step7b_matched_ph74.csv`, `step7_output/step7b_5seed_summary.csv` — Raw outputs from Step 7b (matched-condition pH 7.4 sensitivity and 5-seed stability).
- `expected_inputs.json` — SHA-256 checksums for input integrity verification.
- `deviations.md` — Transparent log of protocol deviations, including neutral-state library docking, fosnetupitant deduplication, and the Step 7 → Step 7b audit correction.

---

## Reproducing Step 7 / Step 7b Analyses

```bash
# Requires Python 3.10+, RDKit, Meeko, and AutoDock Vina 1.2.7
python step7_sensitivity_and_sudv_stage2.py
python step7b_matched_ph74_and_5seed.py
```

Outputs are written to `step7_output/` (`step7_sensitivity_results.json`, `step7b_matched_and_5seed.json`, `step7b_matched_ph74.csv`, and `step7b_5seed_summary.csv`).

---

## Scope & Biosecurity Statement

These *in silico* results are strictly hypothesis-generating and require direct biophysical validation (e.g., SPR, ITC, or DSF against purified recombinant VP35 IID proteins). This repository contains only computational virtual screening scripts and data for publicly available approved drugs and viral protein structures; it contains no protocols, sequences, or materials related to pathogen synthesis, culturing, or gain-of-function modification.

---

## Citation

If you use the scripts, docking results, or audit logs from this repository, please cite:

> Mizue, N. (2026). *pan-filovirus-vp35-screen: An Auditable, AI-Agent-Assisted In Silico Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors* (v1.0.0). Zenodo. [https://doi.org/10.5281/zenodo.25736033](https://doi.org/10.5281/zenodo.25736033)

```bibtex
@software{mizue_2026_25736033,
  author       = {Mizue, Nobuhisa},
  title        = {{pan-filovirus-vp35-screen: An Auditable, AI-Agent-Assisted In Silico Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25736033},
  url          = {https://doi.org/10.5281/zenodo.25736033}
}
```
