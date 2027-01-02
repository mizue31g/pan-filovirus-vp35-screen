# Pan-Filovirus VP35 IID *In Silico* Drug-Repurposing Screen

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25736033.svg)](https://doi.org/10.5281/zenodo.25736033)

Code, receptor/pose structures, raw docking outputs, sensitivity analyses, structural alert annotations, and audit logs for:

> **An Auditable, AI-Agent-Assisted *In Silico* Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors Across Ebola, Marburg, Bundibugyo, and Sudan Viruses**  
> Nobuhisa Mizue (ORCID: [0009-0001-9685-0952](https://orcid.org/0009-0001-9685-0952))

---

## Overview

This repository provides a pre-specified, auditable *in silico* screen of **2,149 standardized approved drugs** (ChEMBL `max_phase=4`, retrieved December 2026; 3,311 entries → 2,222 unique parents → 2,155 prepared → 2,149 scored across all four receptors) against the VP35 interferon-inhibitory domain (IID) small-molecule binding pocket—highly conserved across *Orthoebolavirus* species (EBOV, BDBV, SUDV) and partially diverged in *Orthomarburgvirus* (MARV; 9/16 pocket sequence identity vs. EBOV, including non-conservative substitutions `GLN241→ILE230`, `LYS251→TYR240`, and `ASP302→THR291`):

- **EBOV:** X-ray crystal structure PDB `4IBB` (`structures/4IBB.pdb`, chain A; co-crystallized with GA017 / CCD `1DK`)
- **MARV:** X-ray crystal structure PDB `4GH9` (`structures/4GH9.pdb`, apo RBD; aligned to `4IBB` at 1.11 Å C-alpha RMSD over 122 aligned pairs)
- **BDBV:** AlphaFold DB model `AF-B8XCM8-F1` (`structures/AF-B8XCM8-F1.pdb`; aligned at 0.80 Å C-alpha RMSD over 123 aligned residues; pocket mean pLDDT 91.8; 16/16 pocket identity vs. EBOV)
- **SUDV:** AlphaFold DB model `AF-Q5XX07-F1` (`structures/AF-Q5XX07-F1.pdb`; UniProtKB reviewed entry `Q5XX07`, full-length 329 aa, strain Human/Uganda/Gulu/2000, not a fragment; aligned at 0.78 Å C-alpha RMSD over 123 aligned pairs; pocket mean pLDDT 92.1; 14/16 pocket identity vs. EBOV)

All docking runs were executed locally with **AutoDock Vina 1.2.7** (`seed = 42`, 22 × 22 × 22 Å grid box centered at `(1.637, 21.039, 1.327)`), with ligand preparation via **RDKit** (`ETKDGv3`, `MMFF94 maxIters = 200`; conformer-embedding random seed was not fixed in Stage 1 `scripts/step3_screen.py`, whereas `scripts/step7b_matched_ph74_and_5seed.py` fixes `randomSeed = 42`) and PDBQT conversion via **Meeko**. Analyses outside pre-specified Rules 1–4 (`step7b` pH 7.4 sensitivity and 5-seed stability, `step8` PAINS/Brenk annotations, and LE-based exploratory prioritization) are post-hoc additions performed after observing the 83-entry consensus results.

---

## Key Results Summary

- **Setup Validation (Rule 1):** Redocking GA017 into EBOV `4IBB` achieved **0.81 Å heavy-atom RMSD** (−6.53 kcal/mol).
- **Control Enrichment (Rule 2):** 7 of 9 co-crystallized EBOV VP35 binders (single congeneric series) ranked in the top 25% of the 2,149-compound library under Stage 1 conditions (`exhaustiveness = 8`; EF10% = 2.22, EF25% = 3.11; not fully meeting the 9/9 target).
- **Four-Species Consensus:** **83 entries (82 unique parent drugs)** ranked in the top 10% across all four receptors (`EBOV ≤ −7.249`, `MARV ≤ −7.016`, `BDBV ≤ −6.735`, `SUDV ≤ −6.813 kcal/mol`). Two standardized forms of fosnetupitant (`CHEMBL3989917` at rank 29 and `CHEMBL3989919` at rank 52) survived automated deduplication and remain in `results/consensus4.csv`.
- **Consensus Pool Uncertainty (Rule 4) & Exploratory LE Prioritization:** The top-10 shortlist (worst percentiles 0.47%–1.58%; four-species mean scores −7.87 to −8.47 kcal/mol) spans only **0.60 kcal/mol**, remaining unresolved within the ~1 kcal/mol scoring-function error margin. The same limitation extends across much of the broader 83-entry consensus set (e.g., rank-44 canrenone, mean −7.34 kcal/mol, lies 0.83 kcal/mol from lumacaftor and 0.53 kcal/mol from atogepant; rank-18 adapalene, −7.75 kcal/mol, lies 0.42 kcal/mol from lumacaftor). Both rank order within the top 10 and the top-10 cutoff itself are therefore unresolved by docking score alone; prioritization requires orthogonal criteria (LE, unbound clinical `Cmax`, aggregation/PAINS screening, safety, and availability). In a post-hoc exploratory prioritization within this top-10 set, **lumacaftor** (rank 10 under pre-specified worst-percentile rules; mean −8.17 kcal/mol, MW 452.4 Da, 33 heavy atoms) achieved the highest top-10 ligand efficiency (**LE = 0.248**; 8th overall across all 83 consensus hits; vs. **LE = 0.205** for size-matched neutral GA017 under identical ligand preparation in `step7b`, pH 7.4 LE = 0.206, crystallographic-coordinate control run mean LE = 0.194).
- **Geometric dsRNA Overlay (PDB `3KS8`):** Neither lumacaftor (min distance **10.30 Å** in protomer A; **14.73 Å** in protomer B) nor GA017 (15.39 Å; 18.30 Å) shows direct steric clash with dsRNA in this rigid single-dimer overlay.
- **Post-Hoc Step 7 / Step 7b Robustness Checks:**
  - **SUDV Stage 2 (`scripts/step7_sensitivity_and_sudv_stage2.py`, `exhaustiveness = 32`):** All top-10 candidates reproduced Stage 1 SUDV scores within **−0.189 to +0.203 kcal/mol** (lumacaftor ΔSUDV = −0.093; midostaurin ΔSUDV = −0.004 kcal/mol). Lower-ranked SUDV entries (ranks 11–83) were not re-docked at `exhaustiveness = 32`.
  - **Matched-Condition pH 7.4 Sensitivity (`scripts/step7b_matched_ph74_and_5seed.py`, fresh `ETKDGv3` with `randomSeed = 42`, `MMFF94 maxIters = 200`, `exhaustiveness = 8`, `seed = 42`):** All top-10 candidates remained beyond Stage 1 top-10% thresholds across all four receptors. Deprotonated **lumacaftor** (`q = −1`) maintained a four-species mean score of **−8.18 kcal/mol** (EBOV −8.75, MARV −8.03, BDBV −7.57, SUDV −8.39 kcal/mol) vs. −8.20 kcal/mol matched neutral. Neutral top-10 entries (midostaurin, ubrogepant, atogepant; `q = 0`) yielded identical scores across both runs (`Δ = 0.00 kcal/mol`), confirming deterministic reproducibility under identical preparation. Deprotonated **GA017** (CCD `1DK`, 33 HA, `q = −1`) was essentially unchanged (EBOV −6.86 [Δ = +0.05], MARV −6.95 [Δ = −0.21], BDBV −6.45 [Δ = +0.19], SUDV −6.93 [Δ = −0.11]; mean **−6.78 → −6.80 kcal/mol**). Protonated **ergotamine** (`q = +1`) weakened across all four receptors (mean **−8.52 → −7.81 kcal/mol**, ~0.7 kcal/mol shift), underscoring the need for full-library pH 7.4 re-docking in future work.
  - **5-Seed Stochastic Stability (`scripts/step7b_matched_ph74_and_5seed.py`, `seeds = 42, 101, 202, 303, 404`, `exhaustiveness = 8`):** All top-10 candidates passed the four-species top-10% thresholds in **200/200 runs**. Vina stochastic search noise across seeds was small (four-species mean SD **0.01–0.08 kcal/mol**; lumacaftor **−8.17 ± 0.02 kcal/mol**, ranked 7th by four-species mean score in all five seeds), whereas conformer-preparation variation between Stage 1 and `step7b` matched neutral was larger (maximum difference **0.16 kcal/mol** between two conformer-generation runs in four-species mean score, e.g., zavegepant −8.40 vs. −8.24 kcal/mol).
- **Post-Hoc Step 8 Descriptive PAINS / Brenk Alerts (`scripts/step8_pains_brenk_alerts.py`, RDKit `2026.09.3`, Python `3.12.16`, run `2027-01-02 UTC`):** Annotation only (no ranking or exclusion changes), using 480 PAINS and 105 Brenk `FilterCatalog` rules after identical salt stripping and uncharging.
  - **All 83 consensus entries:** **79/83 (95.2%)** PAINS clean (4 flagged: Brilliant Blue G, eltrombopag, tadalafil, valrubicin); **60/83 (72.3%)** Brenk clean (23 flagged, including both fosnetupitant entries); **59/83 (71.1%)** clean on both catalogs.
  - **Top 10 shortlist & positive control:** **8/10** clean on both catalogs, including **lumacaftor (`Pass / Pass`)**; flagged: Brilliant Blue G (PAINS `anil_di_alk_B(251)`; Brenk `Sulfonic_acid_2`, `imine_1`, `quaternary_nitrogen_1`) and atogepant (Brenk `halogenated_ring_1`). Positive control **GA017** (33 HA) passed both (`Pass / Pass`). Among the 7 smaller, higher-LE consensus hits (25–31 HA), 6/7 (including adapalene and canrenone) passed both catalogs; tadalafil triggered PAINS `indol_3yl_alk(461)`.

---

## Repository Structure

### Root Audit Files
- `expected_inputs.json` — SHA-256 checksums for input integrity verification.
- `step0_inspection.json` — Step 0 structural/input inspection summary.
- `deviations.md` — Transparent log of protocol deviations, including neutral-state library docking, fosnetupitant deduplication, the Step 7 → Step 7b audit correction, and Step 8 annotation metadata.

### `scripts/`
| Script | Purpose |
| :--- | :--- |
| `scripts/step0_inspect.py`, `scripts/bdbv_pocket_plddt.py` | Input inspection, receptor pocket alignment, and BDBV AlphaFold pocket pLDDT verification. |
| `scripts/step1_validation.py`, `scripts/step2_controls.py` | GA017 redocking validation (Rule 1) and 17-control cross-species / Rule 2 benchmarking. |
| `scripts/step3_screen.py`, `scripts/step4_triage.py`, `scripts/step4_pose.py` | 2,149-drug Stage 1/2 docking across EBOV/MARV/BDBV, consensus triage, and pose contact checks. |
| `scripts/step5_sudan.py`, `scripts/step5_sudan_fixed.py`, `scripts/step6_pose4.py` | SUDV (`AF-Q5XX07-F1`) screening extension and four-species consensus pose/contact verification. |
| `scripts/step1_overlay.py` | Geometric superposition of EBOV `4IBB` (GA017 / lumacaftor) onto Reston VP35–dsRNA (`3KS8`). |
| `scripts/step7_sensitivity_and_sudv_stage2.py` | SUDV Stage 2 re-docking (`exhaustiveness = 32`) for Top 10 consensus candidates. Its initial pH 7.4 routine is **superseded** by `scripts/step7b_matched_ph74_and_5seed.py` (see `deviations.md`). |
| `scripts/step7b_matched_ph74_and_5seed.py` | Standalone matched-condition (`ETKDGv3 randomSeed = 42`, `MMFF94 maxIters = 200`, `exhaustiveness = 8`) neutral vs. pH 7.4 sensitivity analysis (Top 10 + verified 33-HA GA017) and 5-seed stability evaluation (`seeds = 42, 101, 202, 303, 404`). |
| `scripts/step8_pains_brenk_alerts.py` | Descriptive RDKit `FilterCatalog` PAINS (480 rules) and Brenk (105 rules) structural alert annotation for all 83 consensus entries and verified 33-HA GA017 (read-only on `consensus4.csv`; batch ChEMBL SMILES retrieval with caching). |

### `results/`
- `results/consensus4.csv` — Ranked four-species consensus hits (83 entries; 82 unique parent drugs; SHA-256: `92bfc484f2a76c9dceb734785031e5c697b988cfa7cb12c0ab09f20ecb2f4ef1`).
- `results/stage1_scores.csv`, `results/stage2_scores.csv`, `results/sudan_scores.csv`, `results/consensus.csv`, `results/consensus_ranked.csv`, `results/control_scores.csv` — Raw docking score tables for Stage 1, Stage 2, SUDV, three-species consensus, and 17 controls.
- `results/step1_result.json`, `results/step2_result.json`, `results/step3_result.json`, `results/bdbv_plddt.json`, `results/sudan_result.json`, `results/shortlist_poses.json`, `results/shortlist_poses4.json` — Raw structured JSON outputs for validation, pocket mappings/pLDDT, screening, and pose contacts.
- `results/step1_overlay_metrics.json`, `results/step1_residue_mapping.csv`, `results/step1_close_pairs.csv` — Geometric dsRNA overlay metrics (`3KS8`).
- `results/step7_sensitivity_results.json`, `results/step7_sudv_stage2.csv` — SUDV Stage 2 reproducibility outputs.
- `results/step7_ph74_comparison.csv` — Retained for auditability; explicitly marked **superseded** by `step7b`.
- `results/step7b_matched_and_5seed.json`, `results/step7b_matched_ph74.csv`, `results/step7b_5seed_summary.csv` — Raw outputs from Step 7b (matched-condition pH 7.4 sensitivity and 5-seed stability).
- `results/step8_pains_brenk.csv`, `results/step8_pains_brenk_summary.json` — Descriptive PAINS/Brenk structural alert outputs (annotation only).

### `structures/`
- Receptor structures: `structures/4IBB.pdb`, `structures/4GH9.pdb`, `structures/AF-B8XCM8-F1.pdb`, `structures/AF-Q5XX07-F1.pdb`, `structures/3KS8.pdb`.
- Reference & overlay poses: `structures/ga017_crystal.pdb`, `structures/ga017_top_pose.pdb`, `structures/step1_overlay_GA017_on_3KS8_A.pdb`, `structures/step1_overlay_GA017_on_3KS8_B.pdb`, `structures/step1_overlay_lumacaftor_on_3KS8_A.pdb`, `structures/step1_overlay_lumacaftor_on_3KS8_B.pdb`.

### `figures/`
- `figures/Figure_1.jpeg` — Screening attrition funnel and cross-species control benchmarks (Figure 1).
- `figures/Figure_2.jpeg` — Top-10 cross-species docking heatmap and mean score vs. ligand efficiency across all 83 consensus entries (Figure 2).

---

## Reproducing Post-Screen Robustness & Annotation Analyses

```bash
# Requires Python 3.10+ (Step 8 run on 3.12.16), RDKit (2026.09.3), Meeko, and AutoDock Vina 1.2.7
# Note: When run locally from the working directory, scripts write to step7_output/ and step8_output/;
# outputs are consolidated under results/ in this archival repository.
# Step 8 queries the ChEMBL REST API in batches of 20 if a local smiles_cache.json is not present.
python scripts/step7_sensitivity_and_sudv_stage2.py
python scripts/step7b_matched_ph74_and_5seed.py
python scripts/step8_pains_brenk_alerts.py
```

Note that `results/step7_ph74_comparison.csv` and the initial pH 7.4 routine inside `scripts/step7_sensitivity_and_sudv_stage2.py` are **superseded** by `scripts/step7b_matched_ph74_and_5seed.py`.

---

## AI Assistance & Auditability

AI-assisted tools—**Google Antigravity 2.43.1** (model: `Gemini 4 Helium`; workflow design, Python code generation, and error debugging) and **Claude 20.10192.1** (model: `Claude Sonnet 5.5`; AI-assisted manuscript review, code review, and cross-checking of numerical outputs against raw files)—were used during December 2026–January 2027. All docking calculations were executed locally, and the author made all scientific decisions and independently verified outputs. Cross-checking between AI models can share common blind spots and does not substitute for review by human domain experts.

---

## Scope & Biosecurity Statement

These *in silico* results are strictly hypothesis-generating and require direct biophysical validation (e.g., SPR, ITC, or DSF against purified recombinant VP35 IID proteins). This repository contains only computational virtual screening scripts and data for publicly available approved drugs and viral protein structures; it contains no protocols, sequences, or materials related to pathogen synthesis, culturing, or gain-of-function modification.

---

## Release Notes & Citation

- **v1.0.0** (archived on Zenodo: [10.5281/zenodo.25736033](https://doi.org/10.5281/zenodo.25736033)): Core pipeline (`step0`–`step6`), screening outputs, structures, and initial audit logs.
- **v1.1.0** (upcoming): Adds `scripts/step7b_matched_ph74_and_5seed.py`, `scripts/step8_pains_brenk_alerts.py`, their consolidated outputs in `results/`, manuscript figures (`figures/Figure_1.jpeg`, `figures/Figure_2.jpeg`), updated `README.md`, and updated `deviations.md`; explicitly marks initial Step 7 pH 7.4 outputs (`results/step7_ph74_comparison.csv` and the initial pH 7.4 routine in `scripts/step7_sensitivity_and_sudv_stage2.py`) as **superseded**.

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
