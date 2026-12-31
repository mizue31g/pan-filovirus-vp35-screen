# Deviations Log

Single authoritative log of every departure from the pipeline protocol or prior docking conditions, with reason and date.

## Known / Pre-registered Items

| Date (UTC) | Step | Item | Status | Reason / Source |
|---|---|---|---|---|
| 2026-12-19 | Step 2 (MD) | Ligand protonation state changed from neutral docking form to -1 carboxylate | Applies (planned for Step 2) | At pH 7.4, lumacaftor carboxylic acid is deprotonated (pKa 2.51 and 4.28; source: Orkambi product information). GA017 (CCD 1DK) also carries a carboxylic acid and is prepared in its -1 carboxylate form for consistency. |
| 2026-12-19 | Step 2 (MD) | Histidine renaming to Amber names (`HID` / `HIE` / `HIP`) | Applies (planned for Step 2) | Required by AmberTools `tleap` based on PDBFixer pH 7.4 protonation (`HD1` only -> `HID`, `HE2` only -> `HIE`, both -> `HIP`). |
| 2026-12-19 | Step 0/2 | Selenomethionine (`MSE`) treated as `MET` | Does not apply (Step 0 confirmed) | Zero `MSE` residues found in `4IBB.pdb` or `3KS8.pdb` (`step0_inspection.json`). |
| 2026-12-19 | Step 2 (MD) | PDBFixer-built internal missing residues | Pending Step 2 receptor prep | Any internal missing residue rebuilt by PDBFixer deviates from the docking receptor and will be logged here. |
| 2026-12-19 | Step 2 (MD) | Ligand pose heavy-atom bond length outside 1.15–1.60 Å | Pending Step 2 ligand prep | Logged if docking coordinates have a distorted bond length with an unambiguous template match. |
| 2026-12-19 | Step 2 (MD) | Ligand dissociation event during MD | Pending Colab MD analysis | Logged if ligand–protein minimum distance jumps >3 Å at 10 ps spacing and remains >8 Å afterwards. |

## Step 7 / Step 7b: SUDV Stage 2, GA017 SMILES Correction, Matched-Condition pH 7.4, and 5-Seed Stability (2026-12-31)

- **SUDV Stage 2 Scope (`step7_sensitivity_and_sudv_stage2.py`):**
  - Whereas EBOV, MARV, and BDBV underwent top-100 Stage 2 re-docking (`exhaustiveness = 32`), SUDV Stage 2 re-docking (`exhaustiveness = 32`) was executed for all top-10 consensus candidates (`ΔSUDV = −0.189 to +0.203 kcal/mol`; lumacaftor `ΔSUDV = −0.093 kcal/mol`). Lower-ranked SUDV consensus entries (ranks 11–83) were not re-docked at `exhaustiveness = 32`.

- **Step 7 Draft Bug & Preparation Confounding Correction (`step7b_matched_ph74_and_5seed.py`):**
  - **Root cause of discrepancy in early draft:** An initial draft of `step7_sensitivity_and_sudv_stage2.py` contained an erroneous truncated placeholder SMILES (`OC(=O)c1cc(O)c2c(c1)sc1ccccc12`, 14 heavy atoms) for the positive control GA017 instead of the crystallographic CCD `1DK` structure (33 heavy atoms), and used `MMFFOptimizeMolecule(maxIters=500)` rather than the Stage 1 setting (`maxIters=200`). Comparing Step 7 pH 7.4 scores against Stage 1 neutral scores also risked confounding protonation effects with ligand-preparation differences.
  - **Impact scope:** Neither issue affected Stage 1 (`step3_screen.py`, `step5_sudan_fixed.py`), Stage 2 screening results, or the Top 10 consensus ranking.
  - **Corrective action:** A standalone script (`step7b_matched_ph74_and_5seed.py`) was executed using the verified crystallographic GA017 SMILES (CCD `1DK`, 33 heavy atoms, asserted in code) and strictly matched ligand preparation (`Chem.GetMolFrags` salt stripping, `rdMolStandardize.Uncharger`, `ETKDGv3`, `MMFF94 maxIters=200`, `Meeko PDBQT`, `exhaustiveness=8`) for both neutral and RDKit SMARTS-derived pH 7.4 states (`seed=42`).
  - **Verification:** Neutral top-10 controls (`q = 0`: midostaurin, ubrogepant, atogepant) showed exact `Δ = 0.00 kcal/mol` across all four receptors, confirming zero preparation confounding. Deprotonated GA017 (`q = −1`) was essentially unchanged (mean `−6.78 → −6.80 kcal/mol`; per-species `Δ = −0.21 to +0.19 kcal/mol`), and deprotonated lumacaftor (`q = −1`) maintained a four-species mean of `−8.18 kcal/mol` (vs. `−8.20 kcal/mol` matched neutral). All 10 top-ranked candidates remained beyond the Stage 1 top-10% thresholds across all four receptors at pH 7.4.

- **5-Seed Stochastic Stability Analysis (`step7b_matched_ph74_and_5seed.py`):**
  - All top-10 consensus candidates were re-docked across five random seeds (`42, 101, 202, 303, 404`; `exhaustiveness=8`) under matched neutral preparation. All 200/200 runs passed the Stage 1 top-10% thresholds; four-species mean score SDs were `0.01–0.08 kcal/mol` (lumacaftor `−8.17 ± 0.02 kcal/mol`, mean-score rank `7–7`).
  - Archived outputs: `step7_output/step7b_matched_and_5seed.json`, `step7_output/step7b_matched_ph74.csv`, `step7_output/step7b_5seed_summary.csv`.
