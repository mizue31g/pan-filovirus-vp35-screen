# Deviations Log

Single authoritative log of every departure from the pipeline protocol or prior docking conditions, with reason and date. In this archival repository, scripts are consolidated under `scripts/`, outputs under `results/`, and structures under `structures/`.

## Known / Pre-registered Items (Step 0 / Step 2 MD)

| Date (UTC) | Step | Item | Status | Reason / Source |
|---|---|---|---|---|
| 2026-12-19 | Step 2 (MD) | Ligand protonation state changed from neutral docking form to -1 carboxylate | Applies (planned for Step 2) | At pH 7.4, lumacaftor carboxylic acid is deprotonated (pKa 2.51 and 4.28; source: Orkambi product information). GA017 (CCD 1DK) also carries a carboxylic acid and is prepared in its -1 carboxylate form for consistency. |
| 2026-12-19 | Step 2 (MD) | Histidine renaming to Amber names (`HID` / `HIE` / `HIP`) | Applies (planned for Step 2) | Required by AmberTools `tleap` based on PDBFixer pH 7.4 protonation (`HD1` only -> `HID`, `HE2` only -> `HIE`, both -> `HIP`). |
| 2026-12-19 | Step 0/2 | Selenomethionine (`MSE`) treated as `MET` | Does not apply (Step 0 confirmed) | Zero `MSE` residues found in `structures/4IBB.pdb` or `structures/3KS8.pdb` (`step0_inspection.json`). |
| 2026-12-19 | Step 2 (MD) | PDBFixer-built internal missing residues | Pending Step 2 receptor prep | Any internal missing residue rebuilt by PDBFixer deviates from the docking receptor and will be logged here. |
| 2026-12-19 | Step 2 (MD) | Ligand pose heavy-atom bond length outside 1.15–1.60 Å | Pending Step 2 ligand prep | Logged if docking coordinates have a distorted bond length with an unambiguous template match. |
| 2026-12-19 | Step 2 (MD) | Ligand dissociation event during MD | Pending Colab MD analysis | Logged if ligand–protein minimum distance jumps >3 Å at 10 ps spacing and remains >8 Å afterwards. |

## Stage 1 / Stage 2 Screening Deviations & Exceptions (December 2026)

| Period | Step | Item | Status | Impact / Handling |
|---|---|---|---|---|
| Dec 2026 | Stage 1 (`scripts/step3_screen.py`, `scripts/step5_sudan_fixed.py`) | Full 2,149-compound library docked in neutral standardized forms (no pH 7.4 protonation assignment) | Applied uniformly to library & Rule 2 runs | Targeted post-hoc matched-condition pH 7.4 sensitivity was run for Top 10 + GA017 (`step7b`); full-library pH 7.4 re-docking is deferred to `v2`. |
| Dec 2026 | Stage 1 (`scripts/step3_screen.py`) | `ETKDGv3` conformer-embedding random seed not fixed | Documented | Accounts for conformer-preparation shifts (up to `0.16 kcal/mol` in four-species mean score across the top 10, e.g., zavegepant `−8.40` vs. `−8.24 kcal/mol`; lumacaftor `−8.17` vs. `−8.20 kcal/mol`) relative to `step7b` fresh conformers generated with fixed `randomSeed=42`. Multi-conformer evaluation deferred to `v2`. |
| Dec 2026 | Library Prep | Duplicate standardized forms of fosnetupitant (`CHEMBL3989917`, rank 29; `CHEMBL3989919`, rank 52) survived automated deduplication | Retained in `N = 2,149` distribution | Reported transparently as 83 consensus entries representing 82 unique parent drugs (`results/consensus4.csv`). |
| Dec 2026 | Control Benchmark | Cross-species control runs used `exhaustiveness = 16`, whereas Stage 1 library & Rule 2 EBOV percentile runs used `exhaustiveness = 8` | Documented | Rule 2 percentiles were recomputed at `exhaustiveness = 8` to match Stage 1; Panel B cross-species control points (`exhaustiveness = 16`) are noted in the Figure 1 caption. |
| Dec 2026 | Rule 2 | 7 of 9 co-crystallized EBOV VP35 binders ranked in the top 25% of the library (`EF10% = 2.22`, `EF25% = 3.11`) | Target not fully met (9/9 expected) | Two smaller fragment-like binders scored outside the top 25% due to raw Vina score size dependence; reported as partial enrichment failure. |
| Dec 2026 | Stage 2 (MARV) | Irinotecan (`CHEMBL481`, Stage 1 rank 27) produced a steric clash artifact (`+17.8 kcal/mol`) in MARV Stage 2 re-docking | Flagged outlier | Retained in the Stage 1 consensus pool per pre-specified rules; flagged as a sampling instability outlier. |

## Post-Hoc Step 7 / Step 7b: SUDV Stage 2, GA017 Correction, Matched pH 7.4, and 5-Seed Stability (2026-12-31; reconciled 2027-01-02)

- **Post-hoc classification:** All Step 7, Step 7b, Step 8, and LE-based exploratory prioritization analyses were added after observing the 83-entry consensus results and were not part of pre-specified Rules 1–4.

- **SUDV Stage 2 Scope (`scripts/step7_sensitivity_and_sudv_stage2.py`):**
  - Whereas EBOV, MARV, and BDBV underwent top-100 Stage 2 re-docking (`exhaustiveness = 32`), SUDV Stage 2 re-docking (`exhaustiveness = 32`) was executed for all top-10 consensus candidates (`ΔSUDV = −0.189 to +0.203 kcal/mol`; lumacaftor `ΔSUDV = −0.093 kcal/mol`). Lower-ranked SUDV consensus entries (ranks 11–83) were not re-docked at `exhaustiveness = 32`.
  - Archived SUDV Stage 2 outputs: `results/step7_sensitivity_results.json`, `results/step7_sudv_stage2.csv`.

- **Superseded Initial Step 7 pH 7.4 Draft & Corrective Action (`scripts/step7b_matched_ph74_and_5seed.py`):**
  - **Superseded files:** Initial Step 7 pH 7.4 outputs (`results/step7_ph74_comparison.csv` and the initial pH 7.4 routine inside `scripts/step7_sensitivity_and_sudv_stage2.py`) remain archived for auditability but are explicitly marked **superseded** by `scripts/step7b_matched_ph74_and_5seed.py`.
  - **Root cause of discrepancy in early draft:** An initial draft of `step7_sensitivity_and_sudv_stage2.py` contained an erroneous truncated placeholder SMILES (`OC(=O)c1cc(O)c2c(c1)sc1ccccc12`, 14 heavy atoms) for positive control GA017 instead of the crystallographic CCD `1DK` structure (33 heavy atoms), and used `MMFFOptimizeMolecule(maxIters=500)` rather than the Stage 1 setting (`maxIters=200`). Comparing Step 7 pH 7.4 scores against Stage 1 neutral scores also risked confounding protonation effects with ligand-preparation differences.
  - **Impact scope:** Neither issue affected Stage 1 (`scripts/step3_screen.py`, `scripts/step5_sudan_fixed.py`), Stage 2 screening results, or the Top 10 consensus ranking.
  - **Corrective action:** A standalone script (`scripts/step7b_matched_ph74_and_5seed.py`) was executed using the verified crystallographic GA017 SMILES (CCD `1DK`, 33 heavy atoms, asserted in code) and strictly matched ligand preparation (`Chem.GetMolFrags` salt stripping, `rdMolStandardize.Uncharger`, fresh `ETKDGv3` with fixed `randomSeed=42`, `MMFF94 maxIters=200`, `Meeko PDBQT`, `exhaustiveness=8`) for both neutral and RDKit SMARTS-derived pH 7.4 states (`seed=42`).
  - **Verification & findings:**
    - Neutral top-10 controls (`q = 0`: midostaurin, ubrogepant, atogepant) yielded identical scores across both runs (`Δ = 0.00 kcal/mol` across all four receptors), confirming deterministic reproducibility under identical preparation (not proof of zero preparation confounding).
    - Deprotonated GA017 (`q = −1`, 33 HA) was essentially unchanged (mean `−6.78 → −6.80 kcal/mol`; per-species `Δ = −0.21 to +0.19 kcal/mol`).
    - Deprotonated lumacaftor (`q = −1`, 33 HA) maintained a four-species mean of `−8.18 kcal/mol` (vs. `−8.20 kcal/mol` matched neutral).
    - Protonated ergotamine (`q = +1`) weakened across all four receptors (mean `−8.52 → −7.81 kcal/mol`, ~0.7 kcal/mol shift; EBOV `Δ = +1.10 kcal/mol`), indicating that relative rankings in a basic-amine-rich library can shift upon protonation and motivating full-library pH 7.4 re-docking in `v2`.
    - All 10 top-ranked candidates remained beyond the Stage 1 top-10% thresholds across all four receptors at pH 7.4.

- **5-Seed Stochastic Stability Analysis (`scripts/step7b_matched_ph74_and_5seed.py`):**
  - All top-10 consensus candidates were re-docked across five random seeds (`42, 101, 202, 303, 404`; `exhaustiveness=8`) under matched neutral preparation (`ETKDGv3 randomSeed=42`). All 200/200 runs passed the Stage 1 top-10% thresholds. Vina stochastic search noise across seeds was small (four-species mean score SDs `0.01–0.08 kcal/mol`; lumacaftor `−8.17 ± 0.02 kcal/mol`, ranked 7th by four-species mean score in all five seeds), whereas conformer-preparation variation between Stage 1 and `step7b` matched neutral was larger (up to `0.16 kcal/mol` in four-species mean score).
  - Archived outputs: `results/step7b_matched_and_5seed.json`, `results/step7b_matched_ph74.csv`, `results/step7b_5seed_summary.csv`.

## Post-Hoc Step 8 & `v1.1.0` Release Synchronization (2027-01-02)

### Step 8: Descriptive PAINS / Brenk Structural Alerts (`scripts/step8_pains_brenk_alerts.py`)
- **Timestamp (UTC):** `2027-01-02T01:05:05.851858+00:00`
- **Environment:** Python `3.12.16`, RDKit `2026.09.3` (`FilterCatalog`: PAINS = 480 rules, BRENK = 105 rules)
- **Input:** `results/consensus4.csv` (83 entries; SHA-256: `92bfc484f2a76c9dceb734785031e5c697b988cfa7cb12c0ab09f20ecb2f4ef1`)
- **Nature:** Descriptive orthogonal annotation only; no consensus rankings or exclusions were modified. Identical salt stripping and uncharging were applied prior to catalog matching, with an assertion enforcing `GA017_1DK` = 33 heavy atoms.
- **API retrieval note:** Single-request ChEMBL lookups initially hit read timeouts on `CHEMBL603` and `CHEMBL3188267`. The script was updated to batch ChEMBL SMILES retrieval (`batch size = 20`, `timeout = 60s`), reusing 29 cached SMILES from the local `smiles_cache.json` and fetching the remaining 54 in three batches (20/20, 20/20, 14/14).
- **Summary results:** PAINS clean 79/83 (95.2%; 4 flagged: Brilliant Blue G, eltrombopag, tadalafil, valrubicin); Brenk clean 60/83 (72.3%; 23 flagged, including both fosnetupitant entries); both clean 59/83 (71.1%). Top 10: 8/10 clean on both catalogs, including lumacaftor (`Pass / Pass`); flagged: Brilliant Blue G (`anil_di_alk_B(251)`; `Sulfonic_acid_2; imine_1; quaternary_nitrogen_1`) and atogepant (`halogenated_ring_1`). Higher-LE smaller consensus hits (7 entries, 25–31 HA): 6/7 clean on both catalogs (tadalafil flagged PAINS `indol_3yl_alk(461)`). Positive control GA017 (33 HA): `Pass / Pass`.
- **Archived outputs:** `results/step8_pains_brenk.csv`, `results/step8_pains_brenk_summary.json`.

### Manuscript & Audit Alignment Notes (`v1.1.0`)
- **GA017 LE baseline alignment:** Comparisons against lumacaftor (33 HA, LE = `0.248`) use matched-condition GA017 (33 HA, neutral mean `−6.78 kcal/mol`, LE = `0.205`; pH 7.4 mean `−6.80 kcal/mol`, LE = `0.206`). The crystallographic-coordinate control run mean LE (`0.194`) is retained explicitly for comparison.
- **Rule 4 scope:** The ~1 kcal/mol scoring error margin leaves not only the top-10 shortlist (span `0.60 kcal/mol`) but also much of the broader 83-entry consensus pool unresolved by docking score alone (e.g., rank-44 canrenone `−7.34` vs. lumacaftor `−8.17 kcal/mol`, `Δ = 0.83 kcal/mol`; rank-18 adapalene `−7.75` vs. lumacaftor, `Δ = 0.42 kcal/mol`; atogepant `−7.87` vs. canrenone, `Δ = 0.53 kcal/mol`).
- **EBOV `4IBB` lumacaftor contact verification:** In docked EBOV `4IBB` poses, one carboxylic acid/carboxylate oxygen of lumacaftor lies `3.23 Å` (Stage 1 neutral), `3.21 Å` (Stage 2 neutral), and `3.23 Å` (`step7b` pH 7.4 deprotonated) from `LYS248:NZ` (second oxygen `4.89–5.15 Å`; dioxole oxygens `14.5–16.6 Å`; `LYS251:NZ` `>11.6 Å`), while a ligand carbon atom approaches `ASP302:O` (`3.35 Å` in Stage 1). Geometric proximity in rigid docking is explicitly noted as not establishing an energetically favorable salt bridge.
- **SUDV UniProt verification:** Confirmed `Q5XX07` is a UniProtKB reviewed, full-length `329 aa` entry (strain Human/Uganda/Gulu/2000; not a fragment).
- **AI-assisted tools record:** Google Antigravity `2.43.1` (model: `Gemini 4 Helium`; workflow design, script generation, debugging) and Claude `20.10192.1` (model: `Claude Sonnet 5.5`; AI-assisted manuscript review, code review, output cross-checking), used December 2026–January 2027. Cross-checking between AI models can share common blind spots and does not substitute for review by human domain experts.

### Items Deferred to Future Work (`v2`)
- Full-library pH 7.4 re-docking (all 2,149 compounds) with dedicated pKa prediction and physics-based electrostatic scoring.
- Multi-conformer ensemble sensitivity per ligand (separating preparation variance from Vina search noise).
- Property-matched decoy benchmarking (ROC-AUC / BEDROC with bootstrap CIs) and size-stratified null permutation model for the 83-entry consensus count.
- Cross-species pose RMSD / contact-fingerprint comparisons and EBOV pose overlay figure.
- Stage 2 (`exhaustiveness = 32`) re-docking for SUDV ranks 11–83.
- Externally timestamped two-stage pre-specification (`protocol_v2`) prior to MD/MM-GBSA calibration and production runs.
