# Pan-Filovirus VP35 IID Virtual Screening Pipeline
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25736033.svg)](https://doi.org/10.5281/zenodo.25736033)

[![ORCID](https://img.shields.io/badge/ORCID-0009--0001--9685--0952-brightgreen.svg)](https://orcid.org/0009-0001-9685-0952)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

**Author:** Nobuhisa Mizue (Independent Researcher, Tokyo, Japan)  
**Preprint:** *An Auditable, AI-Agent-Assisted In Silico Screen for Pan-Filovirus VP35 Interferon-Inhibitory Domain Inhibitors Across Ebola, Marburg, Bundibugyo, and Sudan Viruses* (bioRxiv, forthcoming)

---

## Overview

This repository contains the complete, auditable *in silico* drug-repurposing pipeline, scripts, structural inputs, raw scoring outputs, and protocol deviation logs for screening 2,149 standardized approved drugs (ChEMBL `max_phase=4`) against the Viral Protein 35 (VP35) Interferon-Inhibitory Domain (IID) across four filoviruses:

* **Ebola virus (EBOV):** X-ray crystal structure (PDB `4IBB`, chain A; co-crystallized with GA017 / CCD `1DK`)
* **Marburg virus (MARV):** X-ray crystal structure (PDB `4GH9`, apo RBD)
* **Bundibugyo virus (BDBV):** AlphaFold model (`AF-B8XCM8-F1`; pocket mean pLDDT 91.8)
* **Sudan virus (SUDV):** AlphaFold model (`AF-Q5XX07-F1`; pocket mean pLDDT 92.1)

### Key Findings
* **Setup Validation:** Redocking of GA017 into EBOV VP35 (`4IBB`) achieved a heavy-atom RMSD of **0.81 Å** (−6.53 kcal/mol; pass criterion ≤ 2.0 Å).
* **Cross-Species Consensus:** Out of 2,149 approved drugs scored in all four receptors (AutoDock Vina 1.2.7, 22 Å grid box, `seed=42`), **83 consensus entries** ranked in the top 10% of every species.
* **Top-10 Standout:** **Lumacaftor** (`CHEMBL2103870`, Rank 10 by worst cross-species percentile: 1.58%, mean score −8.17 kcal/mol) emerged as the smallest (MW 452.4 Da, 33 heavy atoms) and most ligand-efficient (**LE = 0.248**) candidate in the top 10.
* **Geometric dsRNA Overlay:** Superposition onto the Reston VP35–dsRNA complex (PDB `3KS8`) showed zero van der Waals overlap between lumacaftor and dsRNA (minimum distance **10.30 Å** in protomer A; **14.73 Å** in protomer B), consistent with first-basic-patch (FBP)-side action.

> **Disclaimer:** These *in silico* docking results are strictly hypothesis-generating and do not constitute evidence of antiviral efficacy. Experimental biophysical validation (e.g., SPR, ITC, or DSF with purified recombinant VP35 IID) is required to test or falsify these predictions.

---

## Repository Structure

```text
.
├── README.md
├── deviations.md                  # Authoritative protocol deviations log
├── expected_inputs.json           # SHA-256 checksums for input structural files
├── scripts/                       # Modular Python pipeline scripts
│   ├── step0_inspect.py           # Input structure inspection & checksums
│   ├── step1_validation.py        # GA017 redocking & pocket definition
│   ├── step1_overlay.py           # Geometric overlay on Reston VP35-dsRNA (3KS8)
│   ├── bdbv_pocket_plddt.py       # AlphaFold pocket pLDDT quality audit
│   ├── step2_controls.py          # 17 positive/negative control benchmarks
│   ├── step3_screen.py            # 3-virus ChEMBL library docking (Stage 1 & 2)
│   ├── step4_triage.py            # Consensus filtering & ranking
│   ├── step4_pose.py              # 3-virus pose contact & clash inspection
│   ├── step5_sudan_fixed.py       # 4th species (SUDV) extension & 4-species ranking
│   └── step6_pose4.py             # 4-species top-10 pose verification
├── data/
│   ├── step0_inspection.json
│   ├── bdbv_plddt.json
│   ├── step1_result.json
│   ├── step1_overlay_metrics.json
│   ├── step1_residue_mapping.csv
│   ├── step1_close_pairs.csv
│   ├── control_scores.csv
│   ├── step2_result.json
│   ├── step3_result.json
│   ├── sudan_result.json
│   ├── consensus4.csv             # Full 83-compound 4-species consensus table
│   └── shortlist_poses4.json      # Top-10 pose contact & clash metrics
├── structures/                    # Reference receptors & key overlay PDBs
│   ├── 4IBB.pdb
│   ├── 4GH9.pdb
│   ├── 3KS8.pdb
│   ├── AF-B8XCM8-F1.pdb
│   ├── AF-Q5XX07-F1.pdb
│   ├── step1_overlay_GA017_on_3KS8_A.pdb
│   ├── step1_overlay_GA017_on_3KS8_B.pdb
│   ├── step1_overlay_lumacaftor_on_3KS8_A.pdb
│   └── step1_overlay_lumacaftor_on_3KS8_B.pdb
└── figures/                       # Publication-ready 300 DPI figures
    ├── fig1_screening_funnel_and_controls.png
    └── fig2_top10_cross_species_and_le.png
```

*(Note: To keep repository size lightweight, the ~8,600 raw `.pdbqt` docking pose files and local `.venv` / Vina binaries are excluded from version control; all scores can be reproduced deterministically from the scripts using `seed = 42`.)*

---

## Reproducibility & Environment

* **Docking Engine:** AutoDock Vina 1.2.7
* **Python:** Python 3.12 (`biopython`, `rdkit`, `meeko`, `numpy`, `pandas`, `matplotlib`)
* **Random Seed:** `42` (fixed across all docking runs)

To verify input structure integrity before running scripts, compare local PDB files against the SHA-256 hashes recorded in `expected_inputs.json`.

---

## Declarations

* **Use of AI Tools:** AI agents assisted with workflow design, Python script generation, error tracing, and numerical auditing against raw JSON/CSV outputs. All docking calculations were executed locally, and the human author independently verified all results, tables, and scientific interpretations.
* **Biosecurity Statement:** This repository contains *in silico* structure-based virtual screening scripts and data for approved small-molecule therapeutic repurposing against publicly available viral protein structures. It contains no protocols, sequences, or information related to pathogen synthesis, culturing, or gain-of-function modification.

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

