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
