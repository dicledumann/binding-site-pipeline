# Module (d): run_pipeline.py and validate.py — Main workflow and validation

## run_pipeline.py — Integration and reporting

**Purpose:** Runs every complex listed in `config/complexes.csv` through all 3 atom selections (`CA`, `backbone`, `heavy`) × 4 cutoffs (3, 4, 5, 6 Å) = 12 settings, then writes the result tables and figures.

**Settings (top of the file):** `CONFIG_FILE`, `REF_SELECTION` (default `heavy`), `REF_CUTOFF` (default 4.0 Å), `RESULTS_DIR`, `FIGURES_DIR`. The reference setting is the one used for the Jaccard comparison.

**Functions:**
- `empty_to_none(value)` — turns an empty cell of the config file into `None`, so ligand chain and residue number are optional.
- `analyse_complex(row)` — for one complex: loads the structure, finds the ligand, removes water and hetero groups from the protein, and then runs all 12 settings with `select_atoms` and `find_contacts`. Settings with no contact are kept as one row with 0 residues.
- `main()` — runs `analyse_complex` for every complex, builds the tables with `summarize` and `presence_matrix` (module c), and draws the figures with `visualization.py` (module e).

**Output files:**
- `results/contacts_all_settings.csv` — one row per (complex, setting, residue).
- `results/summary_by_setting.csv` — one row per (complex, setting): number of residues, Jaccard index vs reference, median distance, distance range.
- `results/presence_<complex>.csv` — residue × setting table (1 = residue found).
- `figures/presence_<complex>.png`, `residue_counts_vs_cutoff.png`, `jaccard_vs_cutoff.png`, `distance_histogram_reference.png`.

**How to run** (from the repository root): `python src/run_pipeline.py`

## validate.py — Validation of the pipeline

**Purpose:** Checks that the pipeline gives correct results. Run it after `run_pipeline.py`, because Check 2 reads `results/contacts_all_settings.csv`.

**Check 1 — KD-tree vs brute force** (`check_kdtree_vs_bruteforce`)
For all complexes and all 12 settings, the residues found with `NeighborSearch` (KD-tree) are compared with the residues found by `brute_force_residues` (every protein atom against every ligand atom). The two sets must be the same.
Result: **36 / 36** settings identical → `validation/check1_kdtree_vs_bruteforce.csv`.

**Check 2 — pipeline vs original course script** (`check_against_original`)
The original script `validation/original_atom_selection.py` is kept unchanged. For each of the 12 settings of complex3, `run_original_script` runs its code with new values for `DIST` and `ATOM_TYPE` (text replace, then `exec`) and reads the residues it found. These are compared with the pipeline's residues for the same setting. The original script also reports water and hetero groups; these are listed separately (`original_non_protein_hits`) and not counted, because the pipeline keeps amino acids only.
Result: **12 / 12** settings identical for amino acids → `validation/check2_pipeline_vs_original_script.csv`.

**Edge cases and limits:**
- Run both scripts from the repository root, because the paths are relative.
- Check 2 changes the original script by text replace. If the text of `PDB`, `DIST` or `ATOM_TYPE` lines in the original script changes, the replace does nothing and the check would silently use the old values.
- Only complex3 is checked against the original script, because the original script was written for this complex.

**How to run** (from the repository root): `python src/validate.py`
