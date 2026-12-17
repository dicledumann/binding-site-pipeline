# A Python Pipeline for Comparing Protein–Ligand Binding Sites Across Distance Cutoffs and Atom Selections

**INF112 / MBG624 – Python Term Project (Fall 2026) – Group 14**
Altun Tokan · Arda Emrullah Pırtıcı · Dicle Gülsüm Duman · Sude Karaoğlan · Raziye Kartal

## What this project does

A ligand's binding site is usually defined as the protein residues that lie closer to the ligand than a distance cutoff. The result depends on two choices:

1. **which protein atoms** are measured: only C-alpha atoms, backbone atoms (N, CA, C, O), or all heavy atoms
2. **how large the cutoff** is: 3, 4, 5 or 6 Å

This pipeline is built on the course script `atom_selection.py`. It runs every combination (3 atom selections × 4 cutoffs = 12 settings) on several protein–ligand complexes. Each binding site is then compared with a reference setting (all heavy atoms, 4 Å), which shows how much the binding site changes with each choice.

## Repository layout

```
binding-site-pipeline/
├── README.md
├── requirements.txt              Python packages needed
├── config/complexes.csv          which PDB files and ligands to analyse
├── data/                         PDB structures (see "Data" below)
├── src/
│   ├── structure_loading.py      (a) load PDB, find ligand, remove water
│   ├── contacts.py               (b) atom selection + contact detection
│   ├── comparison.py             (c) Jaccard index, shared/unique residues, distance statistics
│   ├── run_pipeline.py           (d) main workflow, writes CSV tables and figures
│   ├── visualization.py          (e) matplotlib figures
│   ├── validate.py               validation (KD-tree vs brute force; pipeline vs original script)
│   ├── compare_with_pdb_site.py  comparison with the binding site recorded in the PDB file (SITE records)
│   └── make_workflow_diagram.py  draws figures/workflow.png
├── validation/
│   ├── original_atom_selection.py    the original course script (unchanged)
│   ├── original_script_output_CA_4A.txt  raw output of the original script on complex3
│   ├── check1_kdtree_vs_bruteforce.csv
│   └── check2_pipeline_vs_original_script.csv
├── results/                      CSV output tables
├── figures/                      PNG figures
├── docs/                         short notes for each module
│   ├── module_structure_loading.md   (a) structure loading
│   ├── module_contacts.md            (b) atom selection + contact detection
│   ├── module_comparison.md          (c) Jaccard index and distance statistics
│   ├── module_run_pipeline.md        (d) run_pipeline.py and validate.py
│   └── module_visualization.md       (e) figures
└── tests/
    ├── test_synthetic.py             test on a small hand-built structure with known distances
    └── test_contacts_edge_cases.py   edge cases of contact detection (cutoff limit, empty input, hydrogens)
```

## Data

| ID | Protein | Ligand | Resolution | Source |
|---|---|---|---|---|
| complex3 | JAK2 kinase domain | 7GX (indazole inhibitor) | 2.30 Å | [RCSB PDB 5TQ5](https://www.rcsb.org/structure/5TQ5) saved as `complex3.pdb`; Jones et al., *J. Med. Chem.* 60, 767 (2017) |
| 5TQ4 | JAK2 kinase domain | 7GY, an indazole carboxamide closely related to 7GX | 2.30 Å | [RCSB PDB 5TQ4](https://www.rcsb.org/structure/5TQ4); Jones et al., *J. Med. Chem.* 60, 767 (2017) |
| 1HSG | HIV-1 protease (homodimer, chains A and B) | MK1 (indinavir) | 2.00 Å | [RCSB PDB 1HSG](https://www.rcsb.org/structure/1HSG); Chen et al., *J. Biol. Chem.* 269, 26344 (1994) |

The PDB files are in `data/`. They can also be downloaded again from `https://files.rcsb.org/download/<ID>.pdb`.

## Method and formulas

**1. Structure loading** (`Bio.PDB.PDBParser`). Only the first model is used. Each residue is classified by its Biopython hetero flag: `" "` marks an amino acid, `"W"` marks water and `"H_xxx"` marks a hetero group. Only amino acids are kept as protein, so water, ions and other ligands are removed. The ligand is found by its residue name. Its hydrogens are removed.

**2. Atom selection**

| Selection | Atoms used |
|---|---|
| `CA` | C-alpha only |
| `backbone` | N, CA, C, O |
| `heavy` | all non-hydrogen atoms |

**3. Contact detection.** `Bio.PDB.NeighborSearch` builds a KD-tree of the selected protein atoms. For each ligand atom it returns the protein atoms within the cutoff r, so the program does not need to compare every atom pair. A residue is part of the binding site if at least one selected atom satisfies

$$d(a, l) = \sqrt{(x_a-x_l)^2 + (y_a-y_l)^2 + (z_a-z_l)^2} \le r$$

for some ligand atom *l*. For every residue that is found, the minimum distance $d_{min} = \min_{a,l} d(a,l)$ is computed with `numpy.linalg.norm`.

**4. Comparison.** Let *A* be the residue set of a setting and *R* the residue set of the reference setting (heavy, 4 Å). The Jaccard index is

$$J(A, R) = \frac{|A \cap R|}{|A \cup R|}$$

It is computed with Python set operations (`intersection`, `union`, `difference`). J = 1 means the two binding sites are identical; J = 0 means they share no residue. The summary also lists the residues shared with the reference and the residues found only in one of the two sets. It also gives the median (`numpy.median`) and range (`numpy.ptp` = max − min) of the minimum distances.

**5. Validation**
- *Check 1*: for every complex and every setting, the KD-tree result is compared with a brute-force search that checks every protein atom against every ligand atom.
- *Check 2*: the unchanged original script (`validation/original_atom_selection.py`) is run on `complex3.pdb` for every setting. Its residues are compared with the pipeline's residues. The script's own default setting is C-alpha, 4 Å.
- `tests/test_synthetic.py`: a hand-built structure with known distances.

**6. Comparison with the PDB's own binding-site definition.** Many PDB files contain `SITE` records that list the residues around each ligand; these residues were chosen by the PDB's software. `compare_with_pdb_site.py` reads these records with `open()` / `readlines()` and fixed PDB column positions. It then computes the Jaccard index between each of our 12 settings and the SITE residues (water is excluded).

## How to run

```bash
pip install -r requirements.txt
python src/run_pipeline.py            # 12 settings for every complex -> results/ and figures/
python src/validate.py                # validation checks -> validation/
python src/compare_with_pdb_site.py   # comparison with PDB SITE records -> results/, figures/
python src/make_workflow_diagram.py   # figures/workflow.png
python tests/test_synthetic.py        # small sanity test
```

Run the commands from the repository root. To analyse another complex, add a row to `config/complexes.csv` (`complex_id, pdb_file, ligand_resname, ligand_chain, ligand_resnum`). The chain and residue number may be left empty. Change the reference setting with `REF_SELECTION` / `REF_CUTOFF` at the top of `src/run_pipeline.py`.

## Output files

| File | Content |
|---|---|
| `results/contacts_all_settings.csv` | one row per complex × setting × residue: residue, minimum distance, closest atom pair |
| `results/summary_by_setting.csv` | one row per complex × setting: residue count, Jaccard vs reference, shared/unique residues, median and range of distances |
| `results/presence_<ID>.csv` | residue × setting table (1 = residue in binding site) |
| `figures/residue_counts_vs_cutoff.png` | binding-site size vs cutoff |
| `figures/jaccard_vs_cutoff.png` | similarity to the reference vs cutoff |
| `figures/distance_histogram_reference.png` | distribution of residue–ligand distances at the reference setting |
| `figures/presence_<ID>.png` | which residues appear in which setting |
| `results/pdb_site_comparison.csv`, `figures/jaccard_vs_pdb_site.png` | agreement of every setting with the PDB SITE record |
| `figures/workflow.png` | workflow diagram |
| `validation/*.csv`, `validation/original_script_output_CA_4A.txt` | validation results and the raw output of the original script |

## Main results

Number of binding-site residues (Jaccard index vs. heavy 4 Å in brackets):

| Complex | Selection | 3 Å | 4 Å | 5 Å | 6 Å |
|---|---|---|---|---|---|
| complex3 (JAK2 + 7GX) | C-alpha | 0 (0.00) | 6 (0.35) | 12 (0.61) | 17 (0.62) |
| | backbone | 2 (0.12) | 9 (0.53) | 16 (0.65) | 21 (0.58) |
| | heavy | 3 (0.18) | **17 (1.00)** | 21 (0.81) | 26 (0.65) |
| 5TQ4 (JAK2 + 7GY) | C-alpha | 0 (0.00) | 1 (0.10) | 8 (0.38) | 15 (0.47) |
| | backbone | 1 (0.10) | 4 (0.40) | 12 (0.38) | 19 (0.38) |
| | heavy | 2 (0.20) | **10 (1.00)** | 19 (0.53) | 23 (0.43) |
| 1HSG (HIV-1 protease + indinavir) | C-alpha | 0 (0.00) | 4 (0.15) | 11 (0.37) | 25 (0.70) |
| | backbone | 0 (0.00) | 9 (0.35) | 17 (0.43) | 28 (0.64) |
| | heavy | 2 (0.08) | **26 (1.00)** | 33 (0.79) | 40 (0.65) |

- The binding site grows from 0–3 residues at 3 Å to 15–40 residues at 6 Å. At a fixed cutoff of 4 Å, switching from C-alpha to all heavy atoms enlarges it 3–10-fold, so the atom selection matters as much as the cutoff. The course script's default (C-alpha, 4 Å) recovers only 10–35 % of the heavy-atom 4 Å site.
- At the narrowest setting (heavy, 3 Å) only the key polar contacts remain: the JAK2 hinge (Glu930 O, Leu932 N) and Glu898 for 7GX/7GY, and the two catalytic aspartates (Asp25 of chains A and B) for indinavir.
- Heavy 4 Å contains all residues of the PDB SITE record in all three complexes.
- Validation: the KD-tree search agrees with brute force in 36/36 cases. The pipeline also agrees with the original script in 12/12 settings for amino-acid residues. The original script additionally counts water molecules (HOH 4119, HOH 4103) as binding-site "residues" in its backbone/heavy modes, which the pipeline removes on purpose.

## Python packages

| Package | Used for |
|---|---|
| `biopython` (`Bio.PDB`) | reading PDB files, KD-tree neighbour search |
| `numpy` | Euclidean distance (`linalg.norm`), `median`, `ptp` | 
| `pandas` | tables, `groupby`, `read_csv`, `to_csv` | 
| `matplotlib` | figures (`subplots`, `plot`, `hist`, `imshow`, `savefig`) |

The only standard-library module used is `os`, for creating output folders.
