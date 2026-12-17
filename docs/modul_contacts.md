# Module (b): contacts.py — Atom selection and contact detection

**Purpose:** Finds the protein atoms of the chosen selection (C-alpha, backbone or all heavy atoms) that lie within a given distance (3, 4, 5 or 6 Å) of the ligand, and returns the residues they belong to as the binding site.

**Functions:**
- `is_selected(atom, selection)` — checks whether an atom belongs to the selection. Hydrogens are always excluded.
- `select_atoms(residues, selection)` — lists all protein atoms that belong to the selection.
- `find_contacts(protein_atoms, ligand_atoms, cutoff, selection)` — finds the residues within the cutoff with `NeighborSearch` (KD-tree) and records the minimum distance and the closest atom pair for each.
- `min_distance(...)` — the smallest Euclidean distance between two groups of atoms: d = √((x₁−x₂)² + (y₁−y₂)² + (z₁−z₂)²), computed with `numpy.linalg.norm`.
- `brute_force_residues(...)` — a slow but simple method used for validation: it compares every protein atom with every ligand atom. It must give the same result as the KD-tree search (identical in 36/36 cases).

**Why a KD-tree?** For complex3, 2,370 heavy atoms × 28 ligand atoms ≈ 66,000 distance calculations would be needed. A KD-tree divides the atoms into regions of space, so only the nearby atoms are checked for each ligand atom.

**Edge cases** (`tests/test_contacts_edge_cases.py`): an atom exactly at the cutoff distance counts as a contact (d ≤ cutoff); an empty atom list returns an empty result instead of an error; hydrogens are never selected.
