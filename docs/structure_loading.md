#Structure Loading and Ligand Selection

- `src/structure_loading.py` reads PDB structures using Biopython's `PDBParser`.
- The module selects the first model from each structure.
- It finds the ligand by residue name and, optionally, by chain and residue number.
- Hydrogen and deuterium atoms are excluded from the ligand atom selection.
- Standard protein residues are identified by a blank hetero flag.
- Water and other hetero groups are excluded from the protein residue selection.
- In 5TQ4, PTR residues 1007 and 1008 are in chain A.
- Our PyMOL check found no PTR atoms within 6 Å of ligand 7GY.
- Therefore, excluding these PTR residues does not affect the tested 3–6 Å contact analysis for 5TQ4.
