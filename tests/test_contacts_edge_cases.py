"""
Edge-case tests for src/contacts.py (module b).

1. An atom EXACTLY at the cutoff distance counts as a contact (d <= cutoff),
   and the KD-tree search and the brute-force search agree on it.
2. An atom just beyond the cutoff (cutoff + 0.01 Å) is not a contact.
3. Empty inputs (no protein atoms or no ligand atoms) give an empty result
   instead of an error.
4. Hydrogen atoms are never selected, even in the "heavy" selection.

Run from the repository root:  python tests/test_contacts_edge_cases.py
"""

import os
import sys

import numpy as np
from Bio.PDB.StructureBuilder import StructureBuilder

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from contacts import select_atoms, find_contacts, brute_force_residues, is_selected  # noqa: E402


def build(x_far):
    """Ligand atom at the origin; residue 1 has its CA exactly 4.00 Å away,
    residue 2 has its CA at x_far Å; residue 2 also carries a hydrogen."""
    sb = StructureBuilder()
    sb.init_structure("edge")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")

    def residue(num, name, atoms, het=" "):
        sb.init_residue(name, het, num, " ")
        for atom_name, xyz, element in atoms:
            sb.init_atom(atom_name, np.array(xyz, dtype="f"), 0.0, 1.0, " ",
                         f" {atom_name:<3s}", None, element)

    residue(1, "GLY", [("CA", (4.0, 0.0, 0.0), "C")])
    residue(2, "GLY", [("CA", (x_far, 0.0, 0.0), "C"), ("HA", (x_far, 1.0, 0.0), "H")])
    residue(9, "LIG", [("C1", (0.0, 0.0, 0.0), "C")], het="H_LIG")
    model = sb.get_structure()[0]
    protein = [r for r in model.get_residues() if r.id[0] == " "]
    ligand_atoms = [a for a in model["A"][("H_LIG", 9, " ")]]
    return protein, ligand_atoms


def main():
    cutoff = 4.0
    protein, ligand_atoms = build(x_far=cutoff + 0.01)
    atoms = select_atoms(protein, "CA")

    # 1 + 2: exactly at the cutoff -> included; 0.01 Å beyond -> excluded
    found = find_contacts(atoms, ligand_atoms, cutoff, "CA")
    numbers = [c["resnum"] for c in found]
    assert numbers == [1], numbers
    assert abs(found[0]["min_distance"] - 4.0) < 1e-6
    assert {c["residue"] for c in found} == brute_force_residues(atoms, ligand_atoms, cutoff)
    print("ok  atom at exactly 4.00 Å is a contact, atom at 4.01 Å is not")

    # 3: empty inputs
    assert find_contacts([], ligand_atoms, cutoff, "CA") == []
    assert find_contacts(atoms, [], cutoff, "CA") == []
    print("ok  empty protein or ligand atom list gives an empty result")

    # 4: hydrogens are never selected
    heavy = select_atoms(protein, "heavy")
    assert all(a.element != "H" for a in heavy)
    hydrogen = [a for a in protein[1] if a.get_id() == "HA"][0]
    assert not is_selected(hydrogen, "heavy")
    print("ok  hydrogen atoms are excluded from every selection")

    print("all edge-case tests passed")


if __name__ == "__main__":
    main()
