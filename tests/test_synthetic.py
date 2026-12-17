"""
Sanity test on a small hand-built structure with known distances.

A ligand atom sits at the origin. Three glycine-like residues are placed
on the x-axis so that their atoms are at known distances from it:

    residue 1: CA at 3.5 Å, N at 2.8 Å           (backbone)
    residue 2: CA at 5.5 Å, CB-like side atom 3.8 Å (side chain only)
    residue 3: all atoms beyond 7 Å

Expected sets (cutoff 4 Å):  CA -> {1},  backbone -> {1},  heavy -> {1, 2}
Expected sets (cutoff 3 Å):  CA -> {},   backbone -> {1},  heavy -> {1}

Run from the repository root:  python tests/test_synthetic.py
"""

import os
import sys

import numpy as np
from Bio.PDB.StructureBuilder import StructureBuilder

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from structure_loading import get_ligand_atoms, get_protein_residues, find_ligand  # noqa: E402
from contacts import select_atoms, find_contacts, brute_force_residues  # noqa: E402
from comparison import jaccard  # noqa: E402


def build():
    sb = StructureBuilder()
    sb.init_structure("test")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")

    def residue(num, name, atoms, het=" "):
        sb.init_residue(name, het, num, " ")
        for atom_name, xyz, element in atoms:
            sb.init_atom(atom_name, np.array(xyz, dtype="f"), 0.0, 1.0, " ",
                         f" {atom_name:<3s}", None, element)

    residue(1, "ALA", [("N", (2.8, 0, 0), "N"), ("CA", (3.5, 0, 0), "C"),
                       ("C", (4.5, 0, 0), "C"), ("O", (5.0, 1, 0), "O"), ("CB", (3.5, 1.5, 0), "C")])
    residue(2, "LEU", [("N", (6.5, 0, 0), "N"), ("CA", (5.5, 0, 0), "C"), ("C", (6.0, 1, 0), "C"),
                       ("O", (7.0, 1, 0), "O"), ("CB", (0, 3.8, 0), "C")])
    residue(3, "GLY", [("N", (7.5, 0, 0), "N"), ("CA", (8.0, 0, 0), "C"),
                       ("C", (9.0, 0, 0), "C"), ("O", (9.5, 1, 0), "O")])
    residue(10, "HOH", [("O", (1.0, 0, 0), "O")], het="W")         # water: must be ignored
    residue(20, "7GX", [("C1", (0, 0, 0), "C"), ("H1", (0.5, 0.5, 0), "H")], het="H_7GX")
    return sb.get_structure()[0]


def numbers(contacts):
    return {c["resnum"] for c in contacts}


def main():
    model = build()
    ligand = find_ligand(model, "7GX")
    lig_atoms = get_ligand_atoms(ligand)
    assert [a.get_id() for a in lig_atoms] == ["C1"], "hydrogens must be excluded"
    residues = get_protein_residues(model)
    assert [r.id[1] for r in residues] == [1, 2, 3], "water/ligand must be excluded"

    expected = {
        ("CA", 4.0): {1}, ("backbone", 4.0): {1}, ("heavy", 4.0): {1, 2},
        ("CA", 3.0): set(), ("backbone", 3.0): {1}, ("heavy", 3.0): {1},
    }
    for (sel, cutoff), exp in expected.items():
        atoms = select_atoms(residues, sel)
        found = find_contacts(atoms, lig_atoms, cutoff, sel)
        assert numbers(found) == exp, (sel, cutoff, numbers(found), exp)
        bf = brute_force_residues(atoms, lig_atoms, cutoff)
        assert {c["residue"] for c in found} == bf
        print(f"ok  {sel:>8s} {cutoff:.0f} Å -> {sorted(numbers(found))}")

    # minimum distance of residue 2 with heavy atoms is the CB at 3.8 Å
    heavy = find_contacts(select_atoms(residues, "heavy"), lig_atoms, 4.0, "heavy")
    d2 = [c["min_distance"] for c in heavy if c["resnum"] == 2][0]
    assert abs(d2 - 3.8) < 1e-4, d2

    assert jaccard({1, 2}, {1}) == 0.5
    assert jaccard({1}, {1}) == 1.0
    assert np.isnan(jaccard(set(), set()))
    print("all synthetic tests passed")


if __name__ == "__main__":
    main()
