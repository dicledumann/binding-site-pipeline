"""
Module b: Atom selection and contact detection.

For a chosen protein atom selection (C-alpha, backbone or all heavy atoms)
and a distance cutoff, find the protein residues that have at least one
selected atom within the cutoff of any ligand heavy atom.

The search follows the original course script (atom_selection.py):
Bio.PDB.NeighborSearch builds a KD-tree of the protein atoms, so we do not
compare every protein atom with every ligand atom. For every residue that is
found we then compute the minimum Euclidean distance with numpy.linalg.norm:

    d(a, b) = sqrt((xa - xb)^2 + (ya - yb)^2 + (za - zb)^2)
    d_min(residue) = smallest d between a selected residue atom and a ligand atom

Why a KD-tree?
    A brute-force search compares every protein atom with every ligand atom:
    for complex3 that is 2,370 x 28 = about 66,000 distances per
    cutoff. A KD-tree sorts the protein atoms by their x, y and z coordinates
    once, so for each ligand atom only the atoms in the nearby region of space
    are checked. The result is the same (see brute_force_residues() and
    validate.py), but far fewer distances have to be calculated.

Edge cases (tested in tests/test_contacts_edge_cases.py):
    - an atom exactly at the cutoff counts as a contact (d <= cutoff);
    - empty protein or ligand atom lists return an empty list, not an error;
    - hydrogen atoms are never selected.

"""

import numpy as np
from Bio.PDB import NeighborSearch

from structure_loading import residue_label

BACKBONE_ATOMS = ["N", "CA", "C", "O"]

# The three atom selections and four cutoffs compared in the project (3 x 4 = 12 settings)
ATOM_SELECTIONS = ["CA", "backbone", "heavy"]
CUTOFFS = [3.0, 4.0, 5.0, 6.0]


def is_selected(atom, selection):
    """True if the atom belongs to the chosen atom selection."""
    if atom.element == "H" or atom.element == "D":
        return False                      # hydrogens are never used
    if selection == "CA":
        return atom.get_id() == "CA"
    elif selection == "backbone":
        return atom.get_id() in BACKBONE_ATOMS
    elif selection == "heavy":
        return True
    else:
        raise ValueError("Unknown atom selection: " + selection)


def select_atoms(residues, selection):
    """Return the list of protein atoms that belong to the selection."""
    selected = []
    for residue in residues:
        for atom in residue:
            if is_selected(atom, selection):
                selected.append(atom)
    return selected


def min_distance(residue_atoms, ligand_atoms):
    """Smallest distance between two groups of atoms, and the closest atom pair."""
    best_d = None
    best_pair = None
    for r_atom in residue_atoms:
        for l_atom in ligand_atoms:
            d = np.linalg.norm(r_atom.coord - l_atom.coord)   # Euclidean distance
            if best_d is None or d < best_d:
                best_d = d
                best_pair = (r_atom.get_id(), l_atom.get_id())
    return float(best_d), best_pair


def find_contacts(protein_atoms, ligand_atoms, cutoff, selection):
    """Find residues within `cutoff` Å of the ligand.

    Returns a list of dictionaries (one per residue) with the residue label,
    the minimum distance to the ligand and the closest atom pair.
    """
    if len(protein_atoms) == 0 or len(ligand_atoms) == 0:
        return []

    # 1) KD-tree search, as in the original script
    ns = NeighborSearch(protein_atoms)
    hit_residues = {}
    for l_atom in ligand_atoms:
        for p_atom in ns.search(l_atom.coord, cutoff, "A"):
            residue = p_atom.get_parent()
            key = (residue.get_parent().id, residue.id[1], residue.id[2])  # (chain, number, insertion code)
            hit_residues[key] = residue

    # 2) minimum distance for each residue that was found
    contacts = []
    for key in sorted(hit_residues):
        residue = hit_residues[key]
        residue_atoms = []
        for atom in residue:
            if is_selected(atom, selection):
                residue_atoms.append(atom)
        d, pair = min_distance(residue_atoms, ligand_atoms)
        contacts.append({
            "chain": key[0],
            "resname": residue.get_resname(),
            "resnum": key[1],
            "residue": residue_label(residue),
            "min_distance": round(d, 3),
            "protein_atom": pair[0],
            "ligand_atom": pair[1],
        })
    return contacts


def brute_force_residues(protein_atoms, ligand_atoms, cutoff):
    """Validation helper: compare EVERY protein atom with EVERY ligand atom.

    it must give exactly the same residue set as the
    KD-tree search in find_contacts().
    """
    found = set()
    for p_atom in protein_atoms:
        for l_atom in ligand_atoms:
            if np.linalg.norm(p_atom.coord - l_atom.coord) <= cutoff:
                found.add(residue_label(p_atom.get_parent()))
                break
    return found
