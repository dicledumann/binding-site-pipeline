"""
Module (a): Structure loading and ligand selection.

Loads a protein-ligand complex from a PDB file with Bio.PDB.PDBParser,
finds the ligand residue by its residue name (and, if given, chain and
residue number), removes water and separates protein residues from the ligand.

In Biopython every residue has an id of the form (hetflag, number, insertion code):
    hetflag = " "      -> standard amino acid
    hetflag = "W"      -> water
    hetflag = "H_XXX"  -> hetero group (ligand, ion, ...)
"""

from Bio.PDB import PDBParser

WATER_NAMES = ["HOH", "WAT", "H2O", "DOD"]


def load_structure(pdb_path, structure_id="complex"):
    """Parse a PDB file and return its first model."""
    parser = PDBParser(QUIET=True)           # QUIET hides warnings about small format issues
    structure = parser.get_structure(structure_id, pdb_path)
    return structure[0]                      # X-ray structures contain one model


def is_water(residue):
    return residue.id[0] == "W" or residue.get_resname().strip() in WATER_NAMES


def is_protein_residue(residue):
    """Return True for standard residues with a blank hetero flag.

    Modified residues such as PTR have a hetero flag and are excluded.
    In 5TQ4, PTR residues 1007 and 1008 are not within 6 Å of ligand 7GY,
    so excluding them does not affect this project's tested contact cutoffs.
    """
    return residue.id[0] == " "


def find_ligand_copies(model, resname, chain=None, resnum=None):
    """Return every residue that matches the ligand name (and chain/number if given)."""
    copies = []
    for residue in model.get_residues():
        if residue.get_resname().strip().upper() != resname.upper():
            continue
        if chain is not None and residue.get_parent().id != chain:
            continue
        if resnum is not None and residue.id[1] != int(resnum):
            continue
        copies.append(residue)
    return copies


def find_ligand(model, resname, chain=None, resnum=None):
    """Return the first matching ligand residue (error if there is none)."""
    copies = find_ligand_copies(model, resname, chain, resnum)
    if len(copies) == 0:
        raise ValueError(f"Ligand {resname} (chain={chain}, resnum={resnum}) not found")
    return copies[0]


def get_ligand_atoms(ligand):
    """Heavy atoms of the ligand (hydrogens removed)."""
    atoms = []
    for atom in ligand:
        if atom.element != "H" and atom.element != "D":
            atoms.append(atom)
    return atoms


def get_protein_residues(model):
    """All standard amino-acid residues; water, ions and ligands are left out."""
    residues = []
    for residue in model.get_residues():
        if is_protein_residue(residue) and not is_water(residue):
            residues.append(residue)
    return residues


def residue_label(residue):
    """Readable residue label such as 'A:LEU932'."""
    chain_id = residue.get_parent().id
    icode = residue.id[2].strip()
    return f"{chain_id}:{residue.get_resname()}{residue.id[1]}{icode}"


def describe_ligand(ligand):
    chain_id = ligand.get_parent().id
    return (f"{ligand.get_resname()} chain {chain_id} residue {ligand.id[1]} "
            f"({len(get_ligand_atoms(ligand))} heavy atoms)")
