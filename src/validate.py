"""
Validation of the pipeline.

Check 1 - KD-tree vs. brute force (all complexes, all 12 settings):
    The residue set found with Bio.PDB.NeighborSearch (KD-tree) must be the
    same as the set found by comparing every protein atom with every ligand atom.

Check 2 - pipeline vs. the original course script (complex3 / 7GX):
    validation/original_atom_selection.py is kept unchanged. For every setting we
    run its code with the constants DIST and ATOM_TYPE replaced, read the residues
    it found and compare them with the pipeline's residues for the same setting.
    The original script's own setting (C-alpha, 4 Å) is the main validation target.

Run from the repository root (after run_pipeline.py):
    python src/validate.py
"""

import os

import pandas as pd

from structure_loading import load_structure, find_ligand, get_ligand_atoms, get_protein_residues
from contacts import select_atoms, find_contacts, brute_force_residues, ATOM_SELECTIONS, CUTOFFS
from run_pipeline import CONFIG_FILE, RESULTS_DIR, empty_to_none

ORIGINAL_SCRIPT = "validation/original_atom_selection.py"
ORIGINAL_COMPLEX = "complex3"
OUT_DIR = "validation"

# names used by the original script for our three selections
ORIGINAL_NAMES = {"CA": "calpha", "backbone": "backbone", "heavy": "heavy"}


def check_kdtree_vs_bruteforce(config):
    rows = []
    for _, row in config.iterrows():
        model = load_structure(row["pdb_file"], row["complex_id"])
        ligand = find_ligand(model, row["ligand_resname"], empty_to_none(row["ligand_chain"]),
                             empty_to_none(row["ligand_resnum"]))
        ligand_atoms = get_ligand_atoms(ligand)
        residues = get_protein_residues(model)
        for selection in ATOM_SELECTIONS:
            protein_atoms = select_atoms(residues, selection)
            for cutoff in CUTOFFS:
                kd = set()
                for contact in find_contacts(protein_atoms, ligand_atoms, cutoff, selection):
                    kd.add(contact["residue"])
                bf = brute_force_residues(protein_atoms, ligand_atoms, cutoff)
                rows.append({"complex_id": row["complex_id"], "selection": selection,
                             "cutoff": cutoff, "n_kdtree": len(kd), "n_bruteforce": len(bf),
                             "identical": kd == bf})
    return pd.DataFrame(rows)


def silent_print(*args, **kwargs):
    """Replaces print() while the original script runs, so it does not fill the screen."""
    pass


def run_original_script(pdb_file, atom_type, dist):
    """Run the unchanged original code with other constants; return its residues as {(chain, resname, number)}."""
    with open(ORIGINAL_SCRIPT) as fh:
        code = fh.read()
    code = code.replace('PDB = "complex3.pdb"', f'PDB = "{pdb_file}"')
    code = code.replace("DIST = 4.0", f"DIST = {dist}")
    code = code.replace('ATOM_TYPE = "calpha"', f'ATOM_TYPE = "{atom_type}"')

    namespace = {"print": silent_print}
    exec(code, namespace)                  # the script stores what it found in `residues`
    found = set()
    for (chain_id, number), res in namespace["residues"].items():
        found.add((chain_id, res.get_resname(), number))
    return found


def check_against_original(config, contacts):
    row = config[config["complex_id"] == ORIGINAL_COMPLEX].iloc[0]
    rows = []
    for selection in ATOM_SELECTIONS:
        for cutoff in CUTOFFS:
            original = run_original_script(row["pdb_file"], ORIGINAL_NAMES[selection], cutoff)
            original_aa = set()             # amino-acid residues only
            original_other = set()          # water, ions, other hetero groups
            for chain_id, resname, number in original:
                if resname in ("HOH", "WAT") or not is_amino_acid(resname):
                    original_other.add(f"{chain_id}:{resname}{number}")
                else:
                    original_aa.add(f"{chain_id}:{resname}{number}")

            sel = contacts[(contacts["complex_id"] == ORIGINAL_COMPLEX)
                           & (contacts["selection"] == selection) & (contacts["cutoff"] == cutoff)]
            ours = set(sel["residue"].dropna())
            rows.append({"selection": selection, "cutoff": cutoff,
                         "n_pipeline": len(ours), "n_original_amino_acids": len(original_aa),
                         "amino_acids_identical": ours == original_aa,
                         "only_in_pipeline": ";".join(sorted(ours.difference(original_aa))),
                         "only_in_original": ";".join(sorted(original_aa.difference(ours))),
                         "original_non_protein_hits": ";".join(sorted(original_other))})
    return pd.DataFrame(rows)


AMINO_ACIDS = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
               "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]


def is_amino_acid(resname):
    return resname in AMINO_ACIDS


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    config = pd.read_csv(CONFIG_FILE, dtype=str)

    check1 = check_kdtree_vs_bruteforce(config)
    check1.to_csv(os.path.join(OUT_DIR, "check1_kdtree_vs_bruteforce.csv"), index=False)
    print("Check 1: KD-tree vs brute force")
    print(f"  {check1['identical'].sum()} of {len(check1)} settings give identical residue sets\n")

    contacts = pd.read_csv(os.path.join(RESULTS_DIR, "contacts_all_settings.csv"))
    check2 = check_against_original(config, contacts)
    check2.to_csv(os.path.join(OUT_DIR, "check2_pipeline_vs_original_script.csv"), index=False)
    print(f"Check 2: pipeline vs original script ({ORIGINAL_COMPLEX})")
    print(check2[["selection", "cutoff", "n_pipeline", "n_original_amino_acids",
                  "amino_acids_identical", "original_non_protein_hits"]].to_string(index=False))


if __name__ == "__main__":
    main()
