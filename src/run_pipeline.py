"""
Module (d): Integration and reporting - the main workflow.

Runs every complex listed in config/complexes.csv through all
3 atom selections x 4 distance cutoffs (= 12 settings) and writes:

  results/contacts_all_settings.csv   one row per (complex, setting, residue)
  results/summary_by_setting.csv      one row per (complex, setting)
  results/presence_<complex>.csv      residue x setting table (1 = residue found)
  figures/*.png                       sensitivity figures

Run from the repository root:
    python src/run_pipeline.py
Change the settings below to run other cutoffs or another reference setting.
"""

import os

import pandas as pd

from structure_loading import (load_structure, find_ligand, find_ligand_copies,
                               get_ligand_atoms, get_protein_residues, describe_ligand)
from contacts import select_atoms, find_contacts, ATOM_SELECTIONS, CUTOFFS
from comparison import summarize, presence_matrix
import visualization as viz

# ---------------- settings ----------------
CONFIG_FILE = "config/complexes.csv"
REF_SELECTION = "heavy"        # reference setting used for the Jaccard comparison
REF_CUTOFF = 4.0
RESULTS_DIR = "results"
FIGURES_DIR = "figures"
# ------------------------------------------


def empty_to_none(value):
    """Empty cells of the config file become None."""
    if pd.isna(value) or str(value).strip() == "":
        return None
    return str(value).strip()


def analyse_complex(row):
    """Run the 12 settings for one complex; return a list of contact rows."""
    complex_id = row["complex_id"]
    chain = empty_to_none(row["ligand_chain"])
    resnum = empty_to_none(row["ligand_resnum"])

    model = load_structure(row["pdb_file"], complex_id)
    copies = find_ligand_copies(model, row["ligand_resname"], chain, resnum)
    ligand = find_ligand(model, row["ligand_resname"], chain, resnum)
    ligand_atoms = get_ligand_atoms(ligand)
    residues = get_protein_residues(model)          # water and hetero groups removed

    print(f"[{complex_id}] ligand: {describe_ligand(ligand)}; copies found: {len(copies)}; "
          f"protein residues: {len(residues)}")

    rows = []
    for selection in ATOM_SELECTIONS:
        protein_atoms = select_atoms(residues, selection)
        for cutoff in CUTOFFS:
            contacts = find_contacts(protein_atoms, ligand_atoms, cutoff, selection)
            print(f"    {selection:>8s} {cutoff:3.0f} Å -> {len(contacts):3d} residues")

            if len(contacts) == 0:       # keep empty settings so they appear with 0 residues
                rows.append({"complex_id": complex_id, "selection": selection, "cutoff": cutoff})
            for contact in contacts:
                contact["complex_id"] = complex_id
                contact["selection"] = selection
                contact["cutoff"] = cutoff
                rows.append(contact)
    return rows


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(FIGURES_DIR, exist_ok=True)

    config = pd.read_csv(CONFIG_FILE, dtype=str)
    all_rows = []
    for _, row in config.iterrows():
        all_rows.extend(analyse_complex(row))

    columns = ["complex_id", "selection", "cutoff", "chain", "resname", "resnum",
               "residue", "min_distance", "protein_atom", "ligand_atom"]
    contacts = pd.DataFrame(all_rows, columns=columns)
    contacts.to_csv(os.path.join(RESULTS_DIR, "contacts_all_settings.csv"), index=False)

    summary = summarize(contacts, REF_SELECTION, REF_CUTOFF)
    summary.to_csv(os.path.join(RESULTS_DIR, "summary_by_setting.csv"), index=False)

    for complex_id in config["complex_id"]:
        table = presence_matrix(contacts, complex_id)
        table.to_csv(os.path.join(RESULTS_DIR, f"presence_{complex_id}.csv"))
        viz.plot_presence_matrix(table, os.path.join(FIGURES_DIR, f"presence_{complex_id}.png"),
                                 f"{complex_id}: binding-site residues per setting")

    ref_label = f"{REF_SELECTION} {REF_CUTOFF:g} Å"
    viz.plot_residue_counts(summary, os.path.join(FIGURES_DIR, "residue_counts_vs_cutoff.png"))
    viz.plot_jaccard(summary, os.path.join(FIGURES_DIR, "jaccard_vs_cutoff.png"), ref_label)
    viz.plot_distance_histograms(contacts, os.path.join(FIGURES_DIR, "distance_histogram_reference.png"),
                                 REF_SELECTION, REF_CUTOFF)

    print(f"\nTables written to {RESULTS_DIR}/, figures to {FIGURES_DIR}/\n")
    print(summary[["complex_id", "selection", "cutoff", "n_residues", "jaccard_vs_ref",
                   "median_distance", "distance_range"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
