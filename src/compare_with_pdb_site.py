"""
Comparison with the binding site recorded in the PDB file itself.

Many PDB files contain SITE records that list the residues around each ligand,
for example:

    REMARK 800 SITE_IDENTIFIER: AC1
    REMARK 800 SITE_DESCRIPTION: binding site for residue 7GX A 4000
    SITE     1 AC1 12 ALA A 880  GLU A 898  LEU A 902  MET A 929

These residues were chosen by the PDB's own software, so they give an outside
reference to compare our 12 settings with. The file is read with open() /
readlines() and fixed column positions (PDB format: every residue in a SITE
line takes 11 characters, starting at column 19).

Run from the repository root (after run_pipeline.py):
    python src/compare_with_pdb_site.py
"""

import os

import pandas as pd

from comparison import jaccard
from run_pipeline import CONFIG_FILE, RESULTS_DIR, FIGURES_DIR
import visualization as viz


def read_site_records(pdb_file, ligand_resname):
    """Return the set of amino-acid residues ('A:LEU932') in the SITE record of the ligand."""
    with open(pdb_file) as fh:
        lines = fh.readlines()

    # 1) find which site identifier belongs to our ligand
    site_id = None
    current_id = None
    for line in lines:
        if line.startswith("REMARK 800 SITE_IDENTIFIER:"):
            current_id = line.split(":")[1].strip()
        if line.startswith("REMARK 800 SITE_DESCRIPTION:") and ligand_resname.upper() in line.upper():
            site_id = current_id
            break
    if site_id is None:
        return None

    # 2) read the residues of that site
    residues = set()
    for line in lines:
        if not line.startswith("SITE") or line[11:14].strip() != site_id:
            continue
        for i in range(4):                       # up to 4 residues per line
            start = 18 + 11 * i
            resname = line[start:start + 3].strip()
            if resname == "" or resname in ("HOH", "WAT"):
                continue                         # empty slot or water
            chain = line[start + 4].strip()
            number = int(line[start + 5:start + 9])
            residues.add(f"{chain}:{resname}{number}")
    return residues


def main():
    config = pd.read_csv(CONFIG_FILE, dtype=str)
    contacts = pd.read_csv(os.path.join(RESULTS_DIR, "contacts_all_settings.csv"))

    rows = []
    for _, row in config.iterrows():
        site = read_site_records(row["pdb_file"], row["ligand_resname"])
        if site is None:
            print(f"[{row['complex_id']}] no SITE record for {row['ligand_resname']}")
            continue
        print(f"[{row['complex_id']}] PDB SITE record: {len(site)} amino-acid residues")
        cdf = contacts[contacts["complex_id"] == row["complex_id"]]
        for (selection, cutoff), sdf in cdf.groupby(["selection", "cutoff"]):
            ours = set(sdf["residue"].dropna())
            rows.append({
                "complex_id": row["complex_id"], "selection": selection, "cutoff": cutoff,
                "n_pipeline": len(ours), "n_site_record": len(site),
                "n_site_residues_found": len(ours.intersection(site)),
                "jaccard_vs_site": jaccard(ours, site),
                "site_residues_missed": ";".join(sorted(site.difference(ours))),
            })

    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(RESULTS_DIR, "pdb_site_comparison.csv"), index=False)
    viz.plot_jaccard(table, os.path.join(FIGURES_DIR, "jaccard_vs_pdb_site.png"),
                     "PDB SITE record", column="jaccard_vs_site")

    best = table.loc[table.groupby("complex_id")["jaccard_vs_site"].idxmax()]
    print("\nSetting closest to the PDB SITE record for each complex:")
    print(best[["complex_id", "selection", "cutoff", "n_pipeline", "n_site_record",
                "n_site_residues_found", "jaccard_vs_site"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
