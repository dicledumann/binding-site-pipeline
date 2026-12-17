"""
Module (c): Binding-site comparison.

Each setting gives a SET of binding-site residues. We compare it with the
residue set of the reference setting using set operations (as in the course's
gene-list exercise) and the Jaccard index:

    J(A, B) = |A ∩ B| / |A ∪ B|

J = 1 -> identical binding sites, J = 0 -> no residue in common.
Distance statistics use numpy.median and numpy.ptp (ptp = max - min = range).
"""

import numpy as np
import pandas as pd

SELECTION_ORDER = {"CA": 0, "backbone": 1, "heavy": 2}


def jaccard(set_a, set_b):
    """Jaccard index of two sets; NaN when both sets are empty."""
    union = set_a.union(set_b)
    if len(union) == 0:
        return np.nan
    return len(set_a.intersection(set_b)) / len(union)


def residue_set(table):
    """Set of residue labels in a contacts table (empty rows are skipped)."""
    return set(table["residue"].dropna())


def summarize(contacts, ref_selection, ref_cutoff):
    """One summary row per (complex, selection, cutoff).

    `contacts` has one row per (complex, setting, residue). A setting with no
    residue is kept as a single row with residue = NaN so it still appears.
    """
    rows = []
    for complex_id, cdf in contacts.groupby("complex_id"):
        ref_rows = cdf[(cdf["selection"] == ref_selection) & (cdf["cutoff"] == ref_cutoff)]
        ref_set = residue_set(ref_rows)

        for (selection, cutoff), sdf in cdf.groupby(["selection", "cutoff"]):
            res_set = residue_set(sdf)
            distances = sdf["min_distance"].dropna().to_numpy()
            only_here = res_set.difference(ref_set)
            missing = ref_set.difference(res_set)
            rows.append({
                "complex_id": complex_id,
                "selection": selection,
                "cutoff": cutoff,
                "n_residues": len(res_set),
                "jaccard_vs_ref": jaccard(res_set, ref_set),
                "n_shared": len(res_set.intersection(ref_set)),
                "n_only_in_setting": len(only_here),
                "n_missing_vs_ref": len(missing),
                "only_in_setting": ";".join(sorted(only_here)),
                "missing_vs_ref": ";".join(sorted(missing)),
                "median_distance": np.median(distances) if len(distances) > 0 else np.nan,
                "distance_range": np.ptp(distances) if len(distances) > 0 else np.nan,
            })

    summary = pd.DataFrame(rows)
    # keep complexes in the order of the config file, selections as CA -> backbone -> heavy
    complex_order = {}
    for i, cid in enumerate(contacts["complex_id"].unique()):
        complex_order[cid] = i
    summary["c_order"] = summary["complex_id"].map(complex_order)
    summary["s_order"] = summary["selection"].map(SELECTION_ORDER)
    summary = summary.sort_values(["c_order", "s_order", "cutoff"]).drop(columns=["c_order", "s_order"])
    return summary.reset_index(drop=True)


def setting_name(selection, cutoff):
    return f"{selection} {cutoff:g} Å"


def presence_matrix(contacts, complex_id):
    """Residue x setting table: 1 if the residue is in the binding site of that setting."""
    cdf = contacts[(contacts["complex_id"] == complex_id) & contacts["residue"].notna()]

    # columns in a fixed order: CA 3..6, backbone 3..6, heavy 3..6
    columns = []
    for selection in sorted(cdf["selection"].unique(), key=SELECTION_ORDER.get):
        for cutoff in sorted(cdf["cutoff"].unique()):
            columns.append(setting_name(selection, cutoff))

    # rows sorted by chain and residue number
    residue_rows = cdf[["chain", "resnum", "residue"]].drop_duplicates().sort_values(["chain", "resnum"])
    table = pd.DataFrame(0, index=residue_rows["residue"].tolist(), columns=columns)
    for _, row in cdf.iterrows():
        table.loc[row["residue"], setting_name(row["selection"], row["cutoff"])] = 1
    return table
