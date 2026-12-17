# Module (c): Binding-site comparison

**Purpose:** Compares the set of binding-site residues obtained from each setting (`selection`, `cutoff`) against a reference setting using set operations and the Jaccard index, and summarizes distance statistics for each complex.

**Functions:**

* `jaccard(set_a, set_b)` — computes the Jaccard index between two residue sets: $J(A, B) = \frac{\vert{}A \cap B\vert{}}{\vert{}A \cup B\vert{}}$, where $J = 1$ means identical binding sites and $J = 0$ means no residue in common. Returns `np.nan` when both sets are empty.

* `residue_set(table)` — extracts the set of unique residue labels from a contacts table, skipping empty (`NaN`) rows.

* `summarize(contacts, ref_selection, ref_cutoff)` — builds one summary row per `(complex_id, selection, cutoff)`. It computes shared, extra (`only_in_setting`), and missing (`missing_vs_ref`) residues relative to the reference setting, along with distance statistics using `numpy.median` and `numpy.ptp` ($\text{range} = \max - \min$). Preserves complex order and sorts selections as `CA` $\rightarrow$ `backbone` $\rightarrow$ `heavy`.

* `setting_name(selection, cutoff)` — formats a setting label as `"{selection} {cutoff:g} Å"` (for example, `CA 4 Å`).

* `presence_matrix(contacts, complex_id)` — creates a binary residue $\times$ setting table for a given complex, marking `1` if the residue appears in that setting's binding site and `0` otherwise. Rows are sorted by chain and residue number, and columns are ordered by selection (`CA` $\rightarrow$ `backbone` $\rightarrow$ `heavy`), with cutoffs in ascending order within each selection.

**Distance & Similarity Metrics:** Similarity relies on the Jaccard index over Python sets (analogous to the course's gene-list exercise), while distance dispersion uses `np.median` and `np.ptp` (peak-to-peak range) computed on non-null `min_distance` values.

**Edge cases:** If both residue sets are empty, `jaccard` returns `np.nan` instead of dividing by zero; settings with no detected residues are retained as a single row with `residue = NaN` so they still appear in the summary with `n_residues = 0` and `np.nan` distance statistics.