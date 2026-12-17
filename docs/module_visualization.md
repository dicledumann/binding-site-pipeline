# Module (e) – Visualization

- `src/visualization.py` uses Matplotlib and NumPy to plot the tables produced by the pipeline.
- `plot_residue_counts` compares the number of residues found at 3, 4, 5 and 6 Å for each atom selection.
- Colors, markers and line styles distinguish Cα, backbone and all heavy atoms. Panels share a vertical scale.
- `plot_jaccard` shows residue overlap with the reference (all heavy atoms at 4 Å) or the PDB SITE record.
- A Jaccard index of 1 means identical sets. A value of 0 means no shared residues.
- `plot_distance_histograms` groups minimum residue–ligand distances into 0.25 Å bins and marks each median with a dashed line.
- In `plot_presence_matrix`, each row is a residue and each column is a setting. Dark cells indicate presence (1) and light cells indicate absence (0).
- The scripts save the figures as 300 dpi PNG files in `figures/`. The Agg backend lets them run without opening a window.
