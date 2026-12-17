"""
Draws the workflow diagram of the pipeline with matplotlib.

Run from the repository root:
    python src/make_workflow_diagram.py
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# (x, y, text, colour) of every box; the steps follow modules (a)-(e)
BOXES = [
    (0.5, 9.0, "PDB files + config/complexes.csv\n(complex3 = 5TQ5 · 5TQ4 · 1HSG)", "#e8e8e8"),
    (0.5, 7.5, "(a) structure_loading.py\nPDBParser · find ligand · remove water,\nions and hydrogens", "#cfe2f3"),
    (0.5, 6.0, "(b) contacts.py\n3 atom selections × 4 cutoffs = 12 settings\nNeighborSearch (KD-tree) + numpy.linalg.norm", "#cfe2f3"),
    (0.5, 4.5, "(c) comparison.py\nresidue sets · Jaccard vs heavy 4 Å\nshared / unique residues · median, ptp", "#cfe2f3"),
    (0.5, 3.0, "(d) run_pipeline.py\nCSV tables with pandas.to_csv", "#cfe2f3"),
    (0.5, 1.5, "(e) visualization.py\nresidue counts · Jaccard · histogram · presence map", "#cfe2f3"),
]
SIDE = [
    (5.6, 6.0, "validate.py\nCheck 1: KD-tree = brute force\nCheck 2: = original atom_selection.py", "#d9ead3"),
    (5.6, 3.0, "compare_with_pdb_site.py\nJaccard vs PDB SITE records", "#d9ead3"),
]
W, H = 4.4, 1.15


def draw_box(ax, x, y, text, colour, width=W):
    ax.add_patch(FancyBboxPatch((x, y), width, H, boxstyle="round,pad=0.08",
                                facecolor=colour, edgecolor="black", linewidth=1))
    ax.text(x + width / 2, y + H / 2, text, ha="center", va="center", fontsize=8.5)


def arrow(ax, x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", linewidth=1.3))


def main():
    fig, ax = plt.subplots(figsize=(9.5, 8.2))
    for x, y, text, colour in BOXES:
        draw_box(ax, x, y, text, colour)
    for x, y, text, colour in SIDE:
        draw_box(ax, x, y, text, colour, width=3.9)

    # main chain of arrows (top to bottom)
    for i in range(len(BOXES) - 1):
        arrow(ax, 0.5 + W / 2, BOXES[i][1] - 0.08, 0.5 + W / 2, BOXES[i + 1][1] + H + 0.08)
    # side branches
    arrow(ax, 0.5 + W + 0.08, 6.0 + H / 2, 5.6 - 0.08, 6.0 + H / 2)
    arrow(ax, 0.5 + W + 0.08, 3.0 + H / 2, 5.6 - 0.08, 3.0 + H / 2)

    ax.set_xlim(0, 9.8)
    ax.set_ylim(1.2, 10.4)
    ax.axis("off")
    ax.set_title("Binding-site sensitivity pipeline", fontsize=12)
    fig.tight_layout()
    fig.savefig("figures/workflow.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
