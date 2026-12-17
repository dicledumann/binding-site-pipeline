"""Module (e): plot binding-site sensitivity from the pipeline's tables."""

import matplotlib
matplotlib.use("Agg")  # Write files without opening a graphics window.
import matplotlib.pyplot as plt
import numpy as np

# Distinct markers and line styles keep the selections readable in grayscale.
SELECTION_STYLE = {
    "CA": dict(label="Cα", color="#0072B2", marker="o", linestyle="--"),
    "backbone": dict(label="Backbone", color="#C45100", marker="s", linestyle="-."),
    "heavy": dict(label="All heavy atoms", color="#007F67", marker="^", linestyle="-"),
}


def _grid(n_panels):
    """Use the same vertical scale for every complex in a figure."""
    fig, axes = plt.subplots(1, n_panels, figsize=(4.4 * n_panels, 4.3),
                             squeeze=False, sharey=True)
    for ax in axes[0]:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DFE5EC", linewidth=0.8)
        ax.tick_params(labelleft=True)
    return fig, axes[0]


def _save(fig, out_path):
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def _plot_by_cutoff(summary, out_path, column, title, ylabel):
    """Plot the selected column without recalculating any measurements."""
    complexes = summary["complex_id"].unique()
    fig, axes = _grid(len(complexes))
    fig.suptitle(title, fontsize=14, weight="bold")
    for ax, cid in zip(axes, complexes):
        cdf = summary[summary["complex_id"] == cid]
        for sel, style in SELECTION_STYLE.items():
            sdf = cdf[cdf["selection"] == sel].sort_values("cutoff")
            ax.plot(sdf["cutoff"], sdf[column], linewidth=2, markersize=7,
                    markeredgecolor="white", markeredgewidth=0.7, **style)
        ax.set_title(cid, weight="bold", pad=9)
        ax.set_xlabel("Distance cutoff (Å)")
        ax.set_xticks(sorted(cdf["cutoff"].unique()))
        if column == "n_residues":
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=6))
        else:
            ax.set_ylim(-0.05, 1.05)
            ax.set_yticks(np.linspace(0, 1, 6))
    axes[0].set_ylabel(ylabel)
    # One legend outside the panels leaves all data points visible.
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.08, 1, 0.98))
    _save(fig, out_path)


def plot_residue_counts(summary, out_path):
    _plot_by_cutoff(summary, out_path, "n_residues",
                    "Binding-site size by distance cutoff", "Number of residues")


def plot_jaccard(summary, out_path, ref_label, column="jaccard_vs_ref"):
    _plot_by_cutoff(summary, out_path, column,
                    f"Residue overlap with the reference ({ref_label})", "Jaccard index")


def plot_distance_histograms(contacts, out_path, ref_selection, ref_cutoff):
    complexes = contacts["complex_id"].unique()
    fig, axes = _grid(len(complexes))
    label = SELECTION_STYLE[ref_selection]["label"]
    fig.suptitle(f"Minimum residue–ligand distances ({label}, {ref_cutoff:g} Å)",
                 fontsize=14, weight="bold")
    ref = contacts[(contacts["selection"] == ref_selection) & (contacts["cutoff"] == ref_cutoff)]
    # Shared 0.25 Å bins, extended below 2 Å if shorter contacts occur.
    distances = ref["min_distance"].dropna()
    start = min(2.0, np.floor(distances.min() * 4) / 4) if len(distances) else 2.0
    start = min(start, ref_cutoff - 0.25)
    bins = np.arange(start, ref_cutoff + 0.25, 0.25)
    for ax, cid in zip(axes, complexes):
        d = ref.loc[ref["complex_id"] == cid, "min_distance"].dropna()
        ax.hist(d, bins=bins, color="#297C88", edgecolor="white")
        ax.set_xlim(bins[0], bins[-1])
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=6))
        if len(d):
            median = np.median(d)
            ax.axvline(median, color="#AD3B17", linestyle="--", linewidth=2,
                       label=f"Median = {median:.2f} Å")
            ax.legend(fontsize=9, loc="upper left", frameon=False)
        ax.set_title(f"{cid} (n = {len(d)})", weight="bold", pad=9)
        ax.set_xlabel("Minimum distance (Å)")
    axes[0].set_ylabel("Number of residues")
    fig.tight_layout()
    _save(fig, out_path)


def plot_presence_matrix(table, out_path, title):
    """Show the binary membership of each residue for every setting."""
    fig, ax = plt.subplots(figsize=(8.5, max(3.5, 0.23 * len(table) + 2.1)))
    colors = ["#E8EEF3", "#006D66"]
    ax.imshow(table.to_numpy(), aspect="auto", interpolation="nearest",
              cmap=matplotlib.colors.ListedColormap(colors), vmin=0, vmax=1)
    ax.set_xticks(range(table.shape[1]))
    ax.set_xticklabels([s.replace("CA ", "Cα ") for s in table.columns],
                       rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(table)))
    ax.set_yticklabels(table.index, fontsize=8)
    ax.set_ylabel("Chain and residue")
    ax.set_xticks(np.arange(-0.5, table.shape[1]), minor=True)
    ax.set_yticks(np.arange(-0.5, len(table)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1)
    ax.tick_params(which="both", length=0)
    ax.set_title(title, weight="bold", pad=12)
    key = [matplotlib.patches.Patch(color=colors[0], label="Absent (0)"),
           matplotlib.patches.Patch(color=colors[1], label="Present (1)")]
    fig.legend(handles=key, loc="lower center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0.4 / fig.get_figheight(), 1, 1))
    _save(fig, out_path)

