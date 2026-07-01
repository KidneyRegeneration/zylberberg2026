#!/usr/bin/env python3
"""
Generate split violin plots for D7+5.

Each figure has one row per gene and one column per comparison sample.
The left half of every split violin is FGF9_WNTON (FGF9+CHIR);
the right half is the comparison sample.  Comparisons follow canonical
SAMPLE_ORDER with FGF9_WNTON excluded, giving 6 columns.

Y-axis limits are shared across all columns within a gene row but are
independent between genes.

Outputs (PNG, 300 dpi):
  D7_5_RV_CSB_violins.png   — RV/CSB subset: MECOM | WT1 | NOTCH2
  D7_5_ED_violins.png       — ED subset:     TFAP2A | GATA3
  D7_11_LOH_violins.png     — LOH subset:    PAPPA2 | SIM2 | CLDN10
  D7_11_DT_violins.png      — DT subset:     CALB1 | SLC8A1 | GATA3

Usage:
    python figures/plot_violins.py \\
        --d7-5  <path>/D7_5_classified.h5ad \\
        --d7-11 <path>/D7_11_classified.h5ad \\
        --output-dir figures/output/violins/
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent.parent / "cell_classification"))

from constants import SAMPLE_RENAME, SAMPLE_ORDER  # noqa: E402  (figures/constants.py)

# ─── Settings ────────────────────────────────────────────────────────────────

FIG_DPI    = 300
REF_SAMPLE = "FGF9_WNTON"   # always plotted on the left half

SAMPLE_COLOURS = {
    "FGF9_WNTON":     "#7AADD2",
    "FGF9_WNTOFF":    "#C0FDAD",
    "FGF10_WNTOFF":   "#C6BBE2",
    "FGF8b_WNTOFF":   "#ECAFE5",
    "FGF10_WNTON":    "#F5C18E",
    "FGF8b_WNTON":    "#A1CD9A",
    "FGF10+8B_WNTON": "#E2AFB2",
}

# ─── Cell types and gene lists ───────────────────────────────────────────────

VIOLIN_GROUPS_D7_5 = {
    "RV/CSB": ["MECOM", "WT1", "NOTCH2"],
    "ED":     ["TFAP2A", "GATA3"],
}

VIOLIN_GROUPS_D7_11 = {
    "LOH": ["CLDN10", "SIM2", "PAPPA2"],
    "DT":  ["GATA3",  "SLC8A1", "CALB1"],
}

# ─── Helpers ─────────────────────────────────────────────────────────────────

def arg_parse():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--d7-5",       required=True,  help="D7_5_classified.h5ad")
    p.add_argument("--d7-11",      required=False, default=None,
                   help="D7_11_classified.h5ad (optional; generates D7+11 violin plots)")
    p.add_argument("--output-dir", required=True,  help="Directory for output PNGs")
    return p.parse_args()


def _display_name(raw_sample):
    suffix = re.sub(r"^D7_\d+_", "", raw_sample)
    return SAMPLE_RENAME.get(suffix, suffix)


def _build_label_to_raw(adata):
    """Return {display_label: raw_obs_value} for samples present in adata."""
    return {_display_name(s): s for s in adata.obs["sample"].unique()}


def _get_expr(adata, gene):
    """
    Return a 1-D float array of normalised expression for gene.
    Prefers the raw slot (all genes) over adata.X (HVGs only).
    Returns None if the gene is not found.
    """
    if adata.raw is not None and gene in adata.raw.var_names:
        idx = adata.raw.var_names.get_loc(gene)
        col = adata.raw.X[:, idx]
    elif gene in adata.var_names:
        idx = adata.var_names.get_loc(gene)
        col = adata.X[:, idx]
    else:
        return None
    return np.asarray(col.toarray() if hasattr(col, "toarray") else col).flatten()


def _half_violin(ax, data, pos, side, color, width=0.7):
    """
    Draw one half of a split violin at x=pos.

    side : 'left'  → fill from (pos - width/2) to pos
           'right' → fill from pos to (pos + width/2)
    A median tick is drawn across the full half-width.
    """
    if len(data) == 0:
        return

    try:
        parts = ax.violinplot(
            [data], positions=[pos], widths=width,
            showmeans=False, showmedians=False, showextrema=False,
        )
    except Exception:
        return

    for body in parts["bodies"]:
        verts = body.get_paths()[0].vertices
        if side == "left":
            verts[:, 0] = np.clip(verts[:, 0], -np.inf, pos)
        else:
            verts[:, 0] = np.clip(verts[:, 0], pos, np.inf)
        body.set_facecolor(color)
        body.set_edgecolor("black")
        body.set_linewidth(0.5)
        body.set_alpha(0.9)

    # med = float(np.median(data))
    # if side == "left":
    #     ax.hlines(med, pos - width / 2, pos, colors="black", linewidth=1.2, zorder=4)
    # else:
    #     ax.hlines(med, pos, pos + width / 2, colors="black", linewidth=1.2, zorder=4)


# ─── Main plotting function ───────────────────────────────────────────────────

def plot_violin_figure(adata, cell_type, genes, label_to_raw, out_path):
    """
    Rows = genes, cols = comparisons (REF_SAMPLE vs each other sample).
    Y-limits are consistent within each gene row.
    """
    compare_samples = [s for s in SAMPLE_ORDER if s != REF_SAMPLE and s in label_to_raw]
    n_cols = len(compare_samples)
    n_rows = len(genes)

    subset = adata[adata.obs["cell_type"] == cell_type]
    if len(subset) == 0:
        warnings.warn(f"No cells for '{cell_type}' — skipping")
        return

    ref_raw = label_to_raw.get(REF_SAMPLE)

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(n_cols * 2.2, n_rows * 1.5),
        squeeze=False,
    )

    for row, gene in enumerate(genes):
        expr_all = _get_expr(subset, gene)
        if expr_all is None:
            warnings.warn(f"Gene '{gene}' not found — skipping row")
            for col in range(n_cols):
                axes[row, col].set_visible(False)
            continue

        ref_mask = (subset.obs["sample"] == ref_raw).values if ref_raw else np.zeros(len(subset), dtype=bool)
        ref_expr = expr_all[ref_mask]

        # Y-limit from all cells of this gene in this cell type
        ymax = float(expr_all.max()) * 1.08
        ymax = max(ymax, 0.1)

        for col, label in enumerate(compare_samples):
            ax = axes[row, col]
            raw = label_to_raw[label]
            other_mask = (subset.obs["sample"] == raw).values
            other_expr = expr_all[other_mask]

            _half_violin(ax, ref_expr,   0, "left",  SAMPLE_COLOURS[REF_SAMPLE])
            _half_violin(ax, other_expr, 0, "right", SAMPLE_COLOURS.get(label, "#CCCCCC"))

            ax.set_xlim(-0.6, 0.6)
            ax.set_ylim(0, ymax)
            ax.set_xticks([])
            ax.tick_params(axis="y", labelsize=7)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.spines["bottom"].set_visible(False)

            if col == 0:
                ax.set_ylabel(gene, fontsize=9, labelpad=4)
            else:
                ax.set_yticklabels([])
                ax.spines["left"].set_visible(False)
                ax.tick_params(axis="y", left=False)

            if row == 0:
                ax.set_title(label, fontsize=7.5, pad=5)

    # Figure-level legend: left colour + each right colour
    legend_entries = [
        mpatches.Patch(facecolor=SAMPLE_COLOURS[REF_SAMPLE], edgecolor="black",
                       linewidth=0.5, label=f"{REF_SAMPLE} (left)"),
    ]
    for label in compare_samples:
        legend_entries.append(
            mpatches.Patch(facecolor=SAMPLE_COLOURS.get(label, "#CCCCCC"),
                           edgecolor="black", linewidth=0.5, label=f"{label} (right)")
        )

    fig.legend(
        handles=legend_entries,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.04),
        ncol=4,
        fontsize=7,
        frameon=False,
    )

    fig.suptitle(f"D7+5  {cell_type}", fontsize=12, y=1.01)
    plt.tight_layout(rect=[0, 0.0, 1, 1])
    plt.savefig(out_path, bbox_inches="tight", dpi=FIG_DPI)
    plt.close("all")
    print(f"  Saved → {out_path}")


# ─── Entry point ─────────────────────────────────────────────────────────────

def main():
    args = arg_parse()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 0

    print(f"Reading D7+5: {args.d7_5}")
    adata = sc.read_h5ad(args.d7_5)
    print(f"  {len(adata):,} cells")

    label_to_raw = _build_label_to_raw(adata)

    for cell_type, genes in VIOLIN_GROUPS_D7_5.items():
        safe_name = cell_type.replace("/", "_").replace(" ", "_")
        out_path  = out_dir / f"D7_5_{safe_name}_violins.png"
        print(f"\nPlotting D7+5 {cell_type}…")
        plot_violin_figure(adata, cell_type, genes, label_to_raw, out_path)

    if args.d7_11:
        print(f"\nReading D7+11: {args.d7_11}")
        adata_d11 = sc.read_h5ad(args.d7_11)
        print(f"  {len(adata_d11):,} cells")
        label_to_raw_d11 = _build_label_to_raw(adata_d11)

        for cell_type, genes in VIOLIN_GROUPS_D7_11.items():
            safe_name = cell_type.replace("/", "_").replace(" ", "_")
            out_path  = out_dir / f"D7_11_{safe_name}_violins.png"
            print(f"\nPlotting D7+11 {cell_type}…")
            plot_violin_figure(adata_d11, cell_type, genes, label_to_raw_d11, out_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
