#!/usr/bin/env python3
"""
Generate per-sample UMAP figures for D7+5, D7+11, and D7+11 distal subtypes.

Each figure has one subplot per sample.  All cells are drawn as a light grey
background for spatial context; the sample's own cells are overlaid and
coloured by cell type using the shared CELL_TYPE_COLOURS palette.

Three output PDFs:
  D7_5_umap_by_sample.pdf
  D7_11_umap_by_sample.pdf
  D7_11_distal_umap_by_sample.pdf  (only cells with a cell_type_distal value)

Usage:
    python figures/plot_umaps.py \\
        --d7-5      <path>/D7_5_classified.h5ad \\
        --d7-11     <path>/D7_11_classified.h5ad \\
        --output-dir figures/output/
"""

import argparse
import math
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

# Resolve colour_map from the sibling cell_classification directory
sys.path.insert(0, str(Path(__file__).parent.parent / "cell_classification"))
from colour_map import CELL_TYPE_COLOURS, get_hex  # noqa: E402

# ─── Constants ────────────────────────────────────────────────────────────────

CELL_TYPE_ORDER = [
    "NPC", "NPC1", "NPC2", "PTA", "RV/CSB", "Distal RV",
    "EN", "ED", "EPod", "EPT", "EDT", "LOH",
    "DT", "NC", "Stroma", "Endo",
    "Unassigned1", "Unassigned2",
]

DISTAL_CLUSTER_ORDER = [
    "Cluster 1", "Cluster 2", "Cluster 3",
    "Cluster 4", "Cluster 5", "Cluster 6",
]

BACKGROUND_COLOR = "#d3d3d3"
BG_SIZE  = 1       # pt² for background scatter
FG_SIZE  = 4       # pt² for foreground scatter
FIG_DPI  = 300
NCOLS    = 4       # subplots per row


# ─── Helpers ──────────────────────────────────────────────────────────────────

def arg_parse():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--d7-5",       required=True,
                   help="D7_5_classified.h5ad")
    p.add_argument("--d7-11",      required=True,
                   help="D7_11_classified.h5ad")
    p.add_argument("--output-dir", required=True,
                   help="Directory to write output PDFs into")
    return p.parse_args()


def _sample_label(sample_name: str) -> str:
    """Strip the leading D7_{n}_ prefix for cleaner subplot titles."""
    return re.sub(r"^D7_\d+_", "", sample_name)


def _type_order(types_present, preferred_order):
    """Return types in preferred order, with any extras appended alphabetically."""
    ordered = [t for t in preferred_order if t in types_present]
    ordered += sorted(types_present - set(preferred_order))
    return ordered


def _umap_coords(adata):
    return adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1]


def _axis_limits(x, y, pad=0.05):
    xr = x.max() - x.min()
    yr = y.max() - y.min()
    return (
        (x.min() - xr * pad, x.max() + xr * pad),
        (y.min() - yr * pad, y.max() + yr * pad),
    )


# ─── Core plotting function ───────────────────────────────────────────────────

def plot_umap_by_sample(
    adata,
    obs_key,
    out_path,
    fig_title,
    preferred_order,
    context_adata=None,
):
    """
    Draw a grid of per-sample UMAPs coloured by obs_key.

    Parameters
    ----------
    adata:
        AnnData to split by sample and colour.
    obs_key:
        Column in adata.obs to use for colouring ('cell_type' or
        'cell_type_distal').
    out_path:
        Output PDF path.
    fig_title:
        Suptitle for the figure.
    preferred_order:
        Display order for the legend and overlay order.
    context_adata:
        AnnData whose full UMAP is used for the grey background.
        Defaults to adata (i.e. the same cells).
    """
    if context_adata is None:
        context_adata = adata

    cx, cy = _umap_coords(context_adata)
    xlim, ylim = _axis_limits(cx, cy)

    samples = sorted(adata.obs["sample"].unique())
    n = len(samples)
    ncols = min(NCOLS, n)
    nrows = math.ceil(n / ncols)

    # Colour map: cell type → hex colour
    types_present = set(adata.obs[obs_key].dropna().unique())
    ordered_types = _type_order(types_present, preferred_order)
    color_map = {t: get_hex(t) for t in ordered_types}

    subplot_w, subplot_h = 3.5, 3.5
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(ncols * subplot_w, nrows * subplot_h),
        squeeze=False,
    )
    axes_flat = axes.flatten()

    for idx, sample in enumerate(samples):
        ax = axes_flat[idx]
        mask = (adata.obs["sample"] == sample).values

        # Grey background: full dataset UMAP context
        ax.scatter(cx, cy, c=BACKGROUND_COLOR, s=BG_SIZE,
                   linewidths=0, rasterized=True, zorder=1)

        # Foreground: this sample's cells, layered by cell type
        sx, sy = _umap_coords(adata)
        for ct in ordered_types:
            ct_mask = mask & (adata.obs[obs_key] == ct).values
            if ct_mask.sum() == 0:
                continue
            ax.scatter(
                sx[ct_mask], sy[ct_mask],
                c=color_map[ct], s=FG_SIZE,
                linewidths=0, rasterized=True, zorder=2,
            )

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_title(_sample_label(sample), fontsize=10, pad=4)
        ax.set_axis_off()

    # Hide unused subplots
    for idx in range(n, len(axes_flat)):
        axes_flat[idx].set_visible(False)

    # Shared legend
    legend_handles = [
        mpatches.Patch(facecolor=color_map[t], label=t)
        for t in ordered_types
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=min(len(ordered_types), 6),
        frameon=False,
        fontsize=9,
    )

    fig.suptitle(fig_title, fontsize=13, y=1.01)
    plt.tight_layout()
    out_path = Path(out_path)
    plt.savefig(out_path, bbox_inches="tight", dpi=FIG_DPI)
    plt.close("all")
    print(f"  Saved → {out_path}")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = arg_parse()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 0

    print(f"Reading D7+5: {args.d7_5}")
    adata_d5 = sc.read_h5ad(args.d7_5)
    print(f"  {len(adata_d5):,} cells")

    print(f"Reading D7+11: {args.d7_11}")
    adata_d11 = sc.read_h5ad(args.d7_11)
    print(f"  {len(adata_d11):,} cells")

    # ── D7+5 ──
    print("\nPlotting D7+5…")
    plot_umap_by_sample(
        adata_d5,
        obs_key="cell_type",
        out_path=out_dir / "D7_5_umap_by_sample.pdf",
        fig_title="D7+5 — cell type by sample",
        preferred_order=CELL_TYPE_ORDER,
    )

    # ── D7+11 ──
    print("Plotting D7+11…")
    plot_umap_by_sample(
        adata_d11,
        obs_key="cell_type",
        out_path=out_dir / "D7_11_umap_by_sample.pdf",
        fig_title="D7+11 — cell type by sample",
        preferred_order=CELL_TYPE_ORDER,
    )

    # ── D7+11 distal subtypes ──
    if "cell_type_distal" not in adata_d11.obs.columns:
        warnings.warn("No cell_type_distal column in D7+11 data — skipping distal UMAP")
    else:
        assigned = adata_d11.obs["cell_type_distal"].notna()
        if assigned.sum() == 0:
            warnings.warn("No cells have a cell_type_distal value — skipping distal UMAP")
        else:
            print("Plotting D7+11 distal subtypes…")
            adata_distal = adata_d11[assigned]
            plot_umap_by_sample(
                adata_distal,
                obs_key="cell_type_distal",
                out_path=out_dir / "D7_11_distal_umap_by_sample.pdf",
                fig_title="D7+11 distal subtypes by sample",
                preferred_order=DISTAL_CLUSTER_ORDER,
                context_adata=adata_d11,  # grey bg = full D7+11 UMAP
            )

    print("\nDone.")


if __name__ == "__main__":
    main()
