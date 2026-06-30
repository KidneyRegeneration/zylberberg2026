#!/usr/bin/env python3
"""
Generate per-sample UMAP figures for D7+5, D7+11, and D7+11 distal subtypes.

Each figure has one subplot per sample in the canonical FGF/WNT order.
Cells are coloured by cell type using the shared CELL_TYPE_COLOURS palette.
No grey background — only the cells of interest are plotted.

Three output PNGs:
  D7_5_umap_by_sample.png
  D7_11_umap_by_sample.png
  D7_11_distal_umap_by_sample.png  (only cells with a cell_type_distal value)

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
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent.parent / "cell_classification"))
from colour_map import get_hex  # noqa: E402

# ─── Canonical sample ordering and display names ───────────────────────────────

# Maps the raw suffix (after stripping the D7_{n}_ prefix) to the display label.
SAMPLE_RENAME = {
    "F9H":       "FGF9_WNTOFF",
    "F10H":      "FGF10_WNTOFF",
    "F8bH":      "FGF8b_WNTOFF",
    "F9HC":      "FGF9_WNTON",
    "F10HC":     "FGF10_WNTON",
    "F8bHC":     "FGF8b_WNTON",
    "F10_F8bHC": "FGF10+8B_WNTON",
}

SAMPLE_ORDER = [
    "FGF9_WNTOFF",
    "FGF10_WNTOFF",
    "FGF8b_WNTOFF",
    "FGF9_WNTON",
    "FGF10_WNTON",
    "FGF8b_WNTON",
    "FGF10+8B_WNTON",
]

# ─── Cell type display ordering ───────────────────────────────────────────────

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

# ─── Layout / style ───────────────────────────────────────────────────────────

POINT_SIZE  = 2      # pt²
FIG_DPI     = 300
NCOLS       = 4      # subplots per row
SUBPLOT_W   = 3.5    # inches
SUBPLOT_H   = 3.5    # inches


# ─── Helpers ──────────────────────────────────────────────────────────────────

def arg_parse():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--d7-5",       required=True,  help="D7_5_classified.h5ad")
    p.add_argument("--d7-11",      required=True,  help="D7_11_classified.h5ad")
    p.add_argument("--output-dir", required=True,  help="Directory for output PNGs")
    return p.parse_args()


def _display_name(raw_sample: str) -> str:
    """Convert a raw sample obs value to its canonical display label."""
    suffix = re.sub(r"^D7_\d+_", "", raw_sample)
    return SAMPLE_RENAME.get(suffix, suffix)


def _ordered_samples(adata):
    """
    Return (raw_sample_name, display_label) pairs in SAMPLE_ORDER.
    Warns about any samples present in the data but not in SAMPLE_ORDER.
    """
    raw_samples = adata.obs["sample"].unique()
    label_to_raw = {_display_name(s): s for s in raw_samples}

    ordered = []
    for label in SAMPLE_ORDER:
        if label in label_to_raw:
            ordered.append((label_to_raw[label], label))

    missing = set(label_to_raw) - {lab for _, lab in ordered}
    if missing:
        warnings.warn(f"Samples not in SAMPLE_ORDER (appended at end): {sorted(missing)}")
        for label in sorted(missing):
            ordered.append((label_to_raw[label], label))

    return ordered


def _type_order(types_present, preferred_order):
    ordered = [t for t in preferred_order if t in types_present]
    ordered += sorted(types_present - set(preferred_order))
    return ordered


def _axis_limits(adata, pad=0.05):
    x = adata.obsm["X_umap"][:, 0]
    y = adata.obsm["X_umap"][:, 1]
    xr, yr = x.max() - x.min(), y.max() - y.min()
    return (
        (x.min() - xr * pad, x.max() + xr * pad),
        (y.min() - yr * pad, y.max() + yr * pad),
    )


# ─── Core plotting function ───────────────────────────────────────────────────

def plot_umap_by_sample(adata, obs_key, out_path, fig_title, preferred_order, point_size=2):
    """
    One subplot per sample in canonical order, coloured by obs_key.
    Only the sample's own cells are plotted — no grey background.
    Axis limits are consistent across all subplots (derived from full adata).
    """
    xlim, ylim = _axis_limits(adata)
    samples = _ordered_samples(adata)
    n = len(samples)
    ncols = min(NCOLS, n)
    nrows = math.ceil(n / ncols)

    types_present = set(adata.obs[obs_key].dropna().unique())
    ordered_types = _type_order(types_present, preferred_order)
    color_map = {t: get_hex(t) for t in ordered_types}

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(ncols * SUBPLOT_W, nrows * SUBPLOT_H),
        squeeze=False,
    )
    axes_flat = axes.flatten()

    umap_x = adata.obsm["X_umap"][:, 0]
    umap_y = adata.obsm["X_umap"][:, 1]

    for idx, (raw_sample, display_label) in enumerate(samples):
        ax = axes_flat[idx]
        sample_mask = (adata.obs["sample"] == raw_sample).values

        for ct in ordered_types:
            ct_mask = sample_mask & (adata.obs[obs_key] == ct).values
            if ct_mask.sum() == 0:
                continue
            ax.scatter(
                umap_x[ct_mask], umap_y[ct_mask],
                c=color_map[ct], s=point_size,
                linewidths=0, rasterized=True,
            )

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_title(display_label, fontsize=10, pad=4)
        ax.set_axis_off()

    for idx in range(n, len(axes_flat)):
        axes_flat[idx].set_visible(False)

    legend_handles = [
        mpatches.Patch(facecolor=color_map[t], label=t) for t in ordered_types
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
    plt.savefig(Path(out_path), bbox_inches="tight", dpi=FIG_DPI)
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

    print("\nPlotting D7+5…")
    plot_umap_by_sample(
        adata_d5,
        obs_key="cell_type",
        out_path=out_dir / "D7_5_umap_by_sample.png",
        fig_title="D7+5 — cell type by sample",
        preferred_order=CELL_TYPE_ORDER,
        point_size=POINT_SIZE
    )

    print("Plotting D7+11…")
    plot_umap_by_sample(
        adata_d11,
        obs_key="cell_type",
        out_path=out_dir / "D7_11_umap_by_sample.png",
        fig_title="D7+11 — cell type by sample",
        preferred_order=CELL_TYPE_ORDER,
        point_size=POINT_SIZE
    )

    if "cell_type_distal" not in adata_d11.obs.columns:
        warnings.warn("No cell_type_distal column — skipping distal UMAP")
    else:
        assigned = adata_d11.obs["cell_type_distal"].notna()
        if assigned.sum() == 0:
            warnings.warn("No cells have cell_type_distal — skipping distal UMAP")
        else:
            print("Plotting D7+11 distal subtypes…")
            plot_umap_by_sample(
                adata_d11[assigned],
                obs_key="cell_type_distal",
                out_path=out_dir / "D7_11_distal_umap_by_sample.png",
                fig_title="D7+11 distal subtypes by sample",
                preferred_order=DISTAL_CLUSTER_ORDER,
                point_size=6
            )

    print("\nDone.")


if __name__ == "__main__":
    main()
