#!/usr/bin/env python3
"""
Generate horizontal stacked proportion barplots for D7+5, D7+11, and
D7+11 distal subtypes.

Each figure has one horizontal bar per sample (in canonical FGF/WNT order,
top to bottom).  Bars are coloured by cell type and scaled to 100%.
Vertical tick marks appear at 20 %, 40 %, 60 %, 80 %, and 100 %.

Outputs (PNG, 300 dpi):
    D7_5_proportions.png
    D7_11_proportions.png
    D7_11_distal_proportions.png

Usage:
    python figures/plot_proportions.py \\
        --d7-5      <path>/D7_5_classified.h5ad \\
        --d7-11     <path>/D7_11_classified.h5ad \\
        --output-dir figures/output/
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
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent.parent / "cell_classification"))
from colour_map import get_hex  # noqa: E402

from constants import (  # noqa: E402
    SAMPLE_RENAME, SAMPLE_ORDER,
    CELL_TYPE_ORDER, DISTAL_CLUSTER_ORDER, NAMED_TO_CLUSTER,
)

FIG_DPI    = 300
BAR_HEIGHT = 0.65   # fraction of the y-slot used by each bar

D7_5_SUBSET  = ["Distal RV", "ED", "NPC1", "NPC2", "PTA", "RV/CSB"]
D7_11_SUBSET = ["DT", "LOH", "EDT", "EPT", "EPod", "EN", "NPC"]


def _normalise_distal_clusters(adata):
    """Remap named cell_type_distal values to 'Cluster N' labels if needed.

    Fully processed h5ads already have Cluster N values; this is a no-op in
    that case. When loading an h5ad that still contains the source names
    (LOH/Macula Densa, TAL, …) — e.g. in --figures-only mode — the remapping
    is applied so downstream plots use the correct labels and colours.
    """
    if "cell_type_distal" not in adata.obs.columns:
        return
    adata.obs["cell_type_distal"] = (
        adata.obs["cell_type_distal"].astype(object).replace(NAMED_TO_CLUSTER)
    )


# ─── Helpers (shared with plot_umaps.py) ─────────────────────────────────────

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
    suffix = re.sub(r"^D7_\d+_", "", raw_sample)
    return SAMPLE_RENAME.get(suffix, suffix)


def _ordered_samples(adata):
    """Return (raw_name, display_label) pairs in SAMPLE_ORDER."""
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


# ─── Core plotting function ───────────────────────────────────────────────────

def plot_proportions(adata, obs_key, out_path, preferred_order):
    """
    Horizontal stacked proportion barplot, one row per sample.
    Samples appear top-to-bottom in canonical order.
    X-axis tick marks at 20, 40, 60, 80, 100 %.
    """
    ordered_samples = _ordered_samples(adata)
    raw_order     = [r for r, _ in ordered_samples]
    display_order = [d for _, d in ordered_samples]
    n = len(ordered_samples)

    # ── Proportions ──────────────────────────────────────────────────────────
    counts = (
        adata.obs.groupby("sample", observed=True)[obs_key]
        .value_counts()
        .unstack(fill_value=0)
    )
    props = counts.div(counts.sum(axis=1), axis=0) * 100
    props = props.reindex(raw_order)
    props.index = display_order

    types_present = set(adata.obs[obs_key].dropna().unique())
    ordered_types = _type_order(types_present, preferred_order)
    props = props.reindex(columns=ordered_types, fill_value=0)
    color_map = {t: get_hex(t) for t in ordered_types}

    # ── Figure ───────────────────────────────────────────────────────────────
    fig_h = max(2.5, n * 0.7 + 1.8)
    fig, ax = plt.subplots(figsize=(8, fig_h))

    y_pos  = np.arange(n)
    lefts  = np.zeros(n)

    for ct in ordered_types:
        values = props[ct].values
        ax.barh(y_pos, values, left=lefts,
                height=BAR_HEIGHT, color=color_map[ct],
                edgecolor="none")
        lefts += values

    # ── Y-axis: samples top-to-bottom ────────────────────────────────────────
    ax.set_yticks(y_pos)
    ax.set_yticklabels(display_order, fontsize=9)
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)

    # ── X-axis: 0–100 % with ticks at 20 % intervals ────────────────────────
    ax.set_xlim(0, 100)
    ax.set_xticks([20, 40, 60, 80, 100])
    ax.set_xticklabels(["20%", "40%", "60%", "80%", "100%"], fontsize=9)
    ax.set_xlabel("Proportion of cells", fontsize=10)

    # Light gridlines at tick positions, behind bars
    for x in [20, 40, 60, 80, 100]:
        ax.axvline(x=x, color="white", linewidth=0.8, zorder=0)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    # ── Legend ───────────────────────────────────────────────────────────────
    legend_handles = [
        mpatches.Patch(facecolor=color_map[t], label=t) for t in ordered_types
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.04),
        ncol=min(len(ordered_types), 6),
        frameon=False,
        fontsize=8,
    )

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
    _normalise_distal_clusters(adata_d11)

    print("\nPlotting D7+5 proportions (all groups)…")
    plot_proportions(
        adata_d5,
        obs_key="cell_type",
        out_path=out_dir / "D7_5_proportions.png",
        preferred_order=CELL_TYPE_ORDER,
    )

    print("Plotting D7+5 proportions (subset)…")
    plot_proportions(
        adata_d5[adata_d5.obs["cell_type"].isin(D7_5_SUBSET)],
        obs_key="cell_type",
        out_path=out_dir / "D7_5_proportions_kidneyonly.png",
        preferred_order=CELL_TYPE_ORDER,
    )

    print("Plotting D7+11 proportions (all groups)…")
    plot_proportions(
        adata_d11,
        obs_key="cell_type",
        out_path=out_dir / "D7_11_proportions.png",
        preferred_order=CELL_TYPE_ORDER,
    )

    print("Plotting D7+11 proportions (subset)…")
    plot_proportions(
        adata_d11[adata_d11.obs["cell_type"].isin(D7_11_SUBSET)],
        obs_key="cell_type",
        out_path=out_dir / "D7_11_proportions_kidneyonly.png",
        preferred_order=CELL_TYPE_ORDER,
    )

    if "cell_type_distal" not in adata_d11.obs.columns:
        warnings.warn("No cell_type_distal column — skipping distal proportions")
    else:
        assigned = adata_d11.obs["cell_type_distal"].str.startswith("Cluster", na=False)
        if assigned.sum() == 0:
            warnings.warn("No cells have Cluster* cell_type_distal — skipping distal proportions")
        else:
            print("Plotting D7+11 distal proportions…")
            plot_proportions(
                adata_d11[assigned],
                obs_key="cell_type_distal",
                out_path=out_dir / "D7_11_distal_proportions.png",
                preferred_order=list(reversed(DISTAL_CLUSTER_ORDER)),
            )

    print("\nDone.")


if __name__ == "__main__":
    main()
