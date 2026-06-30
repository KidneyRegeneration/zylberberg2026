#!/usr/bin/env python3
"""
Apply reference UMAP embeddings and Leiden cluster labels to an integrated h5ad.

Barcodes are matched exactly between the CSV (produced from the reference
dataset) and the new integrated object. Unmatched barcodes keep their existing
X_umap and leiden values; a summary of the match rate is printed.

Outputs (written to the same directory as --output):
  <output>.h5ad   — updated AnnData object
  <output>_umap.png — side-by-side UMAP coloured by Leiden, before vs after

Usage:
    python apply_reference_embeddings.py \
        --input  D7_5_integrated.h5ad \
        --csv    reference_embeddings/D7_5_embeddings.csv \
        --output D7_5_integrated_reference_embeddings.h5ad
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import anndata as ad


def arg_parse():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-i", "--input",  required=True, help="Input integrated h5ad")
    parser.add_argument("-c", "--csv",    required=True, help="Reference embeddings CSV (barcode,umap_1,umap_2,leiden)")
    parser.add_argument("-o", "--output", required=True, help="Output h5ad path")
    return parser.parse_args()


def _cluster_order(labels):
    """Sort cluster label strings numerically where possible, else lexicographically."""
    try:
        return sorted(set(labels), key=int)
    except ValueError:
        return sorted(set(labels))


def _draw_umap(ax, coords, labels, clusters, palette, title):
    """Scatter one UMAP panel, one cluster at a time so each colour is distinct."""
    valid = ~np.any(np.isnan(coords), axis=1)
    coords_v = coords[valid]
    labels_v = np.asarray(labels)[valid]

    for cluster in clusters:
        mask = labels_v == cluster
        ax.scatter(
            coords_v[mask, 0], coords_v[mask, 1],
            c=[palette[cluster]],
            s=1, alpha=0.4, linewidths=0, rasterized=True,
        )

    ax.set_title(title, fontsize=11)
    ax.set_xlabel("UMAP 1", fontsize=9)
    ax.set_ylabel("UMAP 2", fontsize=9)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=7)


def plot_comparison(umap_before, leiden_before, umap_after, leiden_after, out_path, timepoint=""):
    all_clusters = _cluster_order(list(leiden_before) + list(leiden_after))
    n = len(all_clusters)
    cmap = plt.get_cmap("tab20" if n <= 20 else "hsv", n)
    palette = {c: cmap(i) for i, c in enumerate(all_clusters)}

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    title = f" — {timepoint}" if timepoint else ""

    _draw_umap(axes[0], umap_before, leiden_before, all_clusters, palette,
               f"Before (integration){title}")
    _draw_umap(axes[1], umap_after,  leiden_after,  all_clusters, palette,
               f"After (reference embeddings){title}")

    handles = [
        mpatches.Patch(color=palette[c], label=c) for c in all_clusters
    ]
    fig.legend(handles=handles, title="Leiden", loc="center right",
               bbox_to_anchor=(1.0, 0.5), fontsize=8, title_fontsize=9,
               frameon=True, markerscale=1.5)

    plt.tight_layout(rect=[0, 0, 0.92, 1])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved UMAP comparison → {out_path}")


def main():
    args = arg_parse()

    out_path  = Path(args.output)
    plot_path = out_path.parent / (out_path.stem + "_umap.png")
    timepoint = out_path.stem.replace("_integrated_reference_embeddings", "")

    print(f"Reading {args.input}")
    adata = ad.read_h5ad(args.input)

    # Capture original embeddings for the "before" panel
    umap_before   = adata.obsm["X_umap"].copy() if "X_umap" in adata.obsm \
        else np.full((len(adata), 2), np.nan)
    leiden_before = adata.obs["leiden"].astype(str).values.copy() if "leiden" in adata.obs \
        else np.full(len(adata), "")

    print(f"Reading reference CSV {args.csv}")
    ref = pd.read_csv(args.csv, index_col="barcode")

    common    = adata.obs_names.intersection(ref.index)
    n_total   = len(adata)
    n_matched = len(common)
    pct       = 100 * n_matched / n_total if n_total else 0.0
    print(f"Matched {n_matched:,} / {n_total:,} barcodes ({pct:.1f}%)")

    if n_matched == 0:
        print("WARNING: no barcodes matched — writing output unchanged", file=sys.stderr)
        adata.write_h5ad(args.output, compression="gzip")
        return

    # Start from existing embeddings so unmatched cells keep their values
    umap   = umap_before.copy()
    leiden = adata.obs["leiden"].copy() if "leiden" in adata.obs \
        else pd.Series([""] * n_total, index=adata.obs_names, dtype=str)

    match_idx      = np.where(adata.obs_names.isin(common))[0]
    match_barcodes = adata.obs_names[match_idx]

    umap[match_idx, :]     = ref.loc[match_barcodes, ["umap_1", "umap_2"]].values
    leiden.iloc[match_idx] = ref.loc[match_barcodes, "leiden"].astype(str).values

    adata.obsm["X_umap"] = umap
    adata.obs["leiden"]  = leiden.values

    unmatched = n_total - n_matched
    if unmatched:
        print(f"  {unmatched:,} unmatched barcodes retain existing embeddings")

    print(f"Writing {args.output}")
    adata.write_h5ad(args.output, compression="gzip")

    plot_comparison(
        umap_before,  leiden_before,
        umap,         leiden.astype(str).values,
        plot_path,    timepoint,
    )

    print("Done.")


if __name__ == "__main__":
    main()
