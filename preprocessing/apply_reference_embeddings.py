#!/usr/bin/env python3
"""
Apply reference UMAP embeddings and Leiden cluster labels to an integrated h5ad.

Matching uses a composite key of {16-char-barcode}_{sample_name} to handle the
case where the reference dataset used 24-char Flex barcodes (16-char cell barcode
+ 8-char plex barcode) while the new pipeline produces 16-char barcodes, and
where the _N sample-index suffixes differ between the two integrations.

The reference CSV must contain columns: barcode, sample, umap_1, umap_2, leiden.
Unmatched barcodes retain their existing X_umap and leiden values.

Outputs (written to the same directory as --output):
  <output>.h5ad      — updated AnnData object
  <output>_umap.png  — side-by-side UMAP coloured by Leiden, before vs after

Usage:
    python apply_reference_embeddings.py \\
        --input  D7_5_integrated.h5ad \\
        --csv    reference_embeddings/D7_5_embeddings.csv \\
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
    parser.add_argument("-c", "--csv",    required=True, help="Reference embeddings CSV")
    parser.add_argument("-o", "--output", required=True, help="Output h5ad path")
    return parser.parse_args()


def _build_query_keys(adata, ref_has_sample):
    """
    Build a per-cell lookup key for the new integration object.

    If the reference CSV has a 'sample' column we match on
    {16-char-barcode}_{sample_name}, which is robust to different _N
    orderings and different barcode lengths between the two datasets.
    Otherwise we fall back to the raw obs_names.
    """
    if not ref_has_sample:
        return pd.Series(adata.obs_names, index=adata.obs_names)

    if "sample" not in adata.obs.columns:
        raise ValueError(
            "Reference CSV has a 'sample' column but the integrated h5ad has no "
            "'sample' column in obs. Cannot build composite match key."
        )

    # Strip everything after (and including) the first '-' then take 16 chars,
    # then re-attach '-1' so the key looks like 'ACGTACGTACGTACGT-1_{sample}'.
    bc16 = pd.Series(adata.obs_names, index=adata.obs_names).str.split("-").str[0].str[:16]
    sample = adata.obs["sample"].astype(str)
    return bc16 + "-1_" + sample


def _build_ref_index(ref):
    """
    Index the reference DataFrame by the same composite key format.
    Returns (ref_indexed, has_sample).
    """
    if "sample" in ref.columns:
        ref = ref.copy()
        # barcode column is already the 16-char form (set by extract script)
        ref["_key"] = ref["barcode"] + "_" + ref["sample"].astype(str)
        return ref.set_index("_key"), True

    # Legacy CSVs without sample column: fall back to raw barcode
    print("WARNING: reference CSV has no 'sample' column — falling back to "
          "direct barcode matching (match rate may be low)", file=sys.stderr)
    return ref.set_index("barcode"), False


def _cluster_order(labels):
    try:
        return sorted(set(labels), key=int)
    except ValueError:
        return sorted(set(labels))


def _draw_umap(ax, coords, labels, clusters, palette, title):
    valid = ~np.any(np.isnan(coords), axis=1)
    cv, lv = coords[valid], np.asarray(labels)[valid]
    for cluster in clusters:
        mask = lv == cluster
        ax.scatter(cv[mask, 0], cv[mask, 1],
                   c=[palette[cluster]], s=1, alpha=0.4,
                   linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("UMAP 1", fontsize=9)
    ax.set_ylabel("UMAP 2", fontsize=9)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=7)


def plot_comparison(umap_before, leiden_before, umap_after, leiden_after,
                    out_path, timepoint=""):
    all_clusters = _cluster_order(list(leiden_before) + list(leiden_after))
    n = len(all_clusters)
    cmap = plt.get_cmap("tab20" if n <= 20 else "hsv", n)
    palette = {c: cmap(i) for i, c in enumerate(all_clusters)}

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    tp = f" — {timepoint}" if timepoint else ""
    _draw_umap(axes[0], umap_before, leiden_before, all_clusters, palette,
               f"Before (integration){tp}")
    _draw_umap(axes[1], umap_after,  leiden_after,  all_clusters, palette,
               f"After (reference embeddings){tp}")

    handles = [mpatches.Patch(color=palette[c], label=c) for c in all_clusters]
    fig.legend(handles=handles, title="Leiden", loc="center right",
               bbox_to_anchor=(1.0, 0.5), fontsize=8, title_fontsize=9,
               frameon=True)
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

    umap_before   = adata.obsm["X_umap"].copy() if "X_umap" in adata.obsm \
        else np.full((len(adata), 2), np.nan)
    leiden_before = adata.obs["leiden"].astype(str).values.copy() if "leiden" in adata.obs \
        else np.full(len(adata), "")

    print(f"Reading reference CSV {args.csv}")
    ref = pd.read_csv(args.csv)

    ref_lookup, has_sample = _build_ref_index(ref)
    query_keys = _build_query_keys(adata, has_sample)

    n_total   = len(adata)
    match_mask = query_keys.isin(ref_lookup.index)
    n_matched  = match_mask.sum()
    pct        = 100 * n_matched / n_total if n_total else 0.0
    print(f"Matched {n_matched:,} / {n_total:,} barcodes ({pct:.1f}%)")

    if n_matched == 0:
        print("WARNING: no barcodes matched — writing output unchanged", file=sys.stderr)
        adata.write_h5ad(args.output, compression="gzip")
        return

    umap   = umap_before.copy()
    leiden = adata.obs["leiden"].copy() if "leiden" in adata.obs \
        else pd.Series([""] * n_total, index=adata.obs_names, dtype=str)

    match_idx  = np.where(match_mask.values)[0]
    match_keys = query_keys.iloc[match_idx].values

    umap[match_idx, :]     = ref_lookup.loc[match_keys, ["umap_1", "umap_2"]].values
    leiden.iloc[match_idx] = ref_lookup.loc[match_keys, "leiden"].astype(str).values

    unmatched = n_total - n_matched
    if unmatched:
        print(f"  {unmatched:,} unmatched barcodes retain existing embeddings")

    adata.obsm["X_umap"] = umap
    adata.obs["leiden"]  = leiden.values

    print(f"Writing {args.output}")
    adata.write_h5ad(args.output, compression="gzip")

    plot_comparison(
        umap_before, leiden_before,
        umap, leiden.astype(str).values,
        plot_path, timepoint,
    )

    print("Done.")


if __name__ == "__main__":
    main()
