#!/usr/bin/env python3
"""
Apply reference UMAP embeddings and Leiden cluster labels to an integrated h5ad.

Barcodes are matched exactly between the CSV (produced from the reference
dataset) and the new integrated object. Unmatched barcodes keep their existing
X_umap and leiden values; a summary of the match rate is printed.

Usage:
    python apply_reference_embeddings.py \
        --input  D7_5_integrated.h5ad \
        --csv    reference_embeddings/D7_5_embeddings.csv \
        --output D7_5_integrated.h5ad
"""

import argparse
import sys
import pandas as pd
import numpy as np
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


def main():
    args = arg_parse()

    print(f"Reading {args.input}")
    adata = ad.read_h5ad(args.input)

    print(f"Reading reference CSV {args.csv}")
    ref = pd.read_csv(args.csv, index_col="barcode")

    common = adata.obs_names.intersection(ref.index)
    n_total   = len(adata)
    n_matched = len(common)
    pct = 100 * n_matched / n_total if n_total else 0.0
    print(f"Matched {n_matched:,} / {n_total:,} barcodes ({pct:.1f}%)")

    if n_matched == 0:
        print("WARNING: no barcodes matched — writing output unchanged", file=sys.stderr)
        adata.write_h5ad(args.output, compression="gzip")
        return

    # Start from existing embeddings so unmatched cells keep their values
    umap = adata.obsm["X_umap"].copy() if "X_umap" in adata.obsm \
        else np.full((n_total, 2), np.nan)

    leiden = adata.obs["leiden"].copy() if "leiden" in adata.obs \
        else pd.Series([""] * n_total, index=adata.obs_names, dtype=str)

    # Overwrite matched cells in observation order
    match_mask    = adata.obs_names.isin(common)
    match_idx     = np.where(match_mask)[0]
    match_barcodes = adata.obs_names[match_idx]

    umap[match_idx, :]   = ref.loc[match_barcodes, ["umap_1", "umap_2"]].values
    leiden.iloc[match_idx] = ref.loc[match_barcodes, "leiden"].astype(str).values

    adata.obsm["X_umap"] = umap
    adata.obs["leiden"]  = leiden.values

    unmatched = n_total - n_matched
    if unmatched:
        print(f"  {unmatched:,} unmatched barcodes retain existing embeddings")

    print(f"Writing {args.output}")
    adata.write_h5ad(args.output, compression="gzip")
    print("Done.")


if __name__ == "__main__":
    main()
