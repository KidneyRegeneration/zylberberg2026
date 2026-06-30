#!/usr/bin/env python3
"""
Cell classification for the D7+5 integrated dataset.

Assigns cell types to Leiden clusters using the mapping established in the
reference analysis, then produces:
  - UMAP plots coloured by Leiden cluster, cell type, and CHIR condition
  - Multi-panel UMAP of individual marker genes
  - Stacked violin plot of marker genes grouped by cell type
  - Classified h5ad with cell_type and chir columns

WARNING: Leiden cluster labels MUST come from the reference dataset.
Run apply_reference_embeddings.py before this script; the leiden column in the
input h5ad must be the one transferred from the reference. Running on
integration-derived clusters will produce incorrect cell type assignments.

Usage:
    python classify_D7_5.py \\
        --input  path/to/D7_5_integrated_reference_embeddings.h5ad \\
        --output-dir cell_classification/D7_5/
"""

import argparse
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
import seaborn as sns

from colour_map import apply_colormap

# ─── Leiden cluster → cell type ──────────────────────────────────────────────
# Established by manual inspection of marker gene expression per cluster in the
# reference dataset. Clusters 1, 4, and 8 are all NPC2 based on shared marker
# profiles (SIX1, SIX2, CITED1, GDNF, EYA1, SALL1).
LEIDEN_TO_CELL_TYPE = {
    "0":  "Stroma",
    "1":  "NPC2",
    "2":  "PTA",
    "3":  "Distal RV",
    "4":  "NPC2",
    "5":  "NPC1",
    "6":  "RV/CSB",
    "7":  "ED",
    "8":  "NPC2",
    "9":  "NC",
    "10": "Unassigned1",
    "11": "Endo",
}

# Preferred display order on the violin y-axis
CELL_TYPE_ORDER = [
    "NPC1", "NPC2", "PTA", "RV/CSB", "Distal RV",
    "ED", "Unassigned1", "NC", "Stroma", "Endo",
]

# Genes shown individually on UMAP
MARKER_GENES = [
    "GDNF", "EYA1", "SALL1",
    "SIX1", "SIX2", "CITED1", "LYPD1", "WASF3",
    "WT1", "FOXC2",
    "PAX2", "EPCAM", "LHX1",
    "HNF1B", "POU3F3", "TFAP2A", "FGF8",
    "PDGFRA", "PDGFRB", "TWIST1",
    "SOX2", "PAX3",
    "KDR",
]

# Grouped marker genes for the stacked violin
VIOLIN_GENES = {
    "IM":                    ["GDNF", "EYA1", "SALL1"],
    "NPC":                   ["SIX1", "ITGA8", "SIX2", "CITED1"],
    "Committed Progenitors": ["WT1", "LYPD1", "DLL1"],
    "RV/CSB":                ["PAX2", "EPCAM", "LHX1"],
    "ED":                   ["HNF1B", "POU3F3", "TFAP2A", "FGF8"],
    "Stroma":                ["PDGFRA", "PDGFRB", "TWIST1"],
    "Off-target":            ["SOX2", "PAX3"],
    "Endo":                  ["KDR"],
}


# ─── Helpers ─────────────────────────────────────────────────────────────────

def arg_parse():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="D7_5_integrated_reference_embeddings.h5ad produced by "
             "apply_reference_embeddings.py",
    )
    parser.add_argument(
        "-o", "--output-dir", required=True,
        help="Directory for all output files",
    )
    return parser.parse_args()


def _available_genes(gene_list, var_names, context=""):
    """Return only genes present in the dataset; warn about any that are missing."""
    all_genes = set(var_names)
    missing = [g for g in gene_list if g not in all_genes]
    if missing:
        tag = f" ({context})" if context else ""
        warnings.warn(f"Genes not found in dataset{tag}: {missing}")
    return [g for g in gene_list if g in all_genes]


def _use_raw(adata):
    """True if adata.raw is set and contains useful gene expression."""
    return adata.raw is not None


def _save_close(path):
    plt.savefig(path, bbox_inches="tight", dpi=150)
    plt.close("all")
    print(f"  Saved → {path}")


# ─── Classification ───────────────────────────────────────────────────────────

def assign_cell_types(adata):
    observed = set(adata.obs["leiden"].astype(str).unique())
    unexpected = observed - set(LEIDEN_TO_CELL_TYPE.keys())
    if unexpected:
        warnings.warn(
            f"Leiden clusters not in the classification map: {sorted(unexpected)}. "
            "These cells will be labelled 'Unclassified'."
        )
    adata.obs["cell_type"] = (
        adata.obs["leiden"]
        .astype(str)
        .map(LEIDEN_TO_CELL_TYPE)
        .fillna("Unclassified")
        .astype("category")
    )


def assign_chir(adata):
    """Derive CHIR condition (H / HC) from the sample name suffix."""
    import pandas as pd
    chir_values = np.where(
        adata.obs["sample"].str.endswith("HC"), "HC",
        np.where(adata.obs["sample"].str.endswith("H"), "H", "unknown"),
    )
    adata.obs["chir"] = pd.Categorical(chir_values, categories=["H", "HC", "unknown"])


# ─── Plots ────────────────────────────────────────────────────────────────────

def plot_umaps(adata, out_dir):
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)
    use_raw = _use_raw(adata)

    apply_colormap(adata, "cell_type")

    for color, title, fname in [
        ("leiden",    "Leiden clusters",  "umap_leiden.png"),
        ("cell_type", "Cell type",        "umap_cell_type.png"),
        ("chir",      "CHIR condition",   "umap_chir.png"),
    ]:
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.umap(adata, color=color, ax=ax, show=False, title=title)
        _save_close(out_dir / fname)

    # Multi-panel marker gene UMAP
    genes = _available_genes(MARKER_GENES, adata.var_names, "marker genes UMAP")
    if genes:
        ncols = 6
        sc.pl.umap(adata, color=genes, use_raw=use_raw,
                   ncols=ncols, show=False, s=10)
        _save_close(out_dir / "umap_marker_genes.png")


def plot_stacked_violin(adata, out_dir):
    # Keep only genes that exist in the dataset
    var_names = (adata.raw.var_names if _use_raw(adata) else adata.var_names)
    violin_genes = {
        group: _available_genes(genes, var_names, group)
        for group, genes in VIOLIN_GENES.items()
    }
    violin_genes = {k: v for k, v in violin_genes.items() if v}

    # Build category order from only what is present in the data
    present = set(adata.obs["cell_type"].unique())
    categories_order = [c for c in CELL_TYPE_ORDER if c in present]
    extras = sorted(present - set(CELL_TYPE_ORDER))
    categories_order += extras

    custom_cmap = sns.blend_palette(["#ebdaff", "#a07beb", "#340072"], as_cmap=True)

    sc.pl.stacked_violin(
        adata,
        violin_genes,
        groupby="cell_type",
        cmap=custom_cmap,
        vmin=0, vmax=1,
        dendrogram=False,
        show=False,
        categories_order=categories_order,
    )
    out = out_dir / "D7_5_violin.cell_type.svg"
    plt.savefig(out, bbox_inches="tight", dpi=300)
    plt.close("all")
    print(f"  Saved → {out}")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = arg_parse()

    print(
        "\nWARNING: This script expects Leiden labels transferred from the "
        "reference\n"
        "         dataset via apply_reference_embeddings.py. Do not run on\n"
        "         raw integration output — cell type assignments will be wrong.\n",
        file=sys.stderr,
    )

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 1

    print(f"Reading {args.input}")
    adata = sc.read_h5ad(args.input)
    print(f"  {len(adata):,} cells  ·  {adata.n_vars:,} genes")

    if "leiden" not in adata.obs.columns:
        print("ERROR: no 'leiden' column in obs. "
              "Has apply_reference_embeddings.py been run?", file=sys.stderr)
        sys.exit(1)

    # ── Classify ──
    assign_cell_types(adata)
    assign_chir(adata)

    print("\nCell type breakdown:")
    print(adata.obs["cell_type"].value_counts().to_string())

    # ── Plots ──
    print("\nGenerating UMAP plots...")
    plot_umaps(adata, out_dir)

    print("Generating stacked violin plot...")
    plot_stacked_violin(adata, out_dir)

    # ── Save ──
    out_h5ad = out_dir / "D7_5_classified.h5ad"
    print(f"\nWriting {len(adata):,} cells → {out_h5ad}")
    adata.write_h5ad(out_h5ad, compression="gzip")

    print("Done.")


if __name__ == "__main__":
    main()
