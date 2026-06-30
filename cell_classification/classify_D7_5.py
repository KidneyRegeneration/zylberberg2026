#!/usr/bin/env python3
"""
Cell classification for the D7+5 integrated dataset.

Cell types are assigned directly from a pre-computed barcode → cell_type CSV
extracted from the reference h5ad (D7+5.h5ad) by extract_reference_embeddings.py.
No Leiden-based re-clustering is performed.

Outputs:
  - UMAP plots: Leiden clusters (QC), cell type, CHIR, marker genes
  - Stacked violin of marker genes grouped by cell type
  - D7_5_classified.h5ad with cell_type and chir columns

Usage:
    python classify_D7_5.py \\
        --input      path/to/D7_5_integrated_reference_embeddings.h5ad \\
        --output-dir cell_classification/D7_5/ \\
        --cell-types preprocessing/reference_embeddings/D7_5_cell_types.csv
"""

import argparse
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

from colour_map import apply_colormap

# ─── Cell type display order ──────────────────────────────────────────────────
CELL_TYPE_ORDER = [
    "NPC1", "NPC2", "PTA", "RV/CSB", "Distal RV",
    "ED", "Unassigned1", "NC", "Stroma", "Endo",
]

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

VIOLIN_GENES = {
    "IM":                    ["GDNF", "EYA1", "SALL1"],
    "NPC":                   ["SIX1", "ITGA8", "SIX2", "CITED1"],
    "Committed Progenitors": ["WT1", "LYPD1", "DLL1"],
    "RV/CSB":                ["PAX2", "EPCAM", "LHX1"],
    "ED":                    ["HNF1B", "POU3F3", "TFAP2A", "FGF8"],
    "Stroma":                ["PDGFRA", "PDGFRB", "TWIST1"],
    "Off-target":            ["SOX2", "PAX3"],
    "Endo":                  ["KDR"],
}


# ─── Helpers ──────────────────────────────────────────────────────────────────

def arg_parse():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-i", "--input",      required=True,
                        help="D7_5_integrated_reference_embeddings.h5ad")
    parser.add_argument("-o", "--output-dir", required=True,
                        help="Directory for all output files")
    parser.add_argument("-t", "--cell-types", required=False, default=None,
                        help="CSV with barcode, sample, cell_type for all cells "
                             "(from extract_reference_embeddings.py)")
    return parser.parse_args()


def _available_genes(gene_list, var_names, context=""):
    all_genes = set(var_names)
    missing = [g for g in gene_list if g not in all_genes]
    if missing:
        tag = f" ({context})" if context else ""
        warnings.warn(f"Genes not found in dataset{tag}: {missing}")
    return [g for g in gene_list if g in all_genes]


def _use_raw(adata):
    return adata.raw is not None


def _save_close(path):
    plt.savefig(path, bbox_inches="tight", dpi=150)
    plt.close("all")
    print(f"  Saved → {path}")


# ─── Classification ───────────────────────────────────────────────────────────

def apply_cell_type_labels(adata, cell_types_csv):
    """
    Assign cell_type by barcode matching against a reference CSV.

    The CSV is extracted from D7+5.h5ad by extract_reference_embeddings.py.
    Unmatched cells receive 'Unclassified'.
    """
    if cell_types_csv is None:
        warnings.warn("No --cell-types CSV provided; all cells labelled 'Unclassified'.")
        adata.obs["cell_type"] = pd.Categorical(["Unclassified"] * len(adata))
        return

    csv_path = Path(cell_types_csv)
    if not csv_path.exists():
        warnings.warn(
            f"Cell type CSV not found: {csv_path}. "
            "All cells labelled 'Unclassified'. "
            "Run extract_reference_embeddings.py to generate it."
        )
        adata.obs["cell_type"] = pd.Categorical(["Unclassified"] * len(adata))
        return

    print(f"  Loading cell type labels: {csv_path}")
    ref = pd.read_csv(csv_path)

    # Composite key: {16-char-barcode}-1_{sample}
    ref["_key"] = ref["barcode"] + "_" + ref["sample"].astype(str)
    ref_lookup = ref.set_index("_key")["cell_type"].to_dict()

    bc16 = (
        pd.Series(adata.obs_names, index=adata.obs_names)
        .str.split("-").str[0].str[:16]
    )
    query_keys = bc16 + "-1_" + adata.obs["sample"].astype(str)
    matched = query_keys.map(ref_lookup)

    n_matched = matched.notna().sum()
    pct = 100 * n_matched / len(adata)
    print(f"  Matched {n_matched:,} / {len(adata):,} barcodes ({pct:.1f}%)")
    if n_matched < len(adata):
        warnings.warn(
            f"{len(adata) - n_matched:,} cells had no barcode match and "
            "will be labelled 'Unclassified'."
        )

    adata.obs["cell_type"] = matched.fillna("Unclassified").astype("category")

    print("  Cell type breakdown:")
    print(adata.obs["cell_type"].value_counts().to_string())


def assign_chir(adata):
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

    panels = [("cell_type", "Cell type", "umap_cell_type.png"),
              ("chir",      "CHIR condition", "umap_chir.png")]
    if "leiden" in adata.obs.columns:
        panels.insert(0, ("leiden", "Leiden clusters (reference)", "umap_leiden.png"))

    for color, title, fname in panels:
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.umap(adata, color=color, ax=ax, show=False, title=title)
        _save_close(out_dir / fname)

    genes = _available_genes(MARKER_GENES, adata.var_names, "marker genes UMAP")
    if genes:
        sc.pl.umap(adata, color=genes, use_raw=use_raw, ncols=6, show=False, s=10)
        _save_close(out_dir / "umap_marker_genes.png")


def plot_stacked_violin(adata, out_dir):
    var_names = adata.raw.var_names if _use_raw(adata) else adata.var_names
    violin_genes = {
        group: _available_genes(genes, var_names, group)
        for group, genes in VIOLIN_GENES.items()
    }
    violin_genes = {k: v for k, v in violin_genes.items() if v}

    present = set(adata.obs["cell_type"].dropna().unique())
    categories_order = [c for c in CELL_TYPE_ORDER if c in present]
    categories_order += sorted(present - set(CELL_TYPE_ORDER))

    custom_cmap = sns.blend_palette(["#ebdaff", "#a07beb", "#340072"], as_cmap=True)
    sc.pl.stacked_violin(
        adata, violin_genes, groupby="cell_type",
        cmap=custom_cmap, vmin=0, vmax=1,
        dendrogram=False, show=False,
        categories_order=categories_order,
    )
    out = out_dir / "D7_5_violin.cell_type.svg"
    plt.savefig(out, bbox_inches="tight", dpi=300)
    plt.close("all")
    print(f"  Saved → {out}")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = arg_parse()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 1

    print(f"Reading {args.input}")
    adata = sc.read_h5ad(args.input)
    print(f"  {len(adata):,} cells  ·  {adata.n_vars:,} genes")

    apply_cell_type_labels(adata, args.cell_types)
    assign_chir(adata)

    print("\nGenerating UMAP plots…")
    plot_umaps(adata, out_dir)

    print("Generating stacked violin plot…")
    plot_stacked_violin(adata, out_dir)

    out_h5ad = out_dir / "D7_5_classified.h5ad"
    print(f"\nWriting {len(adata):,} cells → {out_h5ad}")
    adata.write_h5ad(out_h5ad, compression="gzip")

    print("Done.")


if __name__ == "__main__":
    main()
