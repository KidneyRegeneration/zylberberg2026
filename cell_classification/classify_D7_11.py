#!/usr/bin/env python3
"""
Cell classification for the D7+11 integrated dataset.

Two-pass classification:
  1. Main: Leiden clusters (0–12) → broad cell types
  2. Distal subcluster: DT cells are re-clustered at resolution 0.5 and
     labelled by numbered subcluster (1, 2, … N) since exact naming requires
     interactive inspection.

Outputs:
  - UMAP plots coloured by Leiden cluster, cell type, CHIR condition
  - Multi-panel UMAP of individual marker genes
  - Stacked violin of marker genes grouped by cell type
  - Stacked violin of distal marker genes grouped by numbered subcluster
  - D7_11_classified.h5ad with cell_type, cell_type_distal, distal_leiden,
    and chir columns

WARNING: Leiden cluster labels MUST come from the reference dataset.
Run apply_reference_embeddings.py before this script; the leiden column in the
input h5ad must be the one transferred from the reference. Running on
integration-derived clusters will produce incorrect cell type assignments.

Usage:
    python classify_D7_11.py \\
        --input  path/to/D7_11_integrated_reference_embeddings.h5ad \\
        --output-dir cell_classification/D7_11/
"""

import argparse
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

# ─── Leiden cluster → cell type ──────────────────────────────────────────────
# Extracted from the reference h5ad (D7+11_withLOH.h5ad) at Leiden
# resolution 0.55.  Clusters 2, 6, and 8 all map to Stroma. LOH cells in the
# reference were identified through further sub-clustering (CLASSIFY_LOH_D7+11
# notebook) and are not reproduced here; DT cells are instead sub-classified
# numerically in the distal subcluster step below.
LEIDEN_TO_CELL_TYPE = {
    "0":  "NPC",
    "1":  "EPod",
    "2":  "Stroma",
    "3":  "EDT",
    "4":  "EN",
    "5":  "DT",
    "6":  "Stroma",
    "7":  "EPT",
    "8":  "Stroma",
    "9":  "NC",
    "10": "Unassigned1",
    "11": "Unassigned2",
    "12": "Endo",
}

# Preferred display order on the main violin y-axis
CELL_TYPE_ORDER = [
    "NPC", "EN", "EPod", "EPT", "EDT",
    "DT", "NC", "Stroma", "Endo",
    "Unassigned1", "Unassigned2",
]

# Genes shown individually on UMAP
MARKER_GENES = [
    "SIX1", "SIX2", "CITED1",               # NPC
    "LYPD1", "CRABP2", "ITGA8",             # Committed NPC
    "PAX8", "PAX2", "EPCAM",                # RV
    "WT1", "MAFB",                           # EPod
    "PODXL", "NPHS1", "NPHS2",              # Pod
    "HNF4A", "SLC27A2",                     # EPT
    "SLC3A1", "LRP2", "CUBN",               # PT
    "HNF1B", "POU3F3", "MECOM", "TFAP2A",  # EDT
    "SLC12A1", "CLDN10",                    # LOH
    "CDH1", "MAL", "TMEM52B", "GATA3",     # DT
    "PDGFRA", "PDGFRB", "TWIST1",           # Stroma
    "SOX2", "PAX3",                          # Off-target
    "KDR",                                   # Endo
]

# Grouped marker genes for the main stacked violin
VIOLIN_GENES = {
    "NPC":           ["SIX1", "SIX2", "CITED1"],
    "Committed NPC": ["LYPD1", "CRABP2", "ITGA8"],
    "RV":            ["PAX8", "PAX2", "EPCAM"],
    "EPod":          ["WT1", "MAFB"],
    "Pod":           ["PODXL", "NPHS1", "NPHS2", "SYNPO"],
    "EPT":           ["HNF4A", "SLC27A2"],
    "PT":            ["SLC3A1", "LRP2", "CUBN"],
    "EDT":           ["HNF1B", "POU3F3", "MECOM", "TFAP2A"],
    "LOH":           ["SLC12A1", "CLDN10"],
    "DT":            ["CDH1", "MAL", "TMEM52B", "GATA3"],
    "Stroma":        ["PDGFRA", "PDGFRB", "TWIST1", "MEIS1"],
    "Off-target":    ["SOX2", "PAX3"],
    "Endo":          ["KDR"],
    "WNT":           ["SFRP1", "SHISA2", "SHISA3", "FZD4", "TLE2", "FZD7"],
}

# Grouped marker genes for the distal (DT subcluster) stacked violin
DISTAL_VIOLIN_GENES = {
    "LOH":     ["SLC12A1", "CLDN10"],
    "DT":      ["CDH1", "MAL", "TMEM52B", "GATA3"],
    "Nephron": ["PAPPA2", "CALB1", "KNG1", "KCNJ1"],
}


# ─── Helpers ──────────────────────────────────────────────────────────────────

def arg_parse():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="D7_11_integrated_reference_embeddings.h5ad produced by "
             "apply_reference_embeddings.py",
    )
    parser.add_argument(
        "-o", "--output-dir", required=True,
        help="Directory for all output files",
    )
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
    chir_values = np.where(
        adata.obs["sample"].str.endswith("HC"), "HC",
        np.where(adata.obs["sample"].str.endswith("H"), "H", "unknown"),
    )
    adata.obs["chir"] = pd.Categorical(chir_values, categories=["H", "HC", "unknown"])


def subcluster_distal(adata):
    """
    Re-cluster DT cells at Leiden resolution 0.5 and add distal_leiden
    (numbered subclusters "1", "2", …) and cell_type_distal (copy of
    cell_type, with DT cells replaced by their subcluster label) columns.
    """
    distal_mask = adata.obs["cell_type"] == "DT"
    n_dt = distal_mask.sum()

    adata.obs["distal_leiden"] = ""
    adata.obs["cell_type_distal"] = adata.obs["cell_type"].astype(str)

    if n_dt < 20:
        warnings.warn(f"Only {n_dt} DT cells found — skipping distal subclustering")
        return None

    print(f"  Distal subclustering {n_dt:,} DT cells…")
    adata_d = adata[distal_mask].copy()

    use_rep = "X_scanorama" if "X_scanorama" in adata_d.obsm else "X_pca"
    sc.pp.neighbors(adata_d, use_rep=use_rep)
    sc.tl.leiden(adata_d, resolution=0.5)
    sc.tl.umap(adata_d)

    # 1-based cluster labels so they read "1", "2", … on the violin
    raw_labels = adata_d.obs["leiden"].astype(str)
    unique_sorted = sorted(raw_labels.unique(), key=lambda x: int(x))
    remap = {old: str(i + 1) for i, old in enumerate(unique_sorted)}
    adata_d.obs["distal_leiden"] = raw_labels.map(remap).astype(str)

    counts = adata_d.obs["distal_leiden"].value_counts().sort_index()
    print(f"  Distal subclusters: {counts.to_dict()}")

    # Transfer labels back to the full object (index-aligned)
    adata.obs.loc[distal_mask, "distal_leiden"] = adata_d.obs["distal_leiden"].values
    adata.obs.loc[distal_mask, "cell_type_distal"] = adata_d.obs["distal_leiden"].values

    return adata_d


# ─── Plots ────────────────────────────────────────────────────────────────────

def plot_umaps(adata, out_dir):
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)
    use_raw = _use_raw(adata)

    for color, title, fname in [
        ("leiden",    "Leiden clusters", "umap_leiden.png"),
        ("cell_type", "Cell type",       "umap_cell_type.png"),
        ("chir",      "CHIR condition",  "umap_chir.png"),
    ]:
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.umap(adata, color=color, ax=ax, show=False, title=title)
        _save_close(out_dir / fname)

    genes = _available_genes(MARKER_GENES, adata.var_names, "marker genes UMAP")
    if genes:
        sc.pl.umap(adata, color=genes, use_raw=use_raw, ncols=6, show=False, s=10)
        _save_close(out_dir / "umap_marker_genes.png")


def plot_distal_umap(adata_d, out_dir):
    if adata_d is None:
        return
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)
    fig, ax = plt.subplots(figsize=(7, 7))
    sc.pl.umap(adata_d, color="distal_leiden", ax=ax, show=False,
               title="Distal subclusters (DT)")
    _save_close(out_dir / "umap_distal_subclusters.png")


def _stacked_violin(adata, gene_groups, groupby, categories_order, out_path):
    var_names = (adata.raw.var_names if _use_raw(adata) else adata.var_names)
    filtered = {
        k: _available_genes(v, var_names, k)
        for k, v in gene_groups.items()
    }
    filtered = {k: v for k, v in filtered.items() if v}

    custom_cmap = sns.blend_palette(["#ebdaff", "#a07beb", "#340072"], as_cmap=True)
    sc.pl.stacked_violin(
        adata, filtered, groupby=groupby,
        cmap=custom_cmap, vmin=0, vmax=1,
        dendrogram=False, show=False,
        categories_order=categories_order,
    )
    plt.savefig(out_path, bbox_inches="tight", dpi=300)
    plt.close("all")
    print(f"  Saved → {out_path}")


def plot_stacked_violin(adata, out_dir):
    present = set(adata.obs["cell_type"].unique())
    order = [c for c in CELL_TYPE_ORDER if c in present]
    order += sorted(present - set(CELL_TYPE_ORDER))
    _stacked_violin(adata, VIOLIN_GENES, "cell_type", order,
                    out_dir / "D7_11_violin.cell_type.svg")


def plot_distal_violin(adata_d, out_dir):
    if adata_d is None:
        return
    order = sorted(adata_d.obs["distal_leiden"].unique(), key=lambda x: int(x))
    _stacked_violin(adata_d, DISTAL_VIOLIN_GENES, "distal_leiden", order,
                    out_dir / "D7_11_violin.cell_type_distal.svg")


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
        print(
            "ERROR: no 'leiden' column in obs. "
            "Has apply_reference_embeddings.py been run?",
            file=sys.stderr,
        )
        sys.exit(1)

    assign_cell_types(adata)
    assign_chir(adata)

    print("\nCell type breakdown:")
    print(adata.obs["cell_type"].value_counts().to_string())

    print("\nDistal subclustering…")
    adata_distal = subcluster_distal(adata)

    print("\nGenerating UMAP plots…")
    plot_umaps(adata, out_dir)
    plot_distal_umap(adata_distal, out_dir)

    print("Generating stacked violin plots…")
    plot_stacked_violin(adata, out_dir)
    plot_distal_violin(adata_distal, out_dir)

    out_h5ad = out_dir / "D7_11_classified.h5ad"
    print(f"\nWriting {len(adata):,} cells → {out_h5ad}")
    adata.write_h5ad(out_h5ad, compression="gzip")

    print("Done.")


if __name__ == "__main__":
    main()
