#!/usr/bin/env python3
"""
Cell classification for the D7+11 integrated dataset.

Three-pass classification:
  1. Main: Leiden clusters (0–12) → broad cell types
  2. LOH: DT+EDT cells are re-clustered (Leiden 0.55); the cluster with the
     highest mean LOH gene score is re-assigned to "LOH" in cell_type.
  3. Distal subcluster: remaining DT cells are re-clustered at resolution 0.5
     and labelled by numbered subcluster (1, 2, … N) in cell_type_distal.

Outputs:
  - UMAP plots coloured by Leiden cluster, cell type, CHIR condition
  - Multi-panel UMAP of individual marker genes
  - Stacked violin of marker genes grouped by cell type
  - Stacked violin of distal marker genes grouped by numbered subcluster
  - D7_11_classified.h5ad with cell_type, cell_type_distal, distal_leiden,
    and chir columns

WARNING: Leiden cluster labels MUST come from the reference dataset.
Run apply_reference_embeddings.py before this script.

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

from colour_map import apply_colormap

# ─── Leiden cluster → cell type ──────────────────────────────────────────────
# Extracted from D7+11_withLOH.h5ad at Leiden resolution 0.55 (13 clusters).
# Clusters 2, 6, 8 → Stroma. LOH cells within the DT cluster are identified
# by gene scoring in the LOH sub-classification step below.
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

CELL_TYPE_ORDER = [
    "NPC", "EN", "EPod", "EPT", "EDT", "LOH",
    "DT", "NC", "Stroma", "Endo",
    "Unassigned1", "Unassigned2",
]

# LOH identification markers (used for gene scoring, not hardcoded cluster numbers)
LOH_MARKERS = ["SLC12A1", "PAPPA2", "IRX1", "SIM2", "CLDN10"]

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
}

# Leiden sub-cluster → named distal cluster (from CLASSIFY_CELLS_D7+11_Distal_Subcluster.ipynb)
# Resolution 1.0 on DT+LOH cells produces 10 subclusters (0-9); several map to the same
# named cluster (e.g. clusters 0, 4, 6, 7, 9 all merge into "Cluster 4").
DISTAL_MAPPING = {
    "0": "Cluster 4",
    "1": "Cluster 1",
    "2": "Cluster 5",
    "3": "Cluster 3",
    "4": "Cluster 4",
    "5": "Cluster 6",
    "6": "Cluster 4",
    "7": "Cluster 4",
    "8": "Cluster 2",
    "9": "Cluster 4",
}

DISTAL_CLUSTER_ORDER = ["Cluster 1", "Cluster 2", "Cluster 3", "Cluster 4", "Cluster 5", "Cluster 6"]

DISTAL_VIOLIN_GENES = {
    "LOH":     ["SLC12A1", "CLDN10", "IRX1", "PAPPA2"],
    "TAL/DCT": ["KCNJ1", "SCNN1A", "TMEM213", "PCDH1", "SLC9A3"],
    "DCT":     ["KNG1", "SLC12A3"],
    "DT":      ["POU3F3", "MECOM", "MAL", "TFAP2A", "TMEM52B"],
    "Late DT": ["GATA3", "NPNT", "SAMD5", "TBC1D9", "L1CAM"],
    "CNT":     ["TBX3", "CALB1", "EDNRB", "TOX3"],
}


# ─── Helpers ──────────────────────────────────────────────────────────────────

def arg_parse():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-i", "--input",      required=True)
    parser.add_argument("-o", "--output-dir", required=True)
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


def classify_loh(adata):
    """
    Identify LOH cells within DT+EDT via gene scoring.

    Subsets DT and EDT cells, re-clusters at Leiden resolution 0.55, then
    scores each sub-cluster for LOH marker expression (SLC12A1, PAPPA2, IRX1,
    SIM2, CLDN10).  The sub-cluster with the highest positive mean score is
    re-assigned to 'LOH' in adata.obs['cell_type'].  All other cells keep their
    existing cell_type.

    Returns the DT+EDT subobject (for optional downstream plotting).
    """
    loh_mask = adata.obs["cell_type"].isin(["DT", "EDT"])
    n_sub = loh_mask.sum()

    if n_sub < 20:
        warnings.warn(f"Only {n_sub} DT+EDT cells found — skipping LOH classification")
        return None

    print(f"  LOH subclustering on {n_sub:,} DT+EDT cells…")
    adata_loh = adata[loh_mask].copy()

    use_rep = "X_scanorama" if "X_scanorama" in adata_loh.obsm else "X_pca"
    sc.pp.neighbors(adata_loh, use_rep=use_rep)
    sc.tl.leiden(adata_loh, resolution=0.55)
    sc.tl.umap(adata_loh)

    avail = _available_genes(LOH_MARKERS, adata_loh.var_names, "LOH scoring")
    if not avail:
        warnings.warn("No LOH marker genes available — skipping LOH classification")
        return adata_loh

    sc.tl.score_genes(adata_loh, avail, score_name="loh_score")
    cluster_scores = adata_loh.obs.groupby("leiden")["loh_score"].mean()
    loh_cluster = cluster_scores.idxmax()
    max_score = cluster_scores.max()
    print(f"  LOH cluster: leiden={loh_cluster} (mean LOH score={max_score:.3f})")

    if max_score <= 0:
        warnings.warn(
            f"Top LOH-scoring cluster has non-positive score ({max_score:.3f}) — "
            "skipping LOH assignment"
        )
        return adata_loh

    loh_idx = adata_loh.obs.index[adata_loh.obs["leiden"] == loh_cluster]
    n_loh = len(loh_idx)
    print(f"  Assigning {n_loh:,} cells → LOH")

    # Add LOH to categories then transfer
    if "LOH" not in adata.obs["cell_type"].cat.categories:
        adata.obs["cell_type"] = adata.obs["cell_type"].cat.add_categories(["LOH"])
    adata.obs.loc[loh_idx, "cell_type"] = "LOH"
    adata.obs["cell_type"] = adata.obs["cell_type"].cat.remove_unused_categories()

    return adata_loh


def assign_chir(adata):
    chir_values = np.where(
        adata.obs["sample"].str.endswith("HC"), "HC",
        np.where(adata.obs["sample"].str.endswith("H"), "H", "unknown"),
    )
    adata.obs["chir"] = pd.Categorical(chir_values, categories=["H", "HC", "unknown"])


def subcluster_distal(adata):
    """
    Re-cluster DT+LOH cells at Leiden resolution 1.0, then apply DISTAL_MAPPING
    to assign named distal clusters ("Cluster 1"–"Cluster 6").

    Adds:
      - distal_leiden: named cluster for DT/LOH cells, "" elsewhere
      - cell_type_distal: copy of cell_type, DT/LOH entries replaced by distal_leiden

    Returns the DT+LOH subobject (for downstream plotting).
    """
    distal_mask = adata.obs["cell_type"].isin(["DT", "LOH"])
    n_sub = distal_mask.sum()

    adata.obs["distal_leiden"] = ""
    adata.obs["cell_type_distal"] = adata.obs["cell_type"].astype(str)

    if n_sub < 20:
        warnings.warn(f"Only {n_sub} DT+LOH cells — skipping distal subclustering")
        return None

    print(f"  Distal subclustering {n_sub:,} DT+LOH cells…")
    adata_d = adata[distal_mask].copy()

    use_rep = "X_scanorama" if "X_scanorama" in adata_d.obsm else "X_pca"
    sc.pp.neighbors(adata_d, use_rep=use_rep)
    sc.tl.leiden(adata_d, resolution=1.0)
    sc.tl.umap(adata_d)

    raw_labels = adata_d.obs["leiden"].astype(str)
    unmapped = set(raw_labels.unique()) - set(DISTAL_MAPPING.keys())
    if unmapped:
        warnings.warn(
            f"Distal leiden clusters not in DISTAL_MAPPING: {sorted(unmapped)}. "
            "These will be labelled 'Unassigned'."
        )
    adata_d.obs["distal_leiden"] = raw_labels.map(DISTAL_MAPPING).fillna("Unassigned").astype(str)

    counts = adata_d.obs["distal_leiden"].value_counts().sort_index()
    print(f"  Distal subclusters: {counts.to_dict()}")

    adata.obs.loc[distal_mask, "distal_leiden"] = adata_d.obs["distal_leiden"].values
    adata.obs.loc[distal_mask, "cell_type_distal"] = adata_d.obs["distal_leiden"].values

    return adata_d


# ─── Plots ────────────────────────────────────────────────────────────────────

def plot_umaps(adata, out_dir):
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)
    use_raw = _use_raw(adata)

    apply_colormap(adata, "cell_type")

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
    var_names = adata.raw.var_names if _use_raw(adata) else adata.var_names
    filtered = {k: _available_genes(v, var_names, k) for k, v in gene_groups.items()}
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
    present = set(adata_d.obs["distal_leiden"].unique())
    order = [c for c in DISTAL_CLUSTER_ORDER if c in present]
    order += sorted(present - set(DISTAL_CLUSTER_ORDER))
    _stacked_violin(adata_d, DISTAL_VIOLIN_GENES, "distal_leiden", order,
                    out_dir / "D7_11_violin.cell_type_distal.svg")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = arg_parse()

    print(
        "\nWARNING: This script expects Leiden labels transferred from the "
        "reference\n"
        "         dataset via apply_reference_embeddings.py.\n",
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
            "ERROR: no 'leiden' column — has apply_reference_embeddings.py been run?",
            file=sys.stderr,
        )
        sys.exit(1)

    print("\n── Step 1: Main cell type assignment ──")
    assign_cell_types(adata)
    print(adata.obs["cell_type"].value_counts().to_string())

    print("\n── Step 2: LOH identification ──")
    adata_loh = classify_loh(adata)
    print("\nCell type breakdown after LOH classification:")
    print(adata.obs["cell_type"].value_counts().to_string())

    assign_chir(adata)

    print("\n── Step 3: Distal subclustering ──")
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
