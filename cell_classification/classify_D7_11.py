#!/usr/bin/env python3
"""
Cell classification for the D7+11 integrated dataset.

Two-pass classification:
  1. Main: Leiden clusters (0–12) → broad cell types
  2. LOH: DT+EDT cells are re-clustered (Leiden 0.55); the cluster with the
     highest mean LOH gene score is re-assigned to "LOH" in cell_type.

Distal subtype (cell_type_distal):
  Assigned directly from a pre-computed barcode → cluster label CSV extracted
  from the reference h5ad (D7+11_withLOH.h5ad), bypassing leiden re-clustering
  which produces different community counts when run on a different X_scanorama.
  DT+LOH cells with no match in the reference CSV keep their cell_type value.

Outputs:
  - UMAP plots: Leiden cluster, cell type, CHIR, marker genes
  - UMAP QC plots: cell_type_distal on full dataset and DT+LOH subset
  - Stacked violin of marker genes grouped by cell type
  - Stacked violin of distal marker genes grouped by distal cluster
  - D7_11_classified.h5ad with cell_type, cell_type_distal, and chir columns

WARNING: Leiden cluster labels MUST come from the reference dataset.
Run apply_reference_embeddings.py before this script.

Usage:
    python classify_D7_11.py \\
        --input  path/to/D7_11_integrated_reference_embeddings.h5ad \\
        --output-dir cell_classification/D7_11/ \\
        --distal-labels preprocessing/reference_embeddings/D7_11_distal_labels.csv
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

# LOH identification markers (gene scoring, not hardcoded cluster numbers)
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

DISTAL_CLUSTER_ORDER = ["Cluster 1", "Cluster 2", "Cluster 3",
                         "Cluster 4", "Cluster 5", "Cluster 6"]

# Translation from the named types in D7_11_distal_labels.csv
# (as extracted from the reference h5ad) to the Cluster N display labels.
NAMED_TO_CLUSTER = {
    "DT":               "Cluster 4",
    "LOH":              "Cluster 1",
    "LOH/Macula Densa": "Cluster 1",
    "Late DT":          "Cluster 5",
    "TAL/DCT":          "Cluster 3",
    "CNT":              "Cluster 6",
    "TAL":              "Cluster 2",
}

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
    parser.add_argument("-i", "--input",         required=True,
                        help="D7_11_integrated_reference_embeddings.h5ad")
    parser.add_argument("-o", "--output-dir",    required=True,
                        help="Directory for all output files")
    parser.add_argument("-d", "--distal-labels", required=False, default=None,
                        help="CSV with barcode, sample, cell_type_distal for DT+LOH cells "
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
    scores each sub-cluster for LOH marker expression.  The sub-cluster with
    the highest positive mean score is re-assigned to 'LOH' in cell_type.
    """
    loh_mask = adata.obs["cell_type"].isin(["DT", "EDT"])
    n_sub = loh_mask.sum()

    if n_sub < 20:
        warnings.warn(f"Only {n_sub} DT+EDT cells found — skipping LOH classification")
        return

    print(f"  LOH subclustering on {n_sub:,} DT+EDT cells…")
    adata_loh = adata[loh_mask].copy()

    use_rep = "X_scanorama" if "X_scanorama" in adata_loh.obsm else "X_pca"
    sc.pp.neighbors(adata_loh, use_rep=use_rep)
    sc.tl.leiden(adata_loh, resolution=0.55)
    sc.tl.umap(adata_loh)

    avail = _available_genes(LOH_MARKERS, adata_loh.var_names, "LOH scoring")
    if not avail:
        warnings.warn("No LOH marker genes available — skipping LOH classification")
        return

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
        return

    loh_idx = adata_loh.obs.index[adata_loh.obs["leiden"] == loh_cluster]
    print(f"  Assigning {len(loh_idx):,} cells → LOH")

    if "LOH" not in adata.obs["cell_type"].cat.categories:
        adata.obs["cell_type"] = adata.obs["cell_type"].cat.add_categories(["LOH"])
    adata.obs.loc[loh_idx, "cell_type"] = "LOH"
    adata.obs["cell_type"] = adata.obs["cell_type"].cat.remove_unused_categories()


def assign_chir(adata):
    chir_values = np.where(
        adata.obs["sample"].str.endswith("HC"), "HC",
        np.where(adata.obs["sample"].str.endswith("H"), "H", "unknown"),
    )
    adata.obs["chir"] = pd.Categorical(chir_values, categories=["H", "HC", "unknown"])


def apply_distal_labels(adata, distal_labels_csv):
    """
    Assign cell_type_distal by matching barcodes against a reference CSV.

    The CSV is produced by extract_reference_embeddings.py from the reference
    h5ad (D7+11_withLOH.h5ad) which already has the correct distal subtype
    labels. Direct barcode transfer avoids re-running Leiden on a different
    X_scanorama embedding (which produces a different number of communities).

    cell_type_distal is set to:
      - The reference distal cluster label for matched DT/LOH cells
      - The cell_type value for unmatched DT/LOH cells (fallback)
      - The cell_type value for all other cells
    """
    # Initialise as copy of cell_type
    adata.obs["cell_type_distal"] = adata.obs["cell_type"].astype(str)

    if distal_labels_csv is None:
        warnings.warn(
            "No --distal-labels CSV provided. "
            "cell_type_distal will equal cell_type for all DT/LOH cells."
        )
        adata.obs["cell_type_distal"] = pd.Categorical(adata.obs["cell_type_distal"])
        return

    csv_path = Path(distal_labels_csv)
    if not csv_path.exists():
        warnings.warn(
            f"Distal labels CSV not found: {csv_path}. "
            "cell_type_distal will equal cell_type for all DT/LOH cells. "
            "Run extract_reference_embeddings.py to generate it."
        )
        adata.obs["cell_type_distal"] = pd.Categorical(adata.obs["cell_type_distal"])
        return

    print(f"  Loading distal labels: {csv_path}")
    ref = pd.read_csv(csv_path)

    # Translate named types (from the reference h5ad) → "Cluster N" labels
    n_unknown = (~ref["cell_type_distal"].isin(NAMED_TO_CLUSTER)).sum()
    if n_unknown:
        unrecognised = ref.loc[~ref["cell_type_distal"].isin(NAMED_TO_CLUSTER),
                               "cell_type_distal"].unique().tolist()
        warnings.warn(
            f"Distal label CSV contains {n_unknown} rows with unrecognised "
            f"named types (not in NAMED_TO_CLUSTER): {unrecognised}. "
            "These cells will retain their cell_type value."
        )
    ref["cell_type_distal"] = ref["cell_type_distal"].map(NAMED_TO_CLUSTER)

    # Build composite key (same format as apply_reference_embeddings.py)
    ref = ref.dropna(subset=["cell_type_distal"])
    ref["_key"] = ref["barcode"] + "_" + ref["sample"].astype(str)
    ref_lookup = ref.set_index("_key")["cell_type_distal"].to_dict()

    # Match DT+LOH cells only
    distal_mask = adata.obs["cell_type"].isin(["DT", "LOH"])
    adata_sub = adata[distal_mask]

    bc16 = (
        pd.Series(adata_sub.obs_names, index=adata_sub.obs_names)
        .str.split("-").str[0].str[:16]
    )
    query_keys = bc16 + "-1_" + adata_sub.obs["sample"].astype(str)
    matched = query_keys.map(ref_lookup)

    n_matched = matched.notna().sum()
    n_total   = len(adata_sub)
    pct = 100 * n_matched / n_total if n_total else 0.0
    print(f"  Matched {n_matched:,} / {n_total:,} DT+LOH barcodes ({pct:.1f}%)")

    adata.obs.loc[matched.index[matched.notna()], "cell_type_distal"] = (
        matched.dropna().values
    )

    adata.obs["cell_type_distal"] = pd.Categorical(adata.obs["cell_type_distal"])

    print("  Distal cell_type_distal breakdown:")
    print(adata.obs.loc[distal_mask, "cell_type_distal"].value_counts().to_string())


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


def plot_distal_umaps(adata, out_dir):
    """QC UMAPs for cell_type_distal: full dataset and DT+LOH subset."""
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)

    if "cell_type_distal" not in adata.obs.columns:
        return

    # Full dataset coloured by cell_type_distal
    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.umap(adata, color="cell_type_distal", ax=ax, show=False,
               title="Cell type (distal)")
    _save_close(out_dir / "umap_cell_type_distal.png")

    # DT+LOH subset only (uses reference UMAP coordinates already embedded)
    distal_mask = adata.obs["cell_type"].isin(["DT", "LOH"])
    if distal_mask.sum() > 0:
        adata_sub = adata[distal_mask]
        fig, ax = plt.subplots(figsize=(7, 7))
        sc.pl.umap(adata_sub, color="cell_type_distal", ax=ax, show=False,
                   title="Distal subtypes (DT+LOH cells)")
        _save_close(out_dir / "umap_distal_cells.png")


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


def plot_distal_violin(adata, out_dir):
    """Stacked violin for DT+LOH cells grouped by cell_type_distal."""
    if "cell_type_distal" not in adata.obs.columns:
        return

    distal_mask = adata.obs["cell_type"].isin(["DT", "LOH"])
    if distal_mask.sum() == 0:
        return

    adata_sub = adata[distal_mask].copy()
    present = set(adata_sub.obs["cell_type_distal"].unique())
    order = [c for c in DISTAL_CLUSTER_ORDER if c in present]
    order += sorted(present - set(DISTAL_CLUSTER_ORDER))

    _stacked_violin(adata_sub, DISTAL_VIOLIN_GENES, "cell_type_distal", order,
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
    classify_loh(adata)
    print("\nCell type breakdown after LOH classification:")
    print(adata.obs["cell_type"].value_counts().to_string())

    assign_chir(adata)

    print("\n── Step 3: Distal subtype assignment ──")
    apply_distal_labels(adata, args.distal_labels)

    print("\nGenerating UMAP plots…")
    plot_umaps(adata, out_dir)
    plot_distal_umaps(adata, out_dir)

    print("Generating stacked violin plots…")
    plot_stacked_violin(adata, out_dir)
    plot_distal_violin(adata, out_dir)

    out_h5ad = out_dir / "D7_11_classified.h5ad"
    print(f"\nWriting {len(adata):,} cells → {out_h5ad}")
    adata.write_h5ad(out_h5ad, compression="gzip")

    print("Done.")


if __name__ == "__main__":
    main()
