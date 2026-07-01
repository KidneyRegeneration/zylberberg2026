#!/usr/bin/env python3
"""
Cell classification for the D7+11 integrated dataset.

All cell types (including LOH) are assigned directly from a pre-computed
barcode → cell_type CSV extracted from the reference h5ad
(D7+11_withLOH.h5ad), which already carries the final LOH classification.
No Leiden-based re-clustering is performed.

Distal subtypes are similarly assigned from a second barcode → cluster CSV
(D7_11_distal_labels.csv), with named types translated to Cluster 1–6.

Outputs:
  - UMAP plots: Leiden clusters (QC), cell type, CHIR, marker genes
  - UMAP QC plots: cell_type_distal for cells with a distal assignment
  - Stacked violin of marker genes grouped by cell type
  - Stacked violin of distal marker genes grouped by distal cluster
  - D7_11_classified.h5ad with cell_type, cell_type_distal, and chir columns

Usage:
    python classify_D7_11.py \\
        --input      path/to/D7_11_integrated_reference_embeddings.h5ad \\
        --output-dir cell_classification/D7_11/ \\
        --cell-types preprocessing/reference_embeddings/D7_11_cell_types.csv \\
        --distal-labels preprocessing/reference_embeddings/D7_11_distal_labels.csv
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
    "NPC", "EN", "EPod", "EPT", "EDT", "LOH",
    "DT", "NC", "Stroma", "Endo",
    "Unassigned1", "Unassigned2",
]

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

# Translation from the named types stored in D7_11_distal_labels.csv
# to the Cluster N display labels.

NAMED_TO_CLUSTER = {
    "LOH/Macula Densa": "Cluster 1",
    "TAL":              "Cluster 2",
    "TAL/DCT":          "Cluster 3",
    "DT":               "Cluster 4",
    "Late DT":          "Cluster 5",
    "CNT":              "Cluster 6",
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
    parser.add_argument("-t", "--cell-types",    required=False, default=None,
                        help="CSV with barcode, sample, cell_type for all cells "
                             "(from extract_reference_embeddings.py)")
    parser.add_argument("-d", "--distal-labels", required=False, default=None,
                        help="CSV with barcode, sample, cell_type_distal for "
                             "distal cells (from extract_reference_embeddings.py)")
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


def _match_barcodes(adata, ref_csv, label_col):
    """
    Read a reference CSV and return a Series of matched labels indexed by
    adata.obs_names.  Unmatched cells are NaN.

    Composite key: {first-16-chars-of-barcode}-1_{sample}
    This normalises 24-char Flex barcodes in the reference to the 16-char
    barcodes used by the new pipeline.
    """
    ref = pd.read_csv(ref_csv)
    ref["_key"] = ref["barcode"] + "_" + ref["sample"].astype(str)
    ref_lookup = ref.set_index("_key")[label_col].to_dict()

    bc16 = (
        pd.Series(adata.obs_names, index=adata.obs_names)
        .str.split("-").str[0].str[:16]
    )
    query_keys = bc16 + "-1_" + adata.obs["sample"].astype(str)
    return query_keys.map(ref_lookup)


# ─── Classification ───────────────────────────────────────────────────────────

def apply_cell_type_labels(adata, cell_types_csv):
    """
    Assign cell_type by barcode matching against a reference CSV.

    The CSV is extracted from D7+11_withLOH.h5ad by
    extract_reference_embeddings.py, which already includes the final LOH
    classification. Unmatched cells receive 'Unclassified'.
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
    matched = _match_barcodes(adata, csv_path, "cell_type")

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


def apply_distal_labels(adata, distal_labels_csv):
    """
    Assign cell_type_distal by barcode matching against a reference CSV.

    Only cells present in the CSV receive a value; all others are NaN and
    are excluded from distal UMAPs and the distal violin plot.
    """
    adata.obs["cell_type_distal"] = pd.Categorical(
        [None] * len(adata), categories=DISTAL_CLUSTER_ORDER
    )

    if distal_labels_csv is None:
        warnings.warn("No --distal-labels CSV provided; cell_type_distal will be empty.")
        return

    csv_path = Path(distal_labels_csv)
    if not csv_path.exists():
        warnings.warn(
            f"Distal labels CSV not found: {csv_path}. "
            "Run extract_reference_embeddings.py to generate it."
        )
        return

    print(f"  Loading distal labels: {csv_path}")
    ref = pd.read_csv(csv_path)

    # Translate named types → "Cluster N" labels; drop rows without a mapping
    n_unknown = (~ref["cell_type_distal"].isin(NAMED_TO_CLUSTER)).sum()
    if n_unknown:
        unrecognised = ref.loc[~ref["cell_type_distal"].isin(NAMED_TO_CLUSTER),
                               "cell_type_distal"].unique().tolist()
        warnings.warn(
            f"Distal label CSV: {n_unknown} rows with unrecognised named "
            f"types (skipped): {unrecognised}"
        )
    ref["cell_type_distal"] = ref["cell_type_distal"].map(NAMED_TO_CLUSTER)
    ref = ref.dropna(subset=["cell_type_distal"])

    ref["_key"] = ref["barcode"] + "_" + ref["sample"].astype(str)
    ref_lookup = ref.set_index("_key")["cell_type_distal"].to_dict()

    bc16 = (
        pd.Series(adata.obs_names, index=adata.obs_names)
        .str.split("-").str[0].str[:16]
    )
    query_keys = bc16 + "-1_" + adata.obs["sample"].astype(str)
    matched = query_keys.map(ref_lookup)

    n_matched = matched.notna().sum()
    pct = 100 * n_matched / len(adata)
    print(f"  Matched {n_matched:,} / {len(adata):,} barcodes ({pct:.1f}%)")

    adata.obs.loc[matched.index[matched.notna()], "cell_type_distal"] = (
        matched.dropna().values
    )

    print("  Distal cell_type_distal breakdown (matched cells only):")
    print(adata.obs["cell_type_distal"].value_counts(dropna=True).to_string())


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


def plot_distal_umaps(adata, out_dir):
    """QC UMAPs coloured by cell_type_distal, restricted to cells with an assignment."""
    sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)

    if "cell_type_distal" not in adata.obs.columns:
        return

    assigned = adata.obs["cell_type_distal"].notna()
    if assigned.sum() == 0:
        warnings.warn("No cells have a cell_type_distal value — skipping distal UMAPs")
        return

    adata_d = adata[assigned]

    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.umap(adata_d, color="cell_type_distal", ax=ax, show=False,
               title="Cell type (distal)")
    _save_close(out_dir / "umap_cell_type_distal.png")

    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.umap(adata_d, color="cell_type", ax=ax, show=False,
               title="Distal cells — broad cell type")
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
    present = set(adata.obs["cell_type"].dropna().unique())
    order = [c for c in CELL_TYPE_ORDER if c in present]
    order += sorted(present - set(CELL_TYPE_ORDER))
    _stacked_violin(adata, VIOLIN_GENES, "cell_type", order,
                    out_dir / "D7_11_violin.cell_type.svg")


def plot_distal_violin(adata, out_dir):
    """Stacked violin for distal-assigned cells grouped by cell_type_distal."""
    if "cell_type_distal" not in adata.obs.columns:
        return

    assigned = adata.obs["cell_type_distal"].notna()
    if assigned.sum() == 0:
        return

    adata_sub = adata[assigned].copy()
    present = set(adata_sub.obs["cell_type_distal"].dropna().unique())
    order = [c for c in DISTAL_CLUSTER_ORDER if c in present]
    order += sorted(present - set(DISTAL_CLUSTER_ORDER))

    _stacked_violin(adata_sub, DISTAL_VIOLIN_GENES, "cell_type_distal", order,
                    out_dir / "D7_11_violin.cell_type_distal.svg")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = arg_parse()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 1

    print(f"Reading {args.input}")
    adata = sc.read_h5ad(args.input)
    print(f"  {len(adata):,} cells  ·  {adata.n_vars:,} genes")

    print("\n── Step 1: Cell type assignment ──")
    apply_cell_type_labels(adata, args.cell_types)

    assign_chir(adata)

    print("\n── Step 2: Distal subtype assignment ──")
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
