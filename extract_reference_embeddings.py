#!/usr/bin/env python3
"""
Setup script — NOT part of the final pipeline.

Extracts UMAP coordinates, Leiden cluster labels, cell type labels, and
(for D7+11) distal subtype labels from the reference classified h5ad files
and writes them as CSVs into the repo so they can be committed and applied
to freshly-integrated datasets.

Run once from the repo root inside the container or conda environment:
    python extract_reference_embeddings.py

Outputs (committed to repo):
    preprocessing/reference_embeddings/D7_5_embeddings.csv
    preprocessing/reference_embeddings/D7_5_cell_types.csv
    preprocessing/reference_embeddings/D7_11_embeddings.csv
    preprocessing/reference_embeddings/D7_11_cell_types.csv
    preprocessing/reference_embeddings/D7_11_distal_labels.csv
"""

from pathlib import Path
import anndata as ad
import pandas as pd

REFERENCE_FILES = {
    "D7_5":  "/group/kidn3/Emma/Zylberberg2025_H_HC/data/CLASSIFIED_CB_DKCC/D7+5.h5ad",
    "D7_11": "/group/kidn3/Emma/Zylberberg2025_H_HC/data/CLASSIFIED_CB_DKCC/D7+11_withLOH.h5ad",
}

OUT_DIR = Path(__file__).parent / "preprocessing" / "reference_embeddings"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def bc16_series(obs_names):
    """Strip 24-char Flex barcodes to the first 16 chars."""
    return pd.Series(obs_names).str.split("-").str[0].str[:16]


for timepoint, path in REFERENCE_FILES.items():
    print(f"Reading {timepoint}: {path}")
    adata = ad.read_h5ad(path, backed="r")

    # Reference barcodes are 24 chars (16-char cell barcode + 8-char Flex plex
    # barcode). New pipeline outputs are 16-char only, so we strip to the first
    # 16 chars and disambiguate with the sample name instead of the _N suffix.
    bc16 = bc16_series(adata.obs_names)

    # ── UMAP + Leiden ──
    umap = adata.obsm["X_umap"]
    df_embed = pd.DataFrame({
        "barcode": bc16.values + "-1",
        "sample":  adata.obs["sample"].values,
        "umap_1":  umap[:, 0],
        "umap_2":  umap[:, 1],
        "leiden":  adata.obs["leiden"].values,
    })
    out_embed = OUT_DIR / f"{timepoint}_embeddings.csv"
    df_embed.to_csv(out_embed, index=False)
    print(f"  Wrote {len(df_embed):,} barcodes → {out_embed}")
    print(f"  Leiden clusters: {sorted(df_embed['leiden'].unique().tolist())}")

    # ── Cell types ──
    if "cell_type" not in adata.obs.columns:
        print(f"  WARNING: no cell_type column in {timepoint} — skipping cell type export")
    else:
        df_types = pd.DataFrame({
            "barcode":   bc16.values + "-1",
            "sample":    adata.obs["sample"].values,
            "cell_type": adata.obs["cell_type"].astype(str).values,
        })
        out_types = OUT_DIR / f"{timepoint}_cell_types.csv"
        df_types.to_csv(out_types, index=False)
        print(f"  Wrote {len(df_types):,} barcodes → {out_types}")
        print(f"  Cell types: {sorted(df_types['cell_type'].unique().tolist())}")

    print()

# ── D7+11 distal subtype labels ───────────────────────────────────────────────
# The CLASSIFY_CELLS_D7+11_Distal_Subcluster.ipynb notebook sub-clusters DT+LOH
# cells using the reference X_scanorama and stores named subtypes in
# cell_type_distal.  We export those labels here so that classify_D7_11.py can
# apply them via barcode matching rather than re-running Leiden on a different
# X_scanorama (which produces a different number of communities).

print("Extracting D7+11 distal subtype labels (DT+LOH cells)…")
adata_d11 = ad.read_h5ad(REFERENCE_FILES["D7_11"], backed="r")

if "cell_type_distal" not in adata_d11.obs.columns:
    print("  WARNING: cell_type_distal column not found — skipping distal label export")
else:
    # Only export cells that actually have a distal subtype label
    broad_types = {"NPC", "EN", "EPod", "EPT", "EDT", "NC", "Stroma", "Endo",
                   "Unassigned1", "Unassigned2", "NPC1", "NPC2"}
    if "cell_type" in adata_d11.obs.columns:
        distal_mask = adata_d11.obs["cell_type"].isin(["DT", "LOH"])
    else:
        distal_mask = ~adata_d11.obs["cell_type_distal"].isin(broad_types)

    adata_sub = adata_d11[distal_mask]
    bc16_sub = bc16_series(adata_sub.obs_names)
    df_distal = pd.DataFrame({
        "barcode":           bc16_sub.values + "-1",
        "sample":            adata_sub.obs["sample"].values,
        "cell_type_distal":  adata_sub.obs["cell_type_distal"].astype(str).values,
    })

    out_distal = OUT_DIR / "D7_11_distal_labels.csv"
    df_distal.to_csv(out_distal, index=False)
    print(f"  Wrote {len(df_distal):,} DT+LOH barcodes → {out_distal}")
    print(f"  Distal subtypes: {sorted(df_distal['cell_type_distal'].unique().tolist())}")
    print()

print("Done.")
