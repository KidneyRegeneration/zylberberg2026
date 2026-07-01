#!/usr/bin/env python3
"""
Generate dotplots for D7+5, split by cell type with each subplot grouped by sample.

Plots produced (all PNG, 300 dpi):
  D7_5_dotplots.png            — 6 subplots: NPC1 | NPC2 | PTA | RV/CSB | Distal RV | ED
  D7_5_dotplots_supplementary.png — 4 subplots: NPC1-CDH | PTA-CDH | RV/CSB-CDH | PTA-NOTCH

Each subplot subsets the D7+5 adata to one cell type and plots expression
grouped by sample in canonical FGF/WNT order.

Gene lists are compiled from DOTPLOTS_ALLARA.ipynb.

Usage:
    python figures/plot_dotplots.py \\
        --d7-5      <path>/D7_5_classified.h5ad \\
        --output-dir figures/output/dotplots/
"""

import argparse
import io
import re
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent.parent / "cell_classification"))

from constants import SAMPLE_RENAME, SAMPLE_ORDER  # noqa: E402

# ─── Settings ────────────────────────────────────────────────────────────────

FIG_DPI  = 300
CMAP     = "inferno"
VMIN     = 0
VMAX     = 1
DOT_MIN  = 0   # show fraction of cells 20–100 %
DOT_MAX  = 1.0

# ─── Gene lists (from DOTPLOTS_ALLARA.ipynb) ─────────────────────────────────

GENE_LIST_D7_5 = {
    "NPC1":      ["SIX1", "SIX2", "CITED1", "ITGA8", "WT1"],
    "NPC2":      ["GDNF", "EYA1", "SALL1"],
    "PTA":       ["WT1", "LYPD1", "CDH6", "PAX2", "LHX1"],
    "RV/CSB":    ["PAX2", "EPCAM", "LHX1", "WT1", "MECOM"],
    "Distal RV": ["PAX2", "HNF1B", "POU3F3", "FGF8"],
    "ED":        ["HNF1B", "MECOM", "TFAP2A", "FGF8", "GATA3"],
}

D7_5_CELL_TYPES = ["NPC1", "NPC2", "PTA", "RV/CSB", "Distal RV", "ED"]

GENE_LIST_D7_11 = {
    "NPC":  ["SIX2", "CITED1", "TMEM100", "LYPD1", "ITGA8", "HEY1", "HES1"],
    "EN":   ["PAX8", "PAX2", "EPCAM", "LHX1"],
    "EPod": ["WT1", "MAFB", "PODXL", "NPHS1", "NPHS2", "SYNPO"],
    "PEC":  ["CLDN1"],
    "Pod":  ["NTNG1", "DDN"],
    "EPT":  ["HNF4A", "SLC27A2", "SLC3A1", "LRP2", "CUBN"],
    "PT":   ["SLC44A4", "PTH1R", "SLC39A5", "AGT", "SULT1E1"],
}

D7_11_CELL_TYPES = ["NPC", "EN", "EPod", "PEC", "Pod", "EPT", "PT"]

# Maps each gene-list key → which cell_type label to subset adata to.
# PEC and Pod are early/mature podocyte markers plotted on EPod cells;
# PT mature markers are plotted on EPT cells.
D7_11_SUBSET_MAP = {
    "NPC":  "NPC",
    "EN":   "EN",
    "EPod": "EPod",
    "PEC":  "EPod",
    "Pod":  "EPod",
    "EPT":  "EPT",
    "PT":   "EPT",
}

# Per-subplot vmax overrides (default: VMAX = 1).
# EPod markers (WT1, MAFB, …) are expressed at higher levels.
D7_11_VMAX_MAP = {
    "EPod": 2,
}

GENE_LIST_CDH = {"CDH": ["CDH1", "CDH6", "CDH11", "CDH4"]}
CDH_CELL_TYPES = ["NPC1", "PTA", "RV/CSB"]

GENE_LIST_NOTCH = {
    "NOTCH": ["NOTCH2", "NOTCH1", "HEY1", "NOTCH2NLC", "NOTCH2NLB",],
    "WNT": ["SHISA2", "SFRP1"]
}


# ─── Helpers ─────────────────────────────────────────────────────────────────

def arg_parse():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--d7-5",       required=True,  help="D7_5_classified.h5ad")
    p.add_argument("--d7-11",      required=False, default=None,
                   help="D7_11_classified.h5ad (optional; generates D7+11 dotplots)")
    p.add_argument("--output-dir", required=True,  help="Directory for output PNGs")
    return p.parse_args()


def _display_name(raw_sample: str) -> str:
    suffix = re.sub(r"^D7_\d+_", "", raw_sample)
    return SAMPLE_RENAME.get(suffix, suffix)


def _ordered_raw_samples(adata):
    """Return raw obs sample values in canonical SAMPLE_ORDER."""
    raw_samples = list(adata.obs["sample"].unique())
    label_to_raw = {_display_name(s): s for s in raw_samples}

    ordered = []
    for label in SAMPLE_ORDER:
        if label in label_to_raw:
            ordered.append(label_to_raw[label])

    missing = set(raw_samples) - set(ordered)
    if missing:
        warnings.warn(f"Samples not in SAMPLE_ORDER (appended): {sorted(missing)}")
        ordered += sorted(missing)

    return ordered


def _filter_genes(gene_list, var_names, context=""):
    """Drop genes absent from the dataset; warn about them."""
    var_set = set(var_names)
    filtered = {}
    for group, genes in gene_list.items():
        present = [g for g in genes if g in var_set]
        missing = [g for g in genes if g not in var_set]
        if missing:
            tag = f" [{context}]" if context else ""
            warnings.warn(f"Genes not found in dataset{tag}: {missing}")
        if present:
            filtered[group] = present
    return filtered


def _dotplot_to_image(adata_sub, gene_list, categories_order, title, vmax=VMAX):
    """
    Render one scanpy dotplot to a numpy image array (via BytesIO).
    Returns None if no genes are available or the subset is empty.
    """
    if len(adata_sub) == 0:
        warnings.warn(f"Empty subset for '{title}' — skipping")
        return None

    # Filter to samples actually present in this subset
    present_samples = set(adata_sub.obs["sample"].unique())
    cats = [s for s in categories_order if s in present_samples]
    if not cats:
        warnings.warn(f"No matching samples for '{title}' — skipping")
        return None

    var_names = adata_sub.raw.var_names if adata_sub.raw is not None else adata_sub.var_names
    gl = _filter_genes(gene_list, var_names, title)
    if not gl:
        warnings.warn(f"No genes available for '{title}' — skipping")
        return None

    dp = sc.pl.dotplot(
        adata_sub, gl, groupby="sample", show=False,
        vmin=VMIN, vmax=vmax, dot_min=DOT_MIN, dot_max=DOT_MAX,
        cmap=CMAP, categories_order=cats, return_fig=True,
    )
    # Pass cmap explicitly to style() — avoids scanpy falling back to its default
    
    dp.style(cmap=CMAP, dot_min=DOT_MIN, dot_max=DOT_MAX)
    fig = dp.get_axes()["mainplot_ax"].get_figure()
    fig.suptitle(title, fontsize=9, y=1.02)

    buf = io.BytesIO()
    fig.savefig(buf, format="png", bbox_inches="tight", dpi=FIG_DPI)
    plt.close("all")
    buf.seek(0)
    return mpimg.imread(buf)


def _save_combined(images, out_path):
    """Place rendered dotplot images side by side and save as one PNG."""
    valid = [img for img in images if img is not None]
    if not valid:
        warnings.warn(f"No images to combine for {out_path}")
        return

    n = len(valid)
    fig, axes = plt.subplots(1, n, figsize=(n * 5, 7))
    if n == 1:
        axes = [axes]

    for ax, img in zip(axes, valid):
        ax.imshow(img)
        ax.axis("off")

    plt.tight_layout(pad=0.5)
    plt.savefig(out_path, bbox_inches="tight", dpi=FIG_DPI)
    plt.close("all")
    print(f"  Saved → {out_path}")


# ─── Main plots ──────────────────────────────────────────────────────────────

def plot_d7_5_main(adata, raw_order, out_dir):
    """One subplot per cell type: NPC1 | NPC2 | PTA | RV/CSB | Distal RV | ED.
    Each subplot uses only that cell type's own gene list."""
    print("  Main dotplots (by cell type)…")
    images = []
    for ct in D7_5_CELL_TYPES:
        sub = adata[adata.obs["cell_type"] == ct]
        genes = {ct: GENE_LIST_D7_5[ct]}
        img = _dotplot_to_image(sub, genes, raw_order, ct)
        images.append(img)

    _save_combined(images, out_dir / "D7_5_dotplots.png")


def plot_d7_5_supplementary(adata, raw_order, out_dir):
    """
    Supplementary: CDH genes for NPC1, PTA, RV/CSB + NOTCH/WNT genes for PTA.
    Results in 4 subplots: NPC1-CDH | PTA-CDH | RV/CSB-CDH | PTA-NOTCH
    """
    print("  Supplementary dotplots (CDH + NOTCH)…")
    images = []

    for ct in CDH_CELL_TYPES:
        sub = adata[adata.obs["cell_type"] == ct]
        img = _dotplot_to_image(sub, GENE_LIST_CDH, raw_order, f"{ct} — CDH genes")
        images.append(img)

    pta_sub = adata[adata.obs["cell_type"] == "PTA"]
    img = _dotplot_to_image(pta_sub, GENE_LIST_NOTCH, raw_order, "PTA — NOTCH/WNT genes")
    images.append(img)

    _save_combined(images, out_dir / "D7_5_dotplots_supplementary.png")


def plot_d7_11_main(adata, raw_order, out_dir):
    """One subplot per cell type for D7+11: NPC | EN | EPod | PEC | Pod | EPT | PT.
    PEC and Pod genes are plotted on EPod cells; PT genes on EPT cells."""
    print("  D7+11 main dotplots (by cell type)…")
    images = []
    for ct in D7_11_CELL_TYPES:
        subset_ct = D7_11_SUBSET_MAP.get(ct, ct)
        sub = adata[adata.obs["cell_type"] == subset_ct]
        genes = {ct: GENE_LIST_D7_11[ct]}
        vmax = D7_11_VMAX_MAP.get(ct, VMAX)
        img = _dotplot_to_image(sub, genes, raw_order, ct, vmax=vmax)
        images.append(img)

    _save_combined(images, out_dir / "D7_11_dotplots.png")


# ─── Entry point ─────────────────────────────────────────────────────────────

def main():
    args = arg_parse()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 0

    print(f"Reading D7+5: {args.d7_5}")
    adata_d5 = sc.read_h5ad(args.d7_5)
    print(f"  {len(adata_d5):,} cells")

    raw_order_d5 = _ordered_raw_samples(adata_d5)

    print("\nGenerating D7+5 dotplots…")
    plot_d7_5_main(adata_d5, raw_order_d5, out_dir)
    plot_d7_5_supplementary(adata_d5, raw_order_d5, out_dir)

    if args.d7_11:
        print(f"\nReading D7+11: {args.d7_11}")
        adata_d11 = sc.read_h5ad(args.d7_11)
        print(f"  {len(adata_d11):,} cells")
        raw_order_d11 = _ordered_raw_samples(adata_d11)
        print("\nGenerating D7+11 dotplots…")
        plot_d7_11_main(adata_d11, raw_order_d11, out_dir)

    print("\nDone.")


if __name__ == "__main__":
    main()
