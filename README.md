# zylberberg2026

Code to reproduce the single-cell RNA-seq data processing in Zylberberg et al. (2026). Raw sequencing data are deposited on GEO under accession **GSE\_\_\_\_\_\_** (pending).

The pipeline runs in three sequential stages:

```
FASTQ → Cell Ranger → CellBender → Preprocessing
                                 └─ Integration
```

## Datasets

14 samples across two timepoints (D7\_5 and D7\_11):

| Timepoint | Samples |
|-----------|---------|
| D7\_5 | D7\_5\_F8bH, D7\_5\_F8bHC, D7\_5\_F9H, D7\_5\_F9HC, D7\_5\_F10H, D7\_5\_F10HC, D7\_5\_F10\_F8bHC |
| D7\_11 | D7\_11\_F8bH, D7\_11\_F8bHC, D7\_11\_F9H, D7\_11\_F9HC, D7\_11\_F10H, D7\_11\_F10HC, D7\_11\_F10\_F8bHC |

## Requirements

- [Cell Ranger](https://www.10xgenomics.com/support/software/cell-ranger) (available as an HPC module)
- [Singularity](https://sylabs.io/singularity/) / [Apptainer](https://apptainer.org/) for containerised steps
- A GPU node for CellBender
- SLURM (for HPC execution) or a local machine with sufficient RAM (≥64 GB for preprocessing)

All Python dependencies are pinned in `requirements.txt`. The pre-built container image is available at:

```
ghcr.io/kidneyregeneration/zylberberg2026:main
```

To pull it locally:

```bash
singularity pull zylberberg2026.sif docker://ghcr.io/kidneyregeneration/zylberberg2026:main
```

---

## Step 1 — Download data from GEO

Install the [SRA Toolkit](https://github.com/ncbi/sra-tools) then download and convert to FASTQ:

```bash
# Download all runs for the accession
prefetch --option-file accession_list.txt --output-directory sra/

# Convert to FASTQ (run for each SRR accession)
fastq-dump --split-files --gzip sra/<SRR_ACCESSION>/<SRR_ACCESSION>.sra \
    --outdir fastq/<SAMPLE_NAME>/
```

The expected directory structure after conversion:

```
fastq/
├── D7_5_F8bH/
│   ├── <SRR>_S1_L001_R1_001.fastq.gz
│   └── <SRR>_S1_L001_R2_001.fastq.gz
├── D7_5_F8bHC/
...
```

---

## Step 2 — Download reference genome and probe set

Cell Ranger requires the GRCh38-2024-A reference and the Chromium Fixed RNA probe set:

```bash
# Reference genome
curl -O https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2024-A.tar.gz
tar -xzf refdata-gex-GRCh38-2024-A.tar.gz

# Probe set (Flex/Fixed RNA)
curl -O https://cf.10xgenomics.com/supp/cell-exp/probe_sets/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv
```

Update the paths in `cellranger/submit_cellranger.sh` to point to your local copies:

```bash
REF=/path/to/refdata-gex-GRCh38-2024-A
PROBESET=/path/to/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv
FASTQ_DIR=/path/to/fastq
```

---

## Step 3 — Cell Ranger

Cell Ranger `multi` is run as a SLURM array job across all 14 samples (256 GB RAM, 32 cores, 3-day limit):

```bash
sbatch cellranger/submit_cellranger.sh
```

Each sample produces output at `<SAMPLE>/outs/multi/count/raw_feature_bc_matrix.h5`, which is the input to the next stage.

---

## Step 4 — CellBender, preprocessing, and integration

The `run_preprocessing.sh` script orchestrates the remaining stages. It is designed to run on a SLURM cluster (default) or locally, and supports resuming from any stage.

### Full pipeline from scratch (SLURM)

```bash
bash preprocessing/run_preprocessing.sh \
    --cellranger-dir /path/to/cellranger/outputs \
    --container ghcr.io/kidneyregeneration/zylberberg2026:main \
    --cellbender-container /path/to/cellbender_0.3.0.sif \
    --output-dir /path/to/output \
    --mode slurm
```

This submits five rounds of SLURM jobs with automatic dependencies:

1. **CellBender** — ambient RNA removal per sample (GPU, ~2 h each)
2. **Preprocessing** — doublet removal, QC filtering, normalisation, HVG selection, cell-cycle regression, clustering, UMAP (8 CPU / 64 GB, ~2 h each)
3. **Integration** — Scanorama batch correction and joint UMAP per timepoint (D7\_5 and D7\_11)
4. **Apply reference embeddings** — transfers UMAP coordinates and Leiden cluster labels from the reference dataset onto the integrated objects
5. **Cell classification** — assigns cell types from Leiden cluster labels; for D7+11 also sub-clusters the distal (DT) population at Leiden resolution 0.5

### Run locally (singularity)

```bash
bash preprocessing/run_preprocessing.sh \
    --cellranger-dir /path/to/cellranger/outputs \
    --container /path/to/zylberberg2026.sif \
    --cellbender-container /path/to/cellbender_0.3.0.sif \
    --output-dir /path/to/output \
    --mode local
```

### Resuming and re-running

By default every stage checks whether its output file already exists and skips itself if it does, so interrupted runs can be resumed safely by re-running the same command.

To force all stages to re-run regardless of existing outputs, add `-F` / `--force`:

```bash
bash reproduce.sh \
    --fastq-dir /path/to/fastqs \
    --output-dir /path/to/output \
    --container ghcr.io/kidneyregeneration/zylberberg2026:main \
    --force
```

The same flag is accepted by `run_preprocessing.sh` directly. You can also skip earlier stages entirely with `--start-from`:

```bash
# Skip CellBender, resume from preprocessing
bash preprocessing/run_preprocessing.sh \
    --container ghcr.io/kidneyregeneration/zylberberg2026:main \
    --output-dir /path/to/output \
    --mode slurm \
    --start-from preprocessing

# Run integration only from existing preprocessed h5ad files
bash preprocessing/run_preprocessing.sh \
    --container ghcr.io/kidneyregeneration/zylberberg2026:main \
    --output-dir /path/to/output \
    --mode slurm \
    --start-from integration
```

### Output structure

```
output/
├── <SAMPLE>/
│   ├── cellbender/
│   │   ├── <SAMPLE>_cellbender.h5
│   │   └── <SAMPLE>_cellbender_filtered.h5
│   └── preprocessing/
│       ├── <SAMPLE>.h5ad
│       └── qc_plots/
├── integration/
│   ├── D7_5_integrated.h5ad
│   ├── D7_5_integrated_reference_embeddings.h5ad
│   ├── D7_5_qc/
│   ├── D7_11_integrated.h5ad
│   ├── D7_11_integrated_reference_embeddings.h5ad
│   └── D7_11_qc/
└── cell_classification/
    ├── D7_5/
    │   ├── D7_5_classified.h5ad
    │   ├── umap_leiden.png
    │   ├── umap_cell_type.png
    │   ├── umap_chir.png
    │   ├── umap_marker_genes.png
    │   └── D7_5_violin.cell_type.svg
    └── D7_11/
        ├── D7_11_classified.h5ad
        ├── umap_leiden.png
        ├── umap_cell_type.png
        ├── umap_chir.png
        ├── umap_marker_genes.png
        ├── umap_cell_type_distal.png
        ├── umap_distal_cells.png
        ├── D7_11_violin.cell_type.svg
        └── D7_11_violin.cell_type_distal.svg
```

The `_reference_embeddings.h5ad` files contain the UMAP coordinates and Leiden cluster labels transferred from the reference dataset. When these files are present the apply-embeddings stage is skipped on subsequent runs (unless `--force` is passed). The `_classified.h5ad` files add `cell_type` and `chir` columns; D7+11 additionally gains `cell_type_distal` (Cluster 1–6 for DT/LOH cells, cell_type value for all others), assigned by barcode matching against `preprocessing/reference_embeddings/D7_11_distal_labels.csv`.

---

## REPRODUCE FIGURES ONLY

The upstream steps (Cell Ranger, CellBender, preprocessing, integration, and cell classification) involve small sources of stochasticity — in particular Cell Ranger's internal read assignment and CellBender's variational inference — that mean exact numerical results may differ slightly between runs even on the same hardware.

To reproduce the **published figures exactly** without re-running the full pipeline, download the processed h5ad files from GEO and pass them directly to `reproduce.sh` using the `--figures-only` flag:

```bash
bash reproduce.sh \
    --figures-only \
    --d7-5-h5ad  /path/to/D7_5_classified.h5ad \
    --d7-11-h5ad /path/to/D7_11_classified.h5ad \
    --output-dir /path/to/figures_output \
    --container  ghcr.io/kidneyregeneration/zylberberg2026:main
```

This skips all preprocessing stages (stages 1–6) and runs only the three figure-generation scripts:

| Stage | Script | Output subdirectory |
|-------|--------|---------------------|
| 7 — UMAP panels | `figures/plot_umaps.py` | `figures_output/figures/umaps/` |
| 8 — Proportion barplots | `figures/plot_proportions.py` | `figures_output/figures/proportions/` |
| 9 — Dotplots | `figures/plot_dotplots.py` | `figures_output/figures/dotplots/` |

In SLURM mode the three figure jobs are submitted immediately (no dependency chain needed). In local mode they run sequentially in the same shell.

The `--fastq-dir`, `--ref`, `--probeset`, and `--cellbender-container` flags are **not** required when using `--figures-only`.

---

## Preprocessing parameters

| Parameter | Value |
|-----------|-------|
| Minimum genes per cell | 250 |
| Minimum cells per gene | 3 |
| Expected doublet rate (Scrublet) | 8% |
| Gene count filter | 2nd–98th percentile |
| Mitochondrial content cutoff | < 4% |
| Minimum total counts | > 2 500 |
| Highly variable genes | Seurat flavour |
| PCA components | 30 |
| k-NN neighbours | 15 |
| Leiden resolution | 1.0 |
| Batch correction | Scanorama |
