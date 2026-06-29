# zylberberg2026

Code to reproduce the single-cell RNA-seq data processing in Zylberberg et al. (2026). Raw sequencing data are deposited on GEO under accession **GSE\_\_\_\_\_\_** (pending).

The pipeline runs in four sequential stages:

```
FASTQ → Cell Ranger → CellBender → Preprocessing → DevKidCC
                                 └─ Integration ──┘
```

## Datasets

14 samples across two timepoints (D7\_5 and D7\_11), each with biological replicates:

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

This submits three rounds of SLURM jobs with automatic dependencies:

1. **CellBender** — ambient RNA removal per sample (GPU, ~2 h each)
2. **Preprocessing** — doublet removal, QC filtering, normalisation, HVG selection, cell-cycle regression, clustering, UMAP (8 CPU / 64 GB, ~2 h each)
3. **Integration** — Scanorama batch correction and joint UMAP per timepoint (D7\_5 and D7\_11)

### Run locally (singularity)

```bash
bash preprocessing/run_preprocessing.sh \
    --cellranger-dir /path/to/cellranger/outputs \
    --container /path/to/zylberberg2026.sif \
    --cellbender-container /path/to/cellbender_0.3.0.sif \
    --output-dir /path/to/output \
    --mode local
```

### Resume from a completed stage

If CellBender has already been run, skip it and scan the output directory for existing filtered h5 files:

```bash
bash preprocessing/run_preprocessing.sh \
    --container ghcr.io/kidneyregeneration/zylberberg2026:main \
    --output-dir /path/to/output \
    --mode slurm \
    --start-from preprocessing
```

To run integration only from existing preprocessed h5ad files:

```bash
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
└── integration/
    ├── D7_5_integrated.h5ad
    ├── D7_5_qc/
    ├── D7_11_integrated.h5ad
    └── D7_11_qc/
```

---

## Step 5 — DevKidCC cell type annotation

[DevKidCC](https://github.com/KidneyRegeneration/DevKidCC) classifies cells into kidney lineage subtypes using a Seurat-based reference. Run on the integrated h5ad files from Step 4:

```bash
# Single file
Rscript run_dkcc.R \
    --input output/integration/D7_5_integrated.h5ad \
    --output output/integration/D7_5_integrated_DKCC.h5ad \
    --format h5ad

# Batch (all h5ad files in a folder)
bash run_dkcc_batch.sh -i output/integration/ -o h5ad
```

DevKidCC requires a separate R environment with Seurat, SeuratDisk, and DevKidCC installed. See `environment.yml` for the full dependency list.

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
