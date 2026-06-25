# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

scRNA-seq analysis pipeline for kidney regeneration research. Processes 10x Genomics single-cell data through a four-stage pipeline:

1. **Cell Ranger** (`cellranger/`) — raw FASTQ → gene count matrices (SLURM array job, 14 samples)
2. **CellBender** (`preprocessing/run_cellbender.sh`) — ambient RNA removal (GPU, Singularity container)
3. **Preprocessing** (`preprocessing/preprocessing.py`) — QC, normalization, doublet removal, clustering
4. **DevKidCC** (`run_dkcc.R`) — kidney cell type classification on Seurat objects

Data flows: FASTQ → CellRanger multi outputs → CellBender h5 → preprocessed h5ad → DKCC-annotated h5ad

## Environment Setup

```bash
# Conda (includes R + Python interop via rpy2)
conda env create -f environment.yml

# pip only (Python tools, no R)
pip install -r requirements.txt
```

The Docker image (`ghcr.io/kidneyregeneration/zylberberg2026`) uses pip + `requirements.txt` inside a venv at `/opt/venv`. Python 3.10 is the target version for the container. `environment.yml` targets Python 3.12 with R 4.4 for local development.

## Running the Pipeline

```bash
# Submit CellRanger array job (14 samples via SLURM)
sbatch cellranger/submit_cellranger.sh

# Run preprocessing (orchestrates CellBender + preprocessing.py per sample)
bash preprocessing/run_preprocessing.sh

# DevKidCC on a single file
Rscript run_dkcc.R --input sample.h5ad --output sample_dkcc.h5ad --format h5ad

# DevKidCC batch (recurses over folders)
bash run_dkcc_batch.sh -i /path/to/folder -o h5ad
```

The CellBender container is pulled via Singularity: `docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0`. SLURM jobs bind-mount `/group/kidn3`.

## Key Configuration

- **Reference genome:** GRCh38-2024-A at `/group/kidn3/scRNA_datasets/genomes/`
- **Probe set:** Chromium Human Transcriptome v1.1.0 for GRCh38-2024-A
- **FASTQ source:** `/group/kidn3/Emma/ZYLBERBERG_GEO_SUBMISSION_2026/ZYLBERBERG_2026/`
- **Sample IDs:** 14 samples prefixed `D7_5_` or `D7_11_`, each with H/HC/F variants

## preprocessing.py Details

Operates on h5ad or 10x MTX directories. Key parameters set in-script:
- Doublet rate: 8% expected (Scrublet)
- Gene count filter: 2nd–98th percentile
- MT% cutoff: <4%
- Total counts minimum: >2500
- HVG: Seurat flavor
- Leiden resolution: 1.0, 15 k-NN neighbors, 30 PCA components

Outputs: processed `.h5ad` + a QC plots folder alongside it.

## CI/CD

GitHub Actions (`.github/workflows/docker-publish.yml`) publishes to `ghcr.io/kidneyregeneration/zylberberg2026` on push to `main`, version tags (`v*.*.*`), and PRs. No test suite — validation is done by inspecting SLURM output logs.

## Untracked Directories

`cellranger/` and `preprocessing/` are not tracked by git. They contain large data files (CellBender checkpoints ~1.3 GB, posteriors ~450 MB) and SLURM job logs alongside the processing scripts.

## Purpose
This repository provides code to reproduce the data and figures in a publication that features single cell data. It should contain processing python scripts, bash scripts that tie together workflows and instructions to generate the data. It also builds a container that can be used to run the code to reproduce the paper. 