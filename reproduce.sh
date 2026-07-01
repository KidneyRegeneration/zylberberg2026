#!/bin/bash
# reproduce.sh — end-to-end reproduction of the Zylberberg 2026 scRNA-seq pipeline.
#
# Stages:
#   1. Cell Ranger       — FASTQ → gene count matrices (one job per sample)
#   2. CellBender        — ambient RNA removal (GPU)
#   3. Preprocessing     — QC, doublet removal, normalisation, clustering
#   4. Integration       — Scanorama batch correction per timepoint
#   5. Apply embeddings  — transfer reference UMAP + Leiden labels
#   6. Cell classification — assign cell types; distal subcluster for D7+11
#
# Stages 2-6 are orchestrated by preprocessing/run_preprocessing.sh.
# In SLURM mode, stages 2-6 are submitted as a launcher job that depends
# on all Cell Ranger jobs completing successfully.
#
# Usage:
#   bash reproduce.sh --fastq-dir /path/to/fastqs --output-dir /path/to/output \
#                     --container ghcr.io/kidneyregeneration/zylberberg2026:main \
#                     --cellbender-container /path/to/cellbender.sif

set -euo pipefail
shopt -s nullglob

# When submitted via `sbatch reproduce.sh`, SLURM copies the script to a spool
# directory, so BASH_SOURCE[0] points there rather than the repo.
# SLURM_SUBMIT_DIR is always the directory where sbatch was called, so use it
# when running inside a SLURM job (and run sbatch from the repo root).
if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    SCRIPT_DIR=$(realpath "${SLURM_SUBMIT_DIR}")
else
    SCRIPT_DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
fi
PREPROCESSING_DIR="${SCRIPT_DIR}/preprocessing"

# Verify the preprocessing script is where we expect it
if [[ ! -f "${PREPROCESSING_DIR}/run_preprocessing.sh" ]]; then
    echo "Error: cannot find preprocessing/run_preprocessing.sh relative to this script."
    echo "       Script dir resolved to: ${SCRIPT_DIR}"
    echo "       Run sbatch from the repo root directory."
    exit 1
fi

# ─── Defaults ────────────────────────────────────────────────────────────────

MODE="slurm"
FORCE=false
FIGURES_ONLY=false
FASTQ_DIR=""
OUTPUT_DIR=""
CONTAINER="docker://ghcr.io/kidneyregeneration/zylberberg2026:main"
CELLBENDER_CONTAINER="docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0"
REF="/group/kidn3/scRNA_datasets/genomes/refdata-gex-GRCh38-2024-A"
PROBESET="/group/kidn3/scRNA_datasets/probe_sets/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv"
D7_5_H5AD_INPUT=""
D7_11_H5AD_INPUT=""
SAMPLES=()

# Cell Ranger SLURM resources
CR_PARTITION="prod_long"
CR_CPUS=32
CR_MEM="256G"
CR_TIME="3-00:00:00"

# ─── Usage ───────────────────────────────────────────────────────────────────

usage() {
    cat <<EOF
Usage: $0 [OPTIONS]

Required (full pipeline):
  -f, --fastq-dir DIR              Directory containing all sample FASTQ files.
                                   Files must follow 10x naming:
                                   {SAMPLE}_S1_L00{N}_R{1,2}_001.fastq.gz
  -o, --output-dir DIR             Root directory for all pipeline outputs.
  -C, --container IMAGE            Singularity/Apptainer image for preprocessing
                                   and integration steps.

Figures-only mode (skip preprocessing, reproduce figures from existing h5ad files):
      --figures-only               Skip all pipeline stages (Cell Ranger through
                                   classification) and generate figures directly from
                                   the two pre-processed h5ad files supplied below.
                                   Use this to reproduce published figures exactly,
                                   bypassing the small stochasticity in Cell Ranger
                                   and other upstream steps.
      --d7-5-h5ad  FILE            Path to D7_5_classified.h5ad  (required with --figures-only)
      --d7-11-h5ad FILE            Path to D7_11_classified.h5ad (required with --figures-only)

Optional:
  -b, --cellbender-container IMAGE CellBender container image.
                                   (default: docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0)
  -r, --ref DIR                    Cell Ranger reference genome directory.
                                   (default: $REF)
  -p, --probeset CSV               Cell Ranger probe set CSV.
                                   (default: $PROBESET)
  -m, --mode MODE                  Execution mode: local or slurm. (default: slurm)
  -F, --force                      Re-run every stage even if its output files already exist.
                                   Without this flag each stage is skipped when outputs are
                                   already present (useful for resuming interrupted runs).
  -h, --help                       Show this help.

Output structure:
  OUTPUT_DIR/
  ├── cellranger/{SAMPLE}/         Cell Ranger outputs
  └── processed/
      ├── {SAMPLE}/cellbender/     CellBender outputs
      ├── {SAMPLE}/preprocessing/  Preprocessed h5ad + QC plots
      └── integration/             Integrated h5ad per timepoint
EOF
    exit 0
}

# ─── Argument parsing ─────────────────────────────────────────────────────────

while [[ $# -gt 0 ]]; do
    case "$1" in
        -f|--fastq-dir)            FASTQ_DIR="$2";             shift 2 ;;
        -o|--output-dir)           OUTPUT_DIR="$2";            shift 2 ;;
        -C|--container)            CONTAINER="$2";             shift 2 ;;
        -b|--cellbender-container) CELLBENDER_CONTAINER="$2"; shift 2 ;;
        -r|--ref)                  REF="$2";                   shift 2 ;;
        -p|--probeset)             PROBESET="$2";              shift 2 ;;
        -m|--mode)                 MODE="$2";                  shift 2 ;;
        -F|--force)                FORCE=true;                 shift   ;;
        --figures-only)            FIGURES_ONLY=true;          shift   ;;
        --d7-5-h5ad)               D7_5_H5AD_INPUT="$2";      shift 2 ;;
        --d7-11-h5ad)              D7_11_H5AD_INPUT="$2";     shift 2 ;;
        -h|--help) usage ;;
        *) echo "Unknown argument: $1"; usage ;;
    esac
done

# ─── Validation ──────────────────────────────────────────────────────────────

[[ -z "$OUTPUT_DIR" ]] && { echo "Error: --output-dir is required"; usage; }
[[ -z "$CONTAINER"  ]] && { echo "Error: --container is required";  usage; }
[[ "$MODE" != "local" && "$MODE" != "slurm" ]] && {
    echo "Error: --mode must be 'local' or 'slurm'"; exit 1; }

mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR=$(realpath "$OUTPUT_DIR")

if [ "$FIGURES_ONLY" = "true" ]; then
    # ── Figures-only mode validation ────────────────────────────────────────
    [[ -z "$D7_5_H5AD_INPUT"  ]] && { echo "Error: --d7-5-h5ad is required with --figures-only";  exit 1; }
    [[ -z "$D7_11_H5AD_INPUT" ]] && { echo "Error: --d7-11-h5ad is required with --figures-only"; exit 1; }
    [[ ! -f "$D7_5_H5AD_INPUT"  ]] && { echo "Error: D7+5 h5ad not found: $D7_5_H5AD_INPUT";  exit 1; }
    [[ ! -f "$D7_11_H5AD_INPUT" ]] && { echo "Error: D7+11 h5ad not found: $D7_11_H5AD_INPUT"; exit 1; }
    D7_5_H5AD_INPUT=$(realpath "$D7_5_H5AD_INPUT")
    D7_11_H5AD_INPUT=$(realpath "$D7_11_H5AD_INPUT")
else
    # ── Full-pipeline validation ─────────────────────────────────────────────
    [[ -z "$FASTQ_DIR" ]] && { echo "Error: --fastq-dir is required (or use --figures-only)"; usage; }
    FASTQ_DIR=$(realpath "$FASTQ_DIR")
    [[ ! -d "$FASTQ_DIR" ]] && { echo "Error: FASTQ directory not found: $FASTQ_DIR"; exit 1; }
    [[ ! -d "$REF"       ]] && { echo "Error: Reference genome not found: $REF"; exit 1; }
    [[ ! -f "$PROBESET"  ]] && { echo "Error: Probe set CSV not found: $PROBESET"; exit 1; }
    if [ "$MODE" = "local" ] && ! command -v cellranger &>/dev/null; then
        echo "Error: 'cellranger' not found in PATH. Install it or use --mode slurm."
        exit 1
    fi

    # ── Discover samples from FASTQ filenames ────────────────────────────────
    mapfile -t SAMPLES < <(
        find "$FASTQ_DIR" -maxdepth 1 -name "*_L001_R1_001.fastq.gz" \
        | xargs -I{} basename {} \
        | sed 's/_S[0-9]*_L[0-9]*_R[0-9]*_[0-9]*.fastq.gz//' \
        | sort -u
    )
    if [ ${#SAMPLES[@]} -eq 0 ]; then
        echo "Error: no FASTQ files found in $FASTQ_DIR"
        echo "       Expected naming: {SAMPLE}_S1_L001_R1_001.fastq.gz"
        exit 1
    fi
fi

echo "========================================"
echo "  Zylberberg 2026 — reproduce.sh"
echo "========================================"

if [ "$FIGURES_ONLY" = "false" ]; then
    # Verify that the reference barcode CSVs are present.  These are extracted once
    # from the reference h5ads by extract_reference_embeddings.py and committed to
    # the repo.  They are not generated by the pipeline itself.
    MISSING_CSVS=()
    for csv_file in \
        "${PREPROCESSING_DIR}/reference_embeddings/D7_5_cell_types.csv" \
        "${PREPROCESSING_DIR}/reference_embeddings/D7_11_cell_types.csv" \
        "${PREPROCESSING_DIR}/reference_embeddings/D7_11_distal_labels.csv"
    do
        [ ! -f "$csv_file" ] && MISSING_CSVS+=("$csv_file")
    done

    if [ ${#MISSING_CSVS[@]} -gt 0 ]; then
        echo ""
        echo "ERROR: Required reference CSV(s) not found:"
        for f in "${MISSING_CSVS[@]}"; do echo "  $f"; done
        echo ""
        echo "These CSVs are extracted once from the reference h5ad files and must"
        echo "be committed to the repository before the pipeline can run."
        echo "Generate them by running extract_reference_embeddings.py inside the"
        echo "container (requires access to the reference h5ad files), then commit:"
        echo ""
        echo "  singularity exec -B /group/kidn3 <image.sif> \\"
        echo "      python extract_reference_embeddings.py"
        echo ""
        echo "  git add preprocessing/reference_embeddings/"
        echo "  git commit -m 'add reference barcode CSVs'"
        echo ""
        exit 1
    fi
fi

echo "Mode:          $MODE"
if [ "$FIGURES_ONLY" = "true" ]; then
    echo "Figures-only:  yes"
    echo "D7+5 h5ad:     $D7_5_H5AD_INPUT"
    echo "D7+11 h5ad:    $D7_11_H5AD_INPUT"
else
    echo "FASTQs:        $FASTQ_DIR"
    echo "Reference:     $REF"
    echo "CellBender:    $CELLBENDER_CONTAINER"
    echo "Samples (${#SAMPLES[@]}):"
    for s in "${SAMPLES[@]}"; do echo "  $s"; done
fi
echo "Output:        $OUTPUT_DIR"
echo "Container:     $CONTAINER"
echo ""

CR_OUTDIR="${OUTPUT_DIR}/cellranger"
PROCESSED_DIR="${OUTPUT_DIR}/processed"
CLASSIFY_OUTDIR="${PROCESSED_DIR}/cell_classification"
D7_5_H5AD="${CLASSIFY_OUTDIR}/D7_5/D7_5_classified.h5ad"
D7_11_H5AD="${CLASSIFY_OUTDIR}/D7_11/D7_11_classified.h5ad"
FIGURES_OUTDIR="${OUTPUT_DIR}/figures"

# In figures-only mode, point directly at the user-supplied h5ads
if [ "$FIGURES_ONLY" = "true" ]; then
    D7_5_H5AD="$D7_5_H5AD_INPUT"
    D7_11_H5AD="$D7_11_H5AD_INPUT"
    D7_5_PARENT=$(dirname "$D7_5_H5AD")
    D7_11_PARENT=$(dirname "$D7_11_H5AD")
    FIG_BIND="${FIGURES_OUTDIR},${SCRIPT_DIR},${D7_5_PARENT},${D7_11_PARENT}"
else
    FIG_BIND="${OUTPUT_DIR},${SCRIPT_DIR}"
    mkdir -p "$CR_OUTDIR"
fi
mkdir -p "$FIGURES_OUTDIR"

# ─── Stage 1: Cell Ranger ────────────────────────────────────────────────────

CR_JOB_IDS=""   # colon-separated SLURM job IDs, empty if none submitted

if [ "$FIGURES_ONLY" = "false" ]; then

echo "=== Stage 1: Cell Ranger ==="

for sample in "${SAMPLES[@]}"; do
    csv_file="${CR_OUTDIR}/${sample}.csv"

    # Write per-sample multi config
    cat > "$csv_file" <<CSV
[gene-expression]
reference,${REF}
probe-set,${PROBESET}
create-bam,false

[libraries]
fastq_id,fastqs,feature_types
${sample},${FASTQ_DIR},Gene Expression
CSV

    sample_outdir="${CR_OUTDIR}/${sample}"

    if [ "$FORCE" = "false" ] && [ -f "${sample_outdir}/outs/multi/count/raw_feature_bc_matrix.h5" ]; then
        echo "  $sample — Cell Ranger output exists, skipping"
        continue
    fi

    echo "  $sample"
    if [ "$MODE" = "slurm" ]; then
        WRAP_CMD="cd ${CR_OUTDIR} && module load cellranger && cellranger multi --id ${sample} --csv ${csv_file} --localcores ${CR_CPUS} --localmem 250"
        job_id=$(sbatch --parsable \
            --job-name="cr_${sample}" \
            --partition="${CR_PARTITION}" \
            --cpus-per-task="${CR_CPUS}" \
            --mem="${CR_MEM}" \
            --time="${CR_TIME}" \
            --wrap "$WRAP_CMD")
        CR_JOB_IDS="${CR_JOB_IDS:+${CR_JOB_IDS}:}${job_id}"
        echo "    Submitted Cell Ranger job $job_id"
    else
        (cd "$CR_OUTDIR" && cellranger multi \
            --id "$sample" \
            --csv "$csv_file" \
            --localcores "$(nproc)" \
            --localmem 250)
    fi
done
echo ""

fi  # FIGURES_ONLY=false

# ─── Stages 2-6: CellBender → Preprocessing → Integration → Apply embeddings → Classification ─
# Orchestrated by preprocessing/run_preprocessing.sh.
# In SLURM mode this runs as a lightweight launcher job that depends on all
# Cell Ranger jobs, and itself submits the CellBender/preprocessing/integration
# jobs with their own dependencies.
#
# Paths are written literally into the submitted script via a heredoc so that
# SLURM does not need to resolve any variables at job runtime.

# Propagate --force to run_preprocessing.sh
FORCE_ARG=""
[ "$FORCE" = "true" ] && FORCE_ARG="--force"

if [ "$FIGURES_ONLY" = "false" ]; then

echo "=== Stages 2-6: CellBender / Preprocessing / Integration / Apply embeddings / Cell classification ==="

if [ "$MODE" = "slurm" ]; then
    dep_flag=""
    if [ -n "$CR_JOB_IDS" ]; then
        dep_flag="--dependency=afterok:${CR_JOB_IDS}"
    fi

    job_id=$(sbatch --parsable $dep_flag \
        --job-name="pp_launcher" \
        --partition=prod_short,prod_med,prod_long \
        --cpus-per-task=1 --mem=4G --time=00:30:00 \
        <<LAUNCHER
#!/bin/bash
set -euo pipefail

# Stages 2-6: CellBender / Preprocessing / Integration / Apply embeddings / Classification
# Writes ${PROCESSED_DIR}/.classify_job_ids on completion (D7_5=<id> / D7_11=<id>).
bash "${PREPROCESSING_DIR}/run_preprocessing.sh" \
    --cellranger-dir "${CR_OUTDIR}" \
    --container "${CONTAINER}" \
    --cellbender-container "${CELLBENDER_CONTAINER}" \
    --output-dir "${PROCESSED_DIR}" \
    --mode slurm \
    ${FORCE_ARG}

# Build afterok dependency from classification job IDs written above.
classify_dep=""
ids_file="${PROCESSED_DIR}/.classify_job_ids"
if [ -f "\$ids_file" ]; then
    dep_parts=""
    while IFS='=' read -r _k _v; do
        if [ -n "\$_v" ]; then
            if [ -n "\$dep_parts" ]; then dep_parts="\$dep_parts:\$_v"; else dep_parts="\$_v"; fi
        fi
    done < "\$ids_file"
    [ -n "\$dep_parts" ] && classify_dep="--dependency=afterok:\$dep_parts"
fi

# Stage 7: UMAP figures
umap_sentinel="${FIGURES_OUTDIR}/umaps/D7_5_umap_by_sample.png"
if [ "${FORCE}" = "false" ] && [ -f "\$umap_sentinel" ]; then
    echo "  UMAP figures already exist, skipping"
else
    mkdir -p "${FIGURES_OUTDIR}/umaps"
    umap_job=\$(sbatch --parsable \$classify_dep \
        --job-name="fig_umaps" \
        --partition=prod_short,prod_med,prod_long \
        --cpus-per-task=4 --mem=32G --time=01:00:00 \
        --wrap "module load apptainer && apptainer exec -B ${OUTPUT_DIR},${SCRIPT_DIR} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_umaps.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/umaps")
    echo "  Submitted UMAP figures job \$umap_job (dep: \${classify_dep:-none})"
fi

# Stage 8: Proportion barplots
prop_sentinel="${FIGURES_OUTDIR}/proportions/D7_5_proportions.png"
if [ "${FORCE}" = "false" ] && [ -f "\$prop_sentinel" ]; then
    echo "  Proportion figures already exist, skipping"
else
    mkdir -p "${FIGURES_OUTDIR}/proportions"
    prop_job=\$(sbatch --parsable \$classify_dep \
        --job-name="fig_props" \
        --partition=prod_short,prod_med,prod_long \
        --cpus-per-task=4 --mem=32G --time=01:00:00 \
        --wrap "module load apptainer && apptainer exec -B ${OUTPUT_DIR},${SCRIPT_DIR} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_proportions.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/proportions")
    echo "  Submitted proportion barplots job \$prop_job (dep: \${classify_dep:-none})"
fi

# Stage 9: Dotplots
dot_sentinel="${FIGURES_OUTDIR}/dotplots/D7_5_dotplots.png"
if [ "${FORCE}" = "false" ] && [ -f "\$dot_sentinel" ]; then
    echo "  Dotplot figures already exist, skipping"
else
    mkdir -p "${FIGURES_OUTDIR}/dotplots"
    dot_job=\$(sbatch --parsable \$classify_dep \
        --job-name="fig_dots" \
        --partition=prod_short,prod_med,prod_long \
        --cpus-per-task=4 --mem=32G --time=01:00:00 \
        --wrap "module load apptainer && apptainer exec -B ${OUTPUT_DIR},${SCRIPT_DIR} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_dotplots.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/dotplots")
    echo "  Submitted dotplots job \$dot_job (dep: \${classify_dep:-none})"
fi

# Stage 10: Violin plots
vln_sentinel="${FIGURES_OUTDIR}/violins/D7_5_RV_CSB_violins.png"
if [ "${FORCE}" = "false" ] && [ -f "\$vln_sentinel" ]; then
    echo "  Violin figures already exist, skipping"
else
    mkdir -p "${FIGURES_OUTDIR}/violins"
    vln_job=\$(sbatch --parsable \$classify_dep \
        --job-name="fig_vlns" \
        --partition=prod_short,prod_med,prod_long \
        --cpus-per-task=4 --mem=32G --time=01:00:00 \
        --wrap "module load apptainer && apptainer exec -B ${OUTPUT_DIR},${SCRIPT_DIR} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_violins.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/violins")
    echo "  Submitted violin plots job \$vln_job (dep: \${classify_dep:-none})"
fi
LAUNCHER
    )
    echo "  Submitted preprocessing launcher job $job_id"
    if [ -n "$CR_JOB_IDS" ]; then
        echo "  (depends on Cell Ranger jobs: ${CR_JOB_IDS})"
    fi
else
    bash "${PREPROCESSING_DIR}/run_preprocessing.sh" \
        --cellranger-dir "${CR_OUTDIR}" \
        --container "${CONTAINER}" \
        --cellbender-container "${CELLBENDER_CONTAINER}" \
        --output-dir "${PROCESSED_DIR}" \
        --mode local \
        ${FORCE_ARG}
fi

echo ""
echo "=== Pipeline submitted ==="
if [ "$MODE" = "slurm" ]; then
    echo ""
    echo "Monitor progress with:"
    echo "  squeue -u \$USER"
fi

fi  # FIGURES_ONLY=false

# ─── Stages 7-9: Figures ─────────────────────────────────────────────────────
# In SLURM mode the pp_launcher job (above) submits figure SLURM jobs with
# afterok dependencies on the classification job IDs, so they automatically
# queue behind the pipeline.  The blocks below only run when the classified
# h5ads already exist (re-run / --force case), in local mode, or in
# --figures-only mode.

echo ""
echo "=== Stage 7: UMAP figures ==="

UMAP_SENTINEL="${FIGURES_OUTDIR}/umaps/D7_5_umap_by_sample.png"

if [ "$FORCE" = "false" ] && [ -f "$UMAP_SENTINEL" ]; then
    echo "  UMAP figures exist, skipping (use --force to regenerate)"
elif [ ! -f "$D7_5_H5AD" ] || [ ! -f "$D7_11_H5AD" ]; then
    if [ "$MODE" = "slurm" ]; then
        echo "  UMAP job queued inside the preprocessing launcher (runs after classification)"
    else
        echo "  Classified h5ad files not found — cannot generate UMAPs"
    fi
else
    mkdir -p "${FIGURES_OUTDIR}/umaps"
    if [ "$MODE" = "slurm" ]; then
        umap_job=$(sbatch --parsable \
            --job-name="fig_umaps" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=01:00:00 \
            --wrap "module load apptainer && apptainer exec -B ${FIG_BIND} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_umaps.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/umaps")
        echo "  Submitted UMAP figures job $umap_job"
    else
        singularity exec -B "${FIG_BIND}" "${CONTAINER}" \
            python "${SCRIPT_DIR}/figures/plot_umaps.py" \
            --d7-5  "${D7_5_H5AD}" \
            --d7-11 "${D7_11_H5AD}" \
            --output-dir "${FIGURES_OUTDIR}/umaps"
    fi
fi

echo ""
echo "=== Stage 8: Proportion barplots ==="

PROP_SENTINEL="${FIGURES_OUTDIR}/proportions/D7_5_proportions.png"

if [ "$FORCE" = "false" ] && [ -f "$PROP_SENTINEL" ]; then
    echo "  Proportion figures exist, skipping (use --force to regenerate)"
elif [ ! -f "$D7_5_H5AD" ] || [ ! -f "$D7_11_H5AD" ]; then
    if [ "$MODE" = "slurm" ]; then
        echo "  Proportions job queued inside the preprocessing launcher (runs after classification)"
    else
        echo "  Classified h5ad files not found — cannot generate proportion plots"
    fi
else
    mkdir -p "${FIGURES_OUTDIR}/proportions"
    if [ "$MODE" = "slurm" ]; then
        prop_job=$(sbatch --parsable \
            --job-name="fig_props" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=01:00:00 \
            --wrap "module load apptainer && apptainer exec -B ${FIG_BIND} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_proportions.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/proportions")
        echo "  Submitted proportion barplots job $prop_job"
    else
        singularity exec -B "${FIG_BIND}" "${CONTAINER}" \
            python "${SCRIPT_DIR}/figures/plot_proportions.py" \
            --d7-5  "${D7_5_H5AD}" \
            --d7-11 "${D7_11_H5AD}" \
            --output-dir "${FIGURES_OUTDIR}/proportions"
    fi
fi

echo ""
echo "=== Stage 9: Dotplots ==="

DOT_SENTINEL="${FIGURES_OUTDIR}/dotplots/D7_5_dotplots.png"

if [ "$FORCE" = "false" ] && [ -f "$DOT_SENTINEL" ]; then
    echo "  Dotplot figures exist, skipping (use --force to regenerate)"
elif [ ! -f "$D7_5_H5AD" ]; then
    if [ "$MODE" = "slurm" ]; then
        echo "  Dotplot job queued inside the preprocessing launcher (runs after classification)"
    else
        echo "  Classified h5ad files not found — cannot generate dotplots"
    fi
else
    mkdir -p "${FIGURES_OUTDIR}/dotplots"
    if [ "$MODE" = "slurm" ]; then
        dot_job=$(sbatch --parsable \
            --job-name="fig_dots" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=01:00:00 \
            --wrap "module load apptainer && apptainer exec -B ${FIG_BIND} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_dotplots.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/dotplots")
        echo "  Submitted dotplots job $dot_job"
    else
        singularity exec -B "${FIG_BIND}" "${CONTAINER}" \
            python "${SCRIPT_DIR}/figures/plot_dotplots.py" \
            --d7-5  "${D7_5_H5AD}" \
            --d7-11 "${D7_11_H5AD}" \
            --output-dir "${FIGURES_OUTDIR}/dotplots"
    fi
fi

echo ""
echo "=== Stage 10: Violin plots ==="

VLN_SENTINEL="${FIGURES_OUTDIR}/violins/D7_5_RV_CSB_violins.png"

if [ "$FORCE" = "false" ] && [ -f "$VLN_SENTINEL" ]; then
    echo "  Violin figures exist, skipping (use --force to regenerate)"
elif [ ! -f "$D7_5_H5AD" ]; then
    if [ "$MODE" = "slurm" ]; then
        echo "  Violin job queued inside the preprocessing launcher (runs after classification)"
    else
        echo "  Classified h5ad files not found — cannot generate violin plots"
    fi
else
    mkdir -p "${FIGURES_OUTDIR}/violins"
    if [ "$MODE" = "slurm" ]; then
        vln_job=$(sbatch --parsable \
            --job-name="fig_vlns" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=01:00:00 \
            --wrap "module load apptainer && apptainer exec -B ${FIG_BIND} ${CONTAINER} python ${SCRIPT_DIR}/figures/plot_violins.py --d7-5 ${D7_5_H5AD} --d7-11 ${D7_11_H5AD} --output-dir ${FIGURES_OUTDIR}/violins")
        echo "  Submitted violin plots job $vln_job"
    else
        singularity exec -B "${FIG_BIND}" "${CONTAINER}" \
            python "${SCRIPT_DIR}/figures/plot_violins.py" \
            --d7-5  "${D7_5_H5AD}" \
            --d7-11 "${D7_11_H5AD}" \
            --output-dir "${FIGURES_OUTDIR}/violins"
    fi
fi
