#!/bin/bash
# Pipeline: CellRanger outputs → CellBender → Preprocessing → Integration
# Use --start-from to skip completed stages.

set -euo pipefail
shopt -s nullglob

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(dirname "$SCRIPT_DIR")
CLASSIFY_DIR="${REPO_DIR}/cell_classification"

MODE="slurm"
START_FROM="cellbender"
FORCE=false
CELLRANGER_DIR=""
CONTAINER=""
CELLBENDER_CONTAINER="docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0"
OUTPUT_DIR=""

usage() {
    cat <<EOF
Usage: $0 [OPTIONS]

Options:
  -c, --cellranger-dir DIR         Folder of CellRanger sample output directories
                                   (required when --start-from cellbender)
  -C, --container IMAGE            Singularity/Apptainer image for preprocessing and integration
  -b, --cellbender-container IMAGE Singularity/Apptainer image for CellBender
                                   (default: docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0)
  -o, --output-dir DIR             Root output directory
  -m, --mode MODE                  Execution mode: local or slurm (default: slurm)
  -s, --start-from STAGE           Start pipeline from this stage (default: cellbender)
                                     cellbender   - run all stages from scratch
                                     preprocessing - scan output-dir for existing CellBender
                                                    filtered.h5 files, skip CellBender
                                     integration  - scan output-dir for existing preprocessed
                                                    h5ad files, skip CellBender + preprocessing
  -F, --force                      Re-run a stage even when its output files already exist.
                                   Without this flag each stage is skipped if its output
                                   is already present.
  -h, --help                       Show this help
EOF
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -c|--cellranger-dir)       CELLRANGER_DIR="$2";       shift 2 ;;
        -C|--container)            CONTAINER="$2";             shift 2 ;;
        -b|--cellbender-container) CELLBENDER_CONTAINER="$2"; shift 2 ;;
        -o|--output-dir)           OUTPUT_DIR="$2";            shift 2 ;;
        -m|--mode)                 MODE="$2";                  shift 2 ;;
        -s|--start-from)           START_FROM="$2";            shift 2 ;;
        -F|--force)                FORCE=true;                 shift   ;;
        -h|--help) usage ;;
        *) echo "Unknown argument: $1"; usage ;;
    esac
done

[[ -z "$CONTAINER"  ]] && { echo "Error: --container is required";   usage; }
[[ -z "$OUTPUT_DIR" ]] && { echo "Error: --output-dir is required";  usage; }
[[ "$MODE" != "local" && "$MODE" != "slurm" ]] && {
    echo "Error: --mode must be 'local' or 'slurm'"; exit 1; }
[[ "$START_FROM" != "cellbender" && "$START_FROM" != "preprocessing" && "$START_FROM" != "integration" ]] && {
    echo "Error: --start-from must be 'cellbender', 'preprocessing', or 'integration'"; exit 1; }
[[ "$START_FROM" = "cellbender" && -z "$CELLRANGER_DIR" ]] && {
    echo "Error: --cellranger-dir is required when --start-from cellbender"; usage; }

mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR=$(realpath "$OUTPUT_DIR")
[[ -n "$CELLRANGER_DIR" ]] && CELLRANGER_DIR=$(realpath "$CELLRANGER_DIR")

# Build bind paths from whatever directories are in play
BINDS="${OUTPUT_DIR},${SCRIPT_DIR},${CLASSIFY_DIR}"
[[ -n "$CELLRANGER_DIR" ]] && BINDS="${CELLRANGER_DIR},${BINDS}"

echo "Mode:                 $MODE"
echo "Start from:           $START_FROM"
echo "Force overwrite:      $FORCE"
[[ -n "$CELLRANGER_DIR" ]] && echo "CellRanger dir:       $CELLRANGER_DIR"
echo "Output dir:           $OUTPUT_DIR"
echo "Container:            $CONTAINER"
[[ "$START_FROM" = "cellbender" ]] && echo "CellBender container: $CELLBENDER_CONTAINER"
echo ""

# ─── Discover samples ────────────────────────────────────────────────────────
# Build SAMPLES array based on which stage we're starting from.

declare -a SAMPLES

if [ "$START_FROM" = "cellbender" ]; then
    for sample_dir in "${CELLRANGER_DIR}"/D7*/; do
        SAMPLES+=("$(basename "$sample_dir")")
    done
    echo "Found ${#SAMPLES[@]} samples in CellRanger dir"

elif [ "$START_FROM" = "preprocessing" ]; then
    for cb_filtered in "${OUTPUT_DIR}"/*/cellbender/*_cellbender_filtered.h5; do
        # path: OUTPUT_DIR/SAMPLE/cellbender/SAMPLE_cellbender_filtered.h5
        SAMPLES+=("$(basename "$(dirname "$(dirname "$cb_filtered")")")")
    done
    echo "Found ${#SAMPLES[@]} CellBender outputs to preprocess"

elif [ "$START_FROM" = "integration" ]; then
    for pp_h5ad in "${OUTPUT_DIR}"/*/preprocessing/*.h5ad; do
        # path: OUTPUT_DIR/SAMPLE/preprocessing/SAMPLE.h5ad
        SAMPLES+=("$(basename "$(dirname "$(dirname "$pp_h5ad")")")")
    done
    echo "Found ${#SAMPLES[@]} preprocessed samples to integrate"
fi

if [ ${#SAMPLES[@]} -eq 0 ]; then
    echo "Error: no samples found for stage '$START_FROM'"
    exit 1
fi

# ─── Stage 1: CellBender ────────────────────────────────────────────────────

declare -A CB_JOBS

if [ "$START_FROM" = "cellbender" ]; then
    echo "=== Stage 1: CellBender ==="

    for sample in "${SAMPLES[@]}"; do
        input_h5="${CELLRANGER_DIR}/${sample}/outs/multi/count/raw_feature_bc_matrix.h5"
        cb_outdir="${OUTPUT_DIR}/${sample}/cellbender"
        cb_output="${cb_outdir}/${sample}_cellbender.h5"
        mkdir -p "$cb_outdir"

        if [ ! -f "$input_h5" ]; then
            echo "  WARNING: $input_h5 not found — skipping $sample"
            continue
        fi

        cb_filtered="${cb_outdir}/${sample}_cellbender_filtered.h5"
        if [ "$FORCE" = "false" ] && [ -f "$cb_filtered" ]; then
            echo "  $sample — CellBender output exists, skipping"
            continue
        fi

        echo "  $sample → $cb_output"
        if [ "$MODE" = "slurm" ]; then
            job_id=$(sbatch --parsable "${SCRIPT_DIR}/run_cellbender.sh" \
                "$input_h5" "$cb_output" --container "$CELLBENDER_CONTAINER")
            CB_JOBS[$sample]=$job_id
            echo "    Submitted CellBender job $job_id"
        else
            bash "${SCRIPT_DIR}/run_cellbender.sh" "$input_h5" "$cb_output" \
                --container "$CELLBENDER_CONTAINER"
        fi
    done
    echo ""
else
    echo "=== Stage 1: CellBender — skipped ==="
    echo ""
fi

# ─── Stage 2: Preprocessing ─────────────────────────────────────────────────

declare -A PP_JOBS

if [[ "$START_FROM" = "cellbender" || "$START_FROM" = "preprocessing" ]]; then
    echo "=== Stage 2: Preprocessing ==="

    for sample in "${SAMPLES[@]}"; do
        cb_filtered="${OUTPUT_DIR}/${sample}/cellbender/${sample}_cellbender_filtered.h5"
        pp_outdir="${OUTPUT_DIR}/${sample}/preprocessing"
        mkdir -p "$pp_outdir"

        if [ "$FORCE" = "false" ] && [ -f "${pp_outdir}/${sample}.h5ad" ]; then
            echo "  $sample — preprocessed h5ad exists, skipping"
            continue
        fi

        echo "  $sample → $pp_outdir"
        if [ "$MODE" = "slurm" ]; then
            dep_flag=""
            if [[ -v CB_JOBS[$sample] ]]; then
                dep_flag="--dependency=afterok:${CB_JOBS[$sample]}"
            fi
            WRAP_CMD="module load apptainer && apptainer exec -B ${BINDS} ${CONTAINER} python ${SCRIPT_DIR}/preprocessing.py -i ${cb_filtered} -o ${pp_outdir} -s ${sample}"
            job_id=$(sbatch --parsable $dep_flag \
                --job-name="pp_${sample}" \
                --partition=prod_short,prod_med,prod_long \
                --cpus-per-task=8 --mem=64G --time=02:00:00 \
                --wrap "$WRAP_CMD")
            PP_JOBS[$sample]=$job_id
            echo "    Submitted preprocessing job $job_id"
        else
            singularity exec -B "$BINDS" "$CONTAINER" \
                python "${SCRIPT_DIR}/preprocessing.py" \
                -i "$cb_filtered" -o "$pp_outdir" -s "$sample"
        fi
    done
    echo ""
else
    echo "=== Stage 2: Preprocessing — skipped ==="
    echo ""
fi

# ─── Stage 3: Integration per timepoint ─────────────────────────────────────

echo "=== Stage 3: Integration ==="

int_outdir="${OUTPUT_DIR}/integration"
mkdir -p "$int_outdir"

# Track integration job IDs per timepoint so Stage 4 can depend on them.
INT_JOB_D7_5=""
INT_JOB_D7_11=""

for timepoint in "D7_5" "D7_11"; do
    h5ads=()
    dep_jobs=()

    for sample in "${SAMPLES[@]}"; do
        [[ "$sample" == ${timepoint}* ]] || continue
        h5ads+=("${OUTPUT_DIR}/${sample}/preprocessing/${sample}.h5ad")
        if [[ -v PP_JOBS[$sample] ]]; then
            dep_jobs+=("${PP_JOBS[$sample]}")
        fi
    done

    if [ ${#h5ads[@]} -eq 0 ]; then
        echo "  No $timepoint samples found — skipping"
        continue
    fi

    int_output="${int_outdir}/${timepoint}_integrated.h5ad"
    int_qc="${int_outdir}/${timepoint}_qc"

    if [ "$FORCE" = "false" ] && [ -f "$int_output" ]; then
        echo "  $timepoint — integrated h5ad exists, skipping"
        continue
    fi

    echo "  $timepoint: integrating ${#h5ads[@]} samples → $int_output"

    if [ "$MODE" = "slurm" ]; then
        dep_flag=""
        if [ ${#dep_jobs[@]} -gt 0 ]; then
            dep_str=$(IFS=:; echo "${dep_jobs[*]}")
            dep_flag="--dependency=afterok:${dep_str}"
        fi
        H5AD_LIST="${h5ads[*]}"
        WRAP_CMD="module load apptainer && apptainer exec -B ${BINDS} ${CONTAINER} python ${SCRIPT_DIR}/integration.py -i ${H5AD_LIST} -o ${int_output} -q ${int_qc} -t ${timepoint}"
        job_id=$(sbatch --parsable $dep_flag \
            --job-name="int_${timepoint}" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=8 --mem=64G --time=02:00:00 \
            --wrap "$WRAP_CMD")
        echo "    Submitted integration job $job_id"
        case "$timepoint" in
            D7_5)  INT_JOB_D7_5="$job_id"  ;;
            D7_11) INT_JOB_D7_11="$job_id" ;;
        esac
    else
        singularity exec -B "$BINDS" "$CONTAINER" \
            python "${SCRIPT_DIR}/integration.py" \
            -i "${h5ads[@]}" \
            -o "$int_output" \
            -q "$int_qc" \
            -t "$timepoint"
    fi
done
echo ""

# ─── Stage 4: Apply reference embeddings ─────────────────────────────────────
# Optionally transfers UMAP coordinates and Leiden labels from the reference
# dataset CSVs (committed at preprocessing/reference_embeddings/) to the
# freshly-integrated objects.  Skipped silently if no CSV is present.

echo "=== Stage 4: Apply reference embeddings ==="

EMBED_JOB_D7_5=""
EMBED_JOB_D7_11=""

EMBED_DIR="${SCRIPT_DIR}/reference_embeddings"

for timepoint in "D7_5" "D7_11"; do
    csv="${EMBED_DIR}/${timepoint}_embeddings.csv"
    if [ ! -f "$csv" ]; then
        echo "  No reference CSV for $timepoint — skipping"
        continue
    fi

    int_input="${int_outdir}/${timepoint}_integrated.h5ad"
    embed_output="${int_outdir}/${timepoint}_integrated_reference_embeddings.h5ad"

    if [ "$FORCE" = "false" ] && [ -f "$embed_output" ]; then
        echo "  $timepoint — reference embeddings already applied, skipping"
        continue
    fi

    echo "  $timepoint → $embed_output"

    if [ "$MODE" = "slurm" ]; then
        dep_flag=""
        case "$timepoint" in
            D7_5)  [[ -n "$INT_JOB_D7_5"  ]] && dep_flag="--dependency=afterok:${INT_JOB_D7_5}"  ;;
            D7_11) [[ -n "$INT_JOB_D7_11" ]] && dep_flag="--dependency=afterok:${INT_JOB_D7_11}" ;;
        esac
        WRAP_CMD="module load apptainer && apptainer exec -B ${BINDS} ${CONTAINER} python ${SCRIPT_DIR}/apply_reference_embeddings.py -i ${int_input} -c ${csv} -o ${embed_output}"
        job_id=$(sbatch --parsable $dep_flag \
            --job-name="embed_${timepoint}" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=00:30:00 \
            --wrap "$WRAP_CMD")
        echo "    Submitted embedding job $job_id"
        case "$timepoint" in
            D7_5)  EMBED_JOB_D7_5="$job_id"  ;;
            D7_11) EMBED_JOB_D7_11="$job_id" ;;
        esac
    else
        singularity exec -B "$BINDS" "$CONTAINER" \
            python "${SCRIPT_DIR}/apply_reference_embeddings.py" \
            -i "$int_input" -c "$csv" -o "$embed_output"
    fi
done

echo ""

# ─── Stage 5: Cell classification ────────────────────────────────────────────
# Assigns cell types from reference barcode CSVs. D7+11 additionally assigns
# distal subtypes. Depends on Stage 4 (reference embeddings).

echo "=== Stage 5: Cell classification ==="

CLASSIFY_OUTDIR="${OUTPUT_DIR}/cell_classification"
mkdir -p "$CLASSIFY_OUTDIR"

CLASSIFY_JOB_D7_5=""
CLASSIFY_JOB_D7_11=""

for timepoint in "D7_5" "D7_11"; do
    embed_output="${int_outdir}/${timepoint}_integrated_reference_embeddings.h5ad"
    classify_script="${CLASSIFY_DIR}/classify_${timepoint}.py"
    classify_outdir="${CLASSIFY_OUTDIR}/${timepoint}"
    classified_h5ad="${classify_outdir}/${timepoint}_classified.h5ad"

    if [ ! -f "$classify_script" ]; then
        echo "  No classification script for $timepoint — skipping"
        continue
    fi

    # In local mode, skip if embed output is missing and we have nothing to depend on
    if [ "$MODE" = "local" ] && [ ! -f "$embed_output" ]; then
        echo "  $timepoint — reference embeddings output not found — skipping classification"
        continue
    fi

    if [ "$FORCE" = "false" ] && [ -f "$classified_h5ad" ]; then
        echo "  $timepoint — classified h5ad exists, skipping"
        continue
    fi

    mkdir -p "$classify_outdir"
    echo "  $timepoint → $classified_h5ad"

    # Cell type labels CSV (required for both timepoints)
    cell_types_csv="${SCRIPT_DIR}/reference_embeddings/${timepoint}_cell_types.csv"
    cell_types_arg=""
    if [ -f "$cell_types_csv" ]; then
        cell_types_arg="-t ${cell_types_csv}"
    else
        echo "  WARNING: cell type CSV not found at ${cell_types_csv}"
        echo "           Run extract_reference_embeddings.py to generate it."
        echo "           Proceeding without cell type assignment (all cells Unclassified)."
    fi

    # D7_11 also gets distal subtype labels
    distal_arg=""
    if [ "$timepoint" = "D7_11" ]; then
        distal_csv="${SCRIPT_DIR}/reference_embeddings/D7_11_distal_labels.csv"
        if [ -f "$distal_csv" ]; then
            distal_arg="-d ${distal_csv}"
        else
            echo "  WARNING: D7_11 distal labels CSV not found at ${distal_csv}"
            echo "           Run extract_reference_embeddings.py to generate it."
            echo "           Proceeding without distal label transfer."
        fi
    fi

    if [ "$MODE" = "slurm" ]; then
        dep_flag=""
        case "$timepoint" in
            D7_5)  [[ -n "$EMBED_JOB_D7_5"  ]] && dep_flag="--dependency=afterok:${EMBED_JOB_D7_5}"  ;;
            D7_11) [[ -n "$EMBED_JOB_D7_11" ]] && dep_flag="--dependency=afterok:${EMBED_JOB_D7_11}" ;;
        esac
        WRAP_CMD="module load apptainer && apptainer exec -B ${BINDS} ${CONTAINER} python ${classify_script} -i ${embed_output} -o ${classify_outdir} ${cell_types_arg} ${distal_arg}"
        job_id=$(sbatch --parsable $dep_flag \
            --job-name="classify_${timepoint}" \
            --partition=prod_short,prod_med,prod_long \
            --cpus-per-task=4 --mem=32G --time=01:00:00 \
            --wrap "$WRAP_CMD")
        echo "    Submitted classification job $job_id"
        case "$timepoint" in
            D7_5)  CLASSIFY_JOB_D7_5="$job_id"  ;;
            D7_11) CLASSIFY_JOB_D7_11="$job_id" ;;
        esac
    else
        singularity exec -B "$BINDS" "$CONTAINER" \
            python "${classify_script}" \
            -i "$embed_output" \
            -o "$classify_outdir" \
            ${cell_types_arg} \
            ${distal_arg}
    fi
done

if [ "$MODE" = "slurm" ]; then
    printf 'D7_5=%s\nD7_11=%s\n' "$CLASSIFY_JOB_D7_5" "$CLASSIFY_JOB_D7_11" \
        > "${OUTPUT_DIR}/.classify_job_ids"
fi

echo ""
echo "=== Pipeline complete ==="
