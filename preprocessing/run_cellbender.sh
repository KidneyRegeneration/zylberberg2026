#!/bin/bash
#SBATCH --job-name=cellbender
#SBATCH --partition=GPU,GPU_SHORT
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --gpus=1

# CellBender single-file processing script
# Usage (local):  ./run_cellbender.sh <input_h5> <output_h5> [additional_cellbender_args...]
# Usage (slurm):  sbatch run_cellbender.sh <input_h5> <output_h5> [additional_cellbender_args...]

usage() {
    echo "Usage: $0 <input_h5> <output_h5> [additional_cellbender_args...]"
    echo ""
    echo "Arguments:"
    echo "  input_h5         Path to input raw_feature_bc_matrix.h5 file"
    echo "  output_h5        Path for the output .h5 file"
    echo "  additional_args  Optional additional arguments to pass to cellbender"
    echo ""
    echo "Example (local):  $0 raw_feature_bc_matrix.h5 output.h5 --expected-cells 5000"
    echo "Example (slurm):  sbatch $0 raw_feature_bc_matrix.h5 output.h5 --expected-cells 5000"
    exit 1
}

if [ $# -lt 2 ]; then
    echo "Error: Missing required arguments"
    usage
fi
INPUT_FILE="$1"
OUTPUT_FILE="$2"
shift 2

# Parse --container argument, pass everything else to cellbender
CONTAINER="docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.0"
ADDITIONAL_ARGS=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --container)
            CONTAINER="$2"
            shift 2
            ;;
        *)
            ADDITIONAL_ARGS="$ADDITIONAL_ARGS $1"
            shift
            ;;
    esac
done

# Resolve the output directory for Singularity bind mount
OUTPUT_DIR=$(dirname "$(realpath "$OUTPUT_FILE")")
INPUT_DIR=$(dirname "$(realpath "$INPUT_FILE")")

if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: Input file '$INPUT_FILE' not found"
    exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

echo "Running CellBender..."
echo "  Input:      $INPUT_FILE"
echo "  Output:     $OUTPUT_FILE"
echo "  Extra args: $ADDITIONAL_ARGS"
echo "----------------------------------------"

# Detect whether we are inside a SLURM job
if [ -n "$SLURM_JOB_ID" ]; then
    echo "  Mode: SLURM (job $SLURM_JOB_ID)"
    echo "  Loading Apptainer module..."
    module load apptainer

    # Build bind mounts: always include /group/kidn3, plus input/output dirs
    # if they fall outside that tree
    BINDS="/group/kidn3"
    if [[ "$INPUT_DIR" != /group/kidn3* ]]; then
        BINDS="$BINDS,$INPUT_DIR"
    fi
    if [[ "$OUTPUT_DIR" != /group/kidn3* ]]; then
        BINDS="$BINDS,$OUTPUT_DIR"
    fi

    echo "  Singularity binds: $BINDS"
    echo "----------------------------------------"
    echo "  Container:  $CONTAINER"
    if apptainer run \
        -B "$BINDS" \
        --nv \
        "$CONTAINER" \
        cellbender remove-background \
            --input "$INPUT_FILE" \
            --output "$OUTPUT_FILE" \
            --cuda \
            $ADDITIONAL_ARGS; then
        echo "SUCCESS: CellBender completed. Output written to $OUTPUT_FILE"
    else
        echo "ERROR: CellBender failed."
        exit 1
    fi

else
    echo "  Mode: local (singularity)"
    echo "  Container:  $CONTAINER"

    if singularity run \
        -B "$BINDS" \
        --nv \
        "$CONTAINER" \
        cellbender remove-background \
            --input "$INPUT_FILE" \
            --output "$OUTPUT_FILE" \
            --cuda \
            $ADDITIONAL_ARGS; then
        echo "SUCCESS: CellBender completed. Output written to $OUTPUT_FILE"
    else
        echo "ERROR: CellBender failed."
        exit 1
    fi
fi