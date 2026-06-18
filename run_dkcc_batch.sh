#!/usr/bin/env bash

# ============================================================
# run_dkcc_batch.sh
#
# Run DKCC on a single file or recursively on a folder.
#
# Usage:
#
# Single file:
#   bash run_dkcc_batch.sh \
#       -i sample.h5ad \
#       -o h5ad
#
# Folder:
#   bash run_dkcc_batch.sh \
#       -i /path/to/folder \
#       -o rds
#
# Optional:
#   -r path/to/run_dkcc.R
#
# ============================================================

set -euo pipefail

OUTPUT_FORMAT="h5ad"
RSCRIPT_PATH="run_dkcc.R"
CELLBENDER_FLAG=""

usage() {
    echo ""
    echo "Usage:"
    echo "  bash run_dkcc_batch.sh -i <input_file_or_folder> [-o h5ad|rds] [-r run_dkcc.R] [-c]"    echo ""
    exit 1
}


while getopts "i:o:r:c" opt; do
    case ${opt} in
        i )
            INPUT_PATH="$OPTARG"
            ;;
        o )
            OUTPUT_FORMAT="$OPTARG"
            ;;
        r )
            RSCRIPT_PATH="$OPTARG"
            ;; 
        c )
            CELLBENDER_FLAG="--cellbender"
            ;;

        * )
            usage
            ;;
    esac
done

if [[ -z "${INPUT_PATH:-}" ]]; then
    usage
fi

SUPPORTED_EXTENSIONS=(
    "*.h5ad"
    "*.h5"
    "*.h5seurat"
    "*.rds"
    "*.Rds"
    "*.RData"
    "*.rdata"
)

process_file() {

    local infile="$1"

    local dir
    dir=$(dirname "$infile")

    local base
    base=$(basename "$infile")

    local stem

    case "$base" in
        *.h5ad)
            stem="${base%.h5ad}"
            ;;
        *.h5seurat)
            stem="${base%.h5seurat}"
            ;;
        *.RData)
            stem="${base%.RData}"
            ;;
        *.rdata)
            stem="${base%.rdata}"
            ;;
        *)
            stem="${base%.*}"
            ;;
    esac

    local outfile="${dir}/${stem}_DKCC.${OUTPUT_FORMAT}"

    echo "----------------------------------------"
    echo "Processing:"
    echo "  Input : $infile"
    echo "  Output: $outfile"
    echo "----------------------------------------"

    Rscript "$RSCRIPT_PATH" \
        --input "$infile" \
        --output "$outfile" \
        --format "$OUTPUT_FORMAT" \
        $CELLBENDER_FLAG
}

# ------------------------------------------------------------
# Single file
# ------------------------------------------------------------

if [[ -f "$INPUT_PATH" ]]; then

    process_file "$INPUT_PATH"

# ------------------------------------------------------------
# Folder
# ------------------------------------------------------------

elif [[ -d "$INPUT_PATH" ]]; then

    for pattern in "${SUPPORTED_EXTENSIONS[@]}"; do

        find "$INPUT_PATH" -type f -name "$pattern" | while read -r file; do
            process_file "$file"
        done

    done

else

    echo "ERROR: Input path does not exist"
    exit 1

fi

echo ""
echo "All processing complete."
