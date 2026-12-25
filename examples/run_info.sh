#!/bin/bash
# SpaMFC Data Info Example (CLI)
#
# Shows the basic information of an h5ad file (shape, cell types, samples,
# available obsm keys) before running an analysis.
#
# Usage:
#   bash examples/run_info.sh [INPUT_FILE] [CELLTYPE_COL] [SAMPLE_COL]

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "${SCRIPT_DIR}")"

# Configuration (defaults to the bundled demo dataset)
INPUT_FILE="${1:-${INPUT_FILE:-${REPO_ROOT}/examples/adata_downsample.h5ad}}"
CELLTYPE_COL="${2:-${CELLTYPE_COL:-anno_cell2location}}"
SAMPLE_COL="${3:-${SAMPLE_COL:-orig.ident}}"

echo "=========================================="
echo "SpaMFC CLI Example: Data Information"
echo "=========================================="
echo "Input: ${INPUT_FILE}"
echo "Cell Type Column: ${CELLTYPE_COL}"
echo "Sample Column: ${SAMPLE_COL}"
echo ""

if [ ! -f "${INPUT_FILE}" ]; then
    echo "Error: Input file not found: ${INPUT_FILE}"
    echo "Usage: bash examples/run_info.sh [INPUT_FILE] [CELLTYPE_COL] [SAMPLE_COL]"
    exit 1
fi

SpaMFC info \
    --input "${INPUT_FILE}" \
    --celltype-col "${CELLTYPE_COL}" \
    --sample-col "${SAMPLE_COL}"

echo ""
echo "=========================================="
echo "Note: Use the cell types shown above for analysis."
echo "=========================================="
