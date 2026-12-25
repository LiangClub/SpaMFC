#!/bin/bash
# SpaMFC Multi-Cell Type Analysis Example (CLI)
#
# Demonstrates how to analyze several cell types in one run.
# By default this script runs on the bundled demo dataset
# (examples/adata_downsample.h5ad).
#
# Usage:
#   bash examples/run_multi.sh
#   INPUT_FILE=/path/to/data.h5ad CELLTYPE_COL=my_celltype CELLTYPES="Tumor Cells,CAF,B Cells" bash examples/run_multi.sh

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "${SCRIPT_DIR}")"

# Configuration (override via environment variables)
INPUT_FILE="${INPUT_FILE:-${REPO_ROOT}/examples/adata_downsample.h5ad}"
CELLTYPE_COL="${CELLTYPE_COL:-anno_cell2location}"
SAMPLE_COL="${SAMPLE_COL:-orig.ident}"
OUTPUT_DIR="${OUTPUT_DIR:-${REPO_ROOT}/results/multi}"
NMF_RUNS="${NMF_RUNS:-5}"

# Cell types to analyze (comma-separated)
CELLTYPES="${CELLTYPES:-Tumor Cells,CAF,B Cells}"

mkdir -p "${OUTPUT_DIR}"

echo "=========================================="
echo "SpaMFC CLI Example: Multi-Cell Type Analysis"
echo "=========================================="
echo "Input: ${INPUT_FILE}"
echo "Output: ${OUTPUT_DIR}"
echo ""

if [ ! -f "${INPUT_FILE}" ]; then
    echo "Error: Input file not found: ${INPUT_FILE}"
    echo "Set INPUT_FILE=/path/to/your.h5ad or use the bundled examples/adata_downsample.h5ad"
    exit 1
fi

# Enrichment needs the optional gseapy dependency; disable it automatically when missing
ENRICH_FLAG="--enable-enrichment"
if ! python -c "import gseapy" >/dev/null 2>&1; then
    ENRICH_FLAG="--disable-enrichment"
    echo "Note: gseapy not installed - enrichment analysis disabled (pip install -e \".[enrichment]\")."
fi

echo "Step 1: Checking data..."
SpaMFC info \
    --input "${INPUT_FILE}" \
    --celltype-col "${CELLTYPE_COL}" \
    --sample-col "${SAMPLE_COL}"

echo ""
echo "Step 2: Running multi-cell type analysis..."

SpaMFC run-multi \
    --input "${INPUT_FILE}" \
    --celltype-col "${CELLTYPE_COL}" \
    --sample-col "${SAMPLE_COL}" \
    --celltypes "${CELLTYPES}" \
    --features spatial,expression \
    --fusion-method adaptive \
    --output "${OUTPUT_DIR}" \
    --n-clusters 4 \
    --nmf-components 4 \
    --nmf-runs "${NMF_RUNS}" \
    "${ENRICH_FLAG}" \
    --enable-unification \
    --save-plots

echo ""
echo "=========================================="
echo "Multi-cell type analysis completed!"
echo "Results saved to: ${OUTPUT_DIR}"
echo "=========================================="
