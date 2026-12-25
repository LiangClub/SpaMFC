#!/bin/bash
# SpaMFC Gene Correlation Analysis Example (CLI)
#
# Demonstrates gene correlation analysis on spatial transcriptomics data.
# By default this script runs on the bundled demo dataset
# (examples/adata_downsample.h5ad); the gene lists below all exist in that dataset.
#
# Usage:
#   bash examples/run_corr.sh
#   INPUT_FILE=/path/to/data.h5ad bash examples/run_corr.sh

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "${SCRIPT_DIR}")"

# Configuration (override via environment variables)
INPUT_FILE="${INPUT_FILE:-${REPO_ROOT}/examples/adata_downsample.h5ad}"
OUTPUT_DIR="${OUTPUT_DIR:-${REPO_ROOT}/results/correlation}"

# Target genes (markers of interest)
TARGET_GENES="${TARGET_GENES:-COL1A1,DCN,FAP,THY1,PDGFRB}"

# DE genes (differentially expressed genes)
DE_GENES="${DE_GENES:-POSTN,SPP1,IL6,CCL2,TNF}"

mkdir -p "${OUTPUT_DIR}"

echo "=========================================="
echo "SpaMFC CLI Example: Gene Correlation Analysis"
echo "=========================================="
echo "Input: ${INPUT_FILE}"
echo "Output: ${OUTPUT_DIR}"
echo ""

if [ ! -f "${INPUT_FILE}" ]; then
    echo "Error: Input file not found: ${INPUT_FILE}"
    echo "Set INPUT_FILE=/path/to/your.h5ad or use the bundled examples/adata_downsample.h5ad"
    exit 1
fi

echo "Step 1: Running Spearman correlation analysis..."

SpaMFC corr \
    --input "${INPUT_FILE}" \
    --target-genes "${TARGET_GENES}" \
    --de-genes "${DE_GENES}" \
    --method spearman \
    --p-adjust fdr_bh \
    --threshold-p 0.05 \
    --min-corr 0.1 \
    --output "${OUTPUT_DIR}"

echo ""
echo "Step 2: Running Pearson correlation analysis..."

SpaMFC corr \
    --input "${INPUT_FILE}" \
    --target-genes "${TARGET_GENES}" \
    --de-genes "${DE_GENES}" \
    --method pearson \
    --p-adjust fdr_bh \
    --threshold-p 0.05 \
    --min-corr 0.1 \
    --output "${OUTPUT_DIR}/pearson"

echo ""
echo "=========================================="
echo "Gene correlation analysis completed!"
echo "Results saved to: ${OUTPUT_DIR}"
echo "=========================================="
