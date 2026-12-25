#!/bin/bash
# SpaMFC CNV Inference Analysis Example (CLI)
#
# Demonstrates CNV inference for malignant cell analysis.
#
# Requirements:
#   1. infercnvpy (optional dependency): pip install -e ".[cnv]"
#   2. Gene annotation file (TSV: gene_symbol, chromosome, start, end) or GTF.
#      The bundled examples/hg38_gencode_v27.txt provides human gene coordinates.
#
# Usage:
#   bash examples/run_cnv.sh
#   INPUT_FILE=/path/to/data.h5ad GTF_FILE=/path/to/genes.gtf bash examples/run_cnv.sh

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "${SCRIPT_DIR}")"

# Configuration (override via environment variables)
INPUT_FILE="${INPUT_FILE:-${REPO_ROOT}/examples/adata_downsample.h5ad}"
GTF_FILE="${GTF_FILE:-${REPO_ROOT}/examples/hg38_gencode_v27.txt}"
CELLTYPE_COL="${CELLTYPE_COL:-anno_cell2location}"
SAMPLE_COL="${SAMPLE_COL:-orig.ident}"
REFERENCE_CAT="${REFERENCE_CAT:-Neuron-like cells,B Cells,Endothelial Cells}"
OUTPUT_DIR="${OUTPUT_DIR:-${REPO_ROOT}/results/cnv}"

mkdir -p "${OUTPUT_DIR}"

echo "=========================================="
echo "SpaMFC CLI Example: CNV Inference Analysis"
echo "=========================================="
echo "Input: ${INPUT_FILE}"
echo "GTF: ${GTF_FILE}"
echo "Output: ${OUTPUT_DIR}"
echo ""

if [ ! -f "${INPUT_FILE}" ]; then
    echo "Error: Input file not found: ${INPUT_FILE}"
    echo "Set INPUT_FILE=/path/to/your.h5ad or use the bundled examples/adata_downsample.h5ad"
    exit 1
fi

if [ ! -f "${GTF_FILE}" ]; then
    echo "Error: Gene annotation file not found: ${GTF_FILE}"
    echo "Set GTF_FILE=/path/to/genes.gtf (columns: gene_symbol, chromosome, start, end)"
    exit 1
fi

echo "Step 1: Checking data..."
SpaMFC info \
    --input "${INPUT_FILE}" \
    --celltype-col "${CELLTYPE_COL}" \
    --sample-col "${SAMPLE_COL}"

echo ""
echo "Step 2: Running CNV inference analysis..."

SpaMFC cnv \
    --input "${INPUT_FILE}" \
    --gtf "${GTF_FILE}" \
    --reference-key "${CELLTYPE_COL}" \
    --reference-cat "${REFERENCE_CAT}" \
    --method infercnv \
    --output "${OUTPUT_DIR}" \
    --window-size 100 \
    --step-size 10 \
    --resolution 0.5 \
    --n-pcs 30 \
    --plot-heatmap \
    --plot-umap

echo ""
echo "=========================================="
echo "CNV inference analysis completed!"
echo "Results saved to: ${OUTPUT_DIR}"
echo "=========================================="
