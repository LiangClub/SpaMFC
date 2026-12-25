"""
Example: Multi-Cell Type Analysis (Python API)

Demonstrates how to analyze several cell types in one run.

By default this example runs on the bundled demo dataset
(examples/adata_downsample.h5ad).
"""

import sys
from pathlib import Path

import scanpy as sc

REPO_ROOT = Path(__file__).resolve().parent.parent
# Allow running directly from a fresh clone without `pip install -e .`
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from SpaMFC import SpaMFCPipeline  # noqa: E402
DATA_PATH = REPO_ROOT / "examples" / "adata_downsample.h5ad"
CONFIG_PATH = REPO_ROOT / "configs" / "default_config.yaml"
CELLTYPES = ["Tumor Cells", "CAF", "B Cells", "Neuron-like cells"]
OUTPUT_PATH = REPO_ROOT / "results" / "all_celltypes_subtype_annotated.h5ad"


def main():
    print("=" * 60)
    print("SpaMFC Example: Multi-Cell Type Analysis")
    print("=" * 60)

    adata = sc.read_h5ad(str(DATA_PATH))
    print(f"Loaded data: {adata.shape[0]} cells, {adata.shape[1]} genes")

    pipeline = SpaMFCPipeline(str(CONFIG_PATH))
    pipeline.set_feature_usage(
        use_spatial=True,
        use_cnv=False,
        use_expression=True,
        use_niche=False
    )
    pipeline.config.nmf_config.n_runs = 5
    pipeline.config.clustering_config.n_clusters = 4

    tumor_markers = {
        "Tumor Cells": ["EPCAM", "KRT8", "KRT18", "KRT19"]
    }

    adata = pipeline.run_multi_celltypes(adata, CELLTYPES, tumor_markers)

    print("\n" + "=" * 60)
    print("Subtype Summary for All Cell Types")
    print("=" * 60)

    for celltype in CELLTYPES:
        subtype_col = f"{celltype}_subtype"
        if subtype_col in adata.obs:
            print(f"\n{celltype}:")
            print(adata.obs[subtype_col].value_counts())

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(str(OUTPUT_PATH))
    pipeline.save_results(str(REPO_ROOT / "results" / "summary"))
    print(f"\nAll results saved to {REPO_ROOT / 'results'}")
    print("=" * 60)


if __name__ == "__main__":
    main()
