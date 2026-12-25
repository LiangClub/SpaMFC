"""
Example: Malignant (Tumor) Cell Subtype Analysis (Python API)

Demonstrates how to analyze malignant cell subtypes using all available
features (spatial + CNV + expression).

By default this example runs on the bundled demo dataset
(examples/adata_downsample.h5ad, cell type "Tumor Cells").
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
CONFIG_PATH = REPO_ROOT / "configs" / "malignant_config.yaml"
CELLTYPE = "Tumor Cells"
OUTPUT_PATH = REPO_ROOT / "results" / "malignant" / "malignant_subtype_annotated.h5ad"

TUMOR_MARKERS = [
    "EPCAM", "KRT8", "KRT18", "KRT19",
    "MUC1", "CEACAM5", "VIL1"
]


def main():
    print("=" * 60)
    print("SpaMFC Example: Malignant Cell Subtype Analysis")
    print("=" * 60)

    adata = sc.read_h5ad(str(DATA_PATH))
    print(f"Loaded data: {adata.shape[0]} cells, {adata.shape[1]} genes")

    pipeline = SpaMFCPipeline(str(CONFIG_PATH))
    pipeline.set_feature_usage(
        use_spatial=True,
        use_cnv=True,
        use_expression=True,
        use_niche=False
    )
    pipeline.config.nmf_config.n_runs = 5
    pipeline.config.clustering_config.n_clusters = 4
    pipeline.print_config()

    adata = pipeline.run(adata, CELLTYPE, markers=TUMOR_MARKERS)

    subtype_col = f"{CELLTYPE}_subtype"
    unified_col = f"{CELLTYPE}_subtype_unified"

    print("\nSubtype distribution:")
    print(adata.obs[subtype_col].value_counts())

    if unified_col in adata.obs:
        print("\nUnified subtype distribution:")
        print(adata.obs[unified_col].value_counts())

    results = pipeline.get_results(CELLTYPE)
    print("\nMarker genes for each subtype:")
    for subtype, markers in results.get("markers", {}).items():
        print(f"  {subtype}: {markers[:5]}")

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(str(OUTPUT_PATH))
    print(f"\nResults saved to {OUTPUT_PATH}")
    print("=" * 60)


if __name__ == "__main__":
    main()
