"""
SpaMFC: Spatial Multi-Feature Clustering for Spatial Transcriptomics Subtype Analysis

A modular pipeline for spatial transcriptomics subtype identification with:
- Flexible feature selection (spatial, CNV, expression, niche)
- Multi-modal feature fusion with adaptive weighting
- NMF consensus clustering
- Subtype annotation (marker genes, functional enrichment, niche analysis)
- Cross-sample subtype unification
- Complete command line interface
- Gene correlation analysis (Pearson, Spearman, Kendall)
- CNV inference and visualization (inferCNVpy)
"""



# Lazy public API: importing SpaMFC (or a single submodule) no longer loads
# scanpy/umap/tensorflow/torch/JAX at module import time (~15s cold start).
_LAZY_EXPORTS = {
    "ConfigManager": ".config",
    "SpaMFCConfig": ".config",
    "FeatureConfig": ".config",
    "CorrelationConfig": ".config",
    "CNVInferenceConfig": ".config",
    "SpaMFCPipeline": ".pipeline",
    "create_parser": ".cli",
    "cli_main": ".cli:main",
    "GeneCorrelationAnalyzer": ".correlation",
    "gene_correlation": ".correlation",
    "CorrelationVisualizer": ".correlation",
    "plot_correlation": ".correlation",
    "plot_correlation_heatmap": ".correlation",
    "load_matrices_from_npz": ".correlation",
    "load_matrices_from_csv_gz": ".correlation",
    "CNVInferencer": ".cnv_inference",
    "run_cnv_inference": ".cnv_inference",
    "add_genomic_positions": ".cnv_inference",
    "add_gene_location": ".cnv_inference",
    "load_gtf_file": ".cnv_inference",
    "validate_genomic_positions": ".cnv_inference",
    "get_chromosome_order": ".cnv_inference",
    "filter_genes_by_chromosome": ".cnv_inference",
    "compute_cnv_score": ".cnv_inference",
    "get_cnv_summary": ".cnv_inference",
    "compute_cnv_correlation": ".cnv_inference",
    "classify_cells_by_cnv": ".cnv_inference",
    "get_chromosome_cnv_stats": ".cnv_inference",
    "CNVVisualizer": ".visualization",
    "plot_chromosome_heatmap": ".visualization",
    "plot_cnv_umap": ".visualization",
    "plot_cnv_scores": ".visualization",
}


def __getattr__(name):
    module = _LAZY_EXPORTS.get(name)
    if module is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    from importlib import import_module
    if ":" in module:
        modname, attr = module.split(":", 1)
        value = getattr(import_module(modname, __name__), attr)
    else:
        value = getattr(import_module(module, __name__), name)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(__all__))


__version__ = "1.0.0"
__author__ = "SpaMFC Team"

__all__ = [
    "SpaMFCPipeline",
    "ConfigManager",
    "SpaMFCConfig",
    "FeatureConfig",
    "CorrelationConfig",
    "CNVInferenceConfig",
    "create_parser",
    "cli_main",
    "GeneCorrelationAnalyzer",
    "gene_correlation",
    "CorrelationVisualizer",
    "plot_correlation",
    "plot_correlation_heatmap",
    "load_matrices_from_npz",
    "load_matrices_from_csv_gz",
    "CNVInferencer",
    "run_cnv_inference",
    "add_genomic_positions",
    "add_gene_location",
    "load_gtf_file",
    "validate_genomic_positions",
    "get_chromosome_order",
    "filter_genes_by_chromosome",
    "compute_cnv_score",
    "get_cnv_summary",
    "compute_cnv_correlation",
    "classify_cells_by_cnv",
    "get_chromosome_cnv_stats",
    "CNVVisualizer",
    "plot_chromosome_heatmap",
    "plot_cnv_umap",
    "plot_cnv_scores",
]