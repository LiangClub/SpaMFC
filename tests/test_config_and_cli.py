# -*- coding: utf-8 -*-
"""Configuration, template and CLI contract tests for SpaMFC."""
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
PKG_DIR = REPO_ROOT / "SpaMFC"
TEMPLATES_DIR = PKG_DIR / "templates"


def _parse(argv):
    from SpaMFC.cli import create_parser

    return create_parser().parse_args(argv)


class TestConfigTemplates:
    def test_all_templates_are_packaged(self):
        expected = {
            "default_config.yaml",
            "malignant_config.yaml",
            "cafs_config.yaml",
            "immune_config.yaml",
        }
        assert expected.issubset({p.name for p in TEMPLATES_DIR.glob("*.yaml")})

    def test_configs_dir_matches_packaged_templates(self):
        for name in ("default_config.yaml", "malignant_config.yaml", "cafs_config.yaml", "immune_config.yaml"):
            assert (REPO_ROOT / "configs" / name).read_text(encoding="utf-8") == (
                TEMPLATES_DIR / name
            ).read_text(encoding="utf-8"), name

    @pytest.mark.parametrize("name", ["default_config.yaml", "cafs_config.yaml", "malignant_config.yaml", "immune_config.yaml"])
    def test_templates_load(self, name, tmp_path):
        from SpaMFC.config import ConfigManager

        cm = ConfigManager(str(TEMPLATES_DIR / name))
        cm.config.output_dir = str(tmp_path / "out")
        assert cm.validate_config() is True
        assert len(cm.get_active_features()) >= 1

    def test_default_template_uses_bundled_example_data(self):
        from SpaMFC.config import ConfigManager

        cm = ConfigManager(str(TEMPLATES_DIR / "default_config.yaml"))
        assert cm.config.input_path.endswith("examples/adata_downsample.h5ad")
        assert cm.config.sample_col == "orig.ident"
        assert cm.config.celltype_col == "anno_cell2location"
        assert cm.config.marker_config.enable is True
        assert cm.config.enrichment_config.enable is True
        assert cm.config.use_spatial and cm.config.use_expression

    def test_enable_flags_roundtrip_yaml(self, tmp_path):
        from SpaMFC.config import ConfigManager

        cm = ConfigManager()
        cm.config.marker_config.enable = False
        cm.config.enrichment_config.enable = False
        out = tmp_path / "custom.yaml"
        cm.save_to_yaml(str(out))

        cm2 = ConfigManager(str(out))
        assert cm2.config.marker_config.enable is False
        assert cm2.config.enrichment_config.enable is False

    def test_validate_skips_marker_checks_when_disabled(self, tmp_path):
        from SpaMFC.config import ConfigManager

        cm = ConfigManager()
        cm.config.output_dir = str(tmp_path / "out")
        cm.config.marker_config.enable = False
        cm.config.marker_config.top_n = 0  # invalid only when marker analysis is enabled
        assert cm.validate_config() is True

        cm.config.marker_config.enable = True
        with pytest.raises(ValueError):
            cm.validate_config()


class TestCliParser:
    def test_version_flag(self):
        proc = subprocess.run(
            [sys.executable, "-m", "SpaMFC", "--version"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            timeout=120,
        )
        assert proc.returncode == 0, proc.stderr
        assert "SpaMFC v1.0.0" in (proc.stdout + proc.stderr)

    def test_run_disable_flags(self):
        args = _parse([
            "run", "--input", "x.h5ad", "--celltype", "CAF",
            "--celltype-col", "anno_cell2location", "--sample-col", "orig.ident",
            "--features", "spatial,expression",
            "--disable-marker-analysis", "--disable-enrichment",
            "--disable-unification", "--no-plots",
            "--output", "out",
        ])
        assert args.disable_marker_analysis is True
        assert args.disable_enrichment is True
        assert args.disable_unification is True
        assert args.no_plots is True

    def test_run_multi_accepts_analysis_and_annotation_args(self):
        args = _parse([
            "run-multi", "--input", "x.h5ad", "--celltypes", "CAF,B Cells",
            "--celltype-col", "anno_cell2location", "--sample-col", "orig.ident",
            "--features", "spatial,expression",
            "--n-clusters", "3", "--nmf-components", "3", "--nmf-runs", "2",
            "--disable-marker-analysis", "--disable-enrichment", "--no-plots",
            "--n-jobs", "2", "--output", "out",
        ])
        assert args.n_clusters == 3
        assert args.nmf_components == 3
        assert args.nmf_runs == 2
        assert args.disable_marker_analysis is True
        assert args.disable_enrichment is True
        assert args.no_plots is True
        assert args.n_jobs == 2


class TestFeatureHelpers:
    def test_parse_features(self):
        from SpaMFC.cli import parse_features

        assert parse_features("spatial,expression") == {
            "use_spatial": True, "use_cnv": False, "use_expression": True, "use_niche": False,
        }
        assert parse_features("cnv,expression") == {
            "use_spatial": False, "use_cnv": True, "use_expression": True, "use_niche": False,
        }
        # unknown features fall back to spatial
        assert parse_features("not-a-feature")["use_spatial"] is True

    def test_parse_weights_normalises(self):
        from SpaMFC.cli import parse_weights

        w = parse_weights("1,1", "spatial,expression")
        assert w["spatial"] == pytest.approx(0.5)
        assert w["expression"] == pytest.approx(0.5)
        with pytest.raises(ValueError):
            parse_weights("-1,2", "spatial,expression")


class TestRunMultiWiring:
    def test_run_multi_applies_features_and_flags(self, tmp_path, monkeypatch):
        """Regression test: run-multi must honour --features and analysis/annotation flags."""
        import anndata as ad
        import numpy as np

        import SpaMFC.pipeline as pipeline_mod
        from SpaMFC.config import SpaMFCConfig

        captured = []

        class FakePipeline:
            def __init__(self, config_path=None):
                self.config = SpaMFCConfig()
                self.config.output_dir = str(tmp_path)
                self.config.marker_config.enable = True
                self.config.enrichment_config.enable = True
                self.config.visualization_config.save_plots = True
                captured.append(self)

            def set_feature_usage(self, **kwargs):
                for key, value in kwargs.items():
                    setattr(self.config, key, value)
                    sub_cfg = getattr(self.config, key.replace("use_", "") + "_config", None)
                    if sub_cfg is not None:
                        sub_cfg.use = value

            def run_multi_celltypes(self, adata, celltypes):
                self.celltypes = list(celltypes)
                import os
                os.makedirs(self.config.output_dir, exist_ok=True)
                return adata

        monkeypatch.setattr(pipeline_mod, "SpaMFCPipeline", FakePipeline)

        adata = ad.AnnData(
            X=np.ones((20, 5), dtype="float32"),
            obs={"anno_cell2location": ["CAF"] * 10 + ["B Cells"] * 10},
        )
        h5ad = tmp_path / "toy.h5ad"
        adata.write_h5ad(h5ad)

        from SpaMFC.cli import run_multi_command

        args = _parse([
            "run-multi", "--input", str(h5ad), "--celltypes", "CAF,B Cells",
            "--celltype-col", "anno_cell2location", "--sample-col", "orig.ident",
            "--features", "spatial,expression",
            "--n-clusters", "2", "--nmf-components", "2", "--nmf-runs", "1",
            "--disable-marker-analysis", "--disable-enrichment", "--disable-unification",
            "--no-plots", "--n-jobs", "2", "--output", str(tmp_path / "out"),
        ])
        run_multi_command(args)

        assert len(captured) == 1
        cfg = captured[0].config
        assert cfg.use_spatial is True
        assert cfg.use_expression is True
        assert cfg.use_cnv is False
        assert cfg.use_niche is False
        assert cfg.marker_config.enable is False
        assert cfg.enrichment_config.enable is False
        assert cfg.unification_config.enable is False
        assert cfg.visualization_config.save_plots is False
        assert cfg.runtime_config.n_jobs == 2
        assert cfg.clustering_config.n_clusters == 2
        assert cfg.nmf_config.n_components == 2
        assert captured[0].celltypes == ["CAF", "B Cells"]
        assert (tmp_path / "out" / "all_celltypes_subtype_annotated.h5ad").exists()
