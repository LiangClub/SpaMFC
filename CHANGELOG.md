# Changelog

All notable changes to SpaMFC are documented here.

## [1.0.0] - 2026-12-25

### Added
- Exact two-sided Student-t p-values (regularized incomplete beta, Numba-compiled) replacing the piecewise linear/exponential approximation.
- Global multiple-testing FDR correction (BH / Holm / Bonferroni) instead of per-chunk correction.
- 52-case regression test suite (`tests/test_correlation_accuracy.py`) verifying Pearson/Spearman r, p-values, BH/Bonferroni, and spatial features against SciPy/statsmodels.
- Standard `docs/` and `docker/` layout, `tests/` suite, and pinned version 1.0.0.

### Added (open-source readiness)
- CI workflow (`.github/workflows/ci.yml`, Python 3.10–3.12 + package build), release workflow, issue/PR templates.
- `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md`, `CITATION.cff`, `.editorconfig`, `.gitattributes`.
- `pyproject.toml` (build-system + pytest/ruff/black config) and `MANIFEST.in` (sdist excludes the 93 MB demo dataset).
- Packaged YAML config templates (`SpaMFC/templates/`) so `SpaMFC config --template ...` works after `pip install`.
- `python -m SpaMFC` entry point (`SpaMFC/__main__.py`).
- Documentation: `docs/DOCKER.md`, `docs/CORRELATION.md`; README quickstart now uses the bundled example dataset.
- Tests for config templates, CLI flags and `run-multi` feature/flag wiring (`tests/test_config_and_cli.py`).

### Fixed
- `--disable-marker-analysis` and `--disable-enrichment` were parsed but ignored; they now skip marker analysis and enrichment.
- `run-multi` now honours `--features`, analysis/annotation/visualization flags and `--n-jobs` (previously ignored).
- `SpaMFC --version` reports the real package version instead of a hardcoded `v2.2.0`.
- `max_memory_mb` is now enforced by capping batch sizes; `stats["max_memory_mb"]` stores the configured budget and `stats["peak_memory_mb"]` the observed peak.
- Numba kernels no longer use `fastmath` (which broke NaN handling) and `pearson_numba_ultra` filters NaN pairs; `n_workers` now sets Numba thread count (restored afterwards).
- Shared-memory names use a per-process/per-instance prefix; temp cache directory is created lazily.
- Dockerfiles: create `/app` before `chown`; `environment.yml` no longer installs `scNiche` from git before torch/dgl.
- `setup.py`: real author/URL metadata, `long_description`, project URLs, `templates/*.yaml` package data, `test`/`dev` extras.
- README: quoted extras, corrected install commands, Docker instructions, accurate statistical description.

### Changed
- Lazy package imports in `SpaMFC/__init__.py`: `import SpaMFC` now takes ~2 ms instead of 16–18 s.
- Removed nested Numba `prange`/`parallel=True` inner loops; batch-level parallelism retained.
- Vectorized significant-pair extraction, CSV output, heatmap annotation, and `SpatialFeatureExtractor.extract` (`pd.Categorical` + `np.bincount`).
- Process-unique shared-memory prefixes to avoid concurrent-run collisions.
- Fixed package URL in `setup.py` to `https://github.com/LiangClub/SpaMFC`.
