# Changelog

All notable changes to SpaMFC are documented here.

## [1.0.0] - 2026-12-25

### Added
- Exact two-sided Student-t p-values (regularized incomplete beta, Numba-compiled) replacing the piecewise linear/exponential approximation.
- Global multiple-testing FDR correction (BH / Holm / Bonferroni) instead of per-chunk correction.
- 52-case regression test suite (`tests/test_correlation_accuracy.py`) verifying Pearson/Spearman r, p-values, BH/Bonferroni, and spatial features against SciPy/statsmodels.
- Standard `docs/` and `docker/` layout, `tests/` suite, and pinned version 1.0.0.

### Changed
- Lazy package imports in `SpaMFC/__init__.py`: `import SpaMFC` now takes ~2 ms instead of 16–18 s.
- Removed nested Numba `prange`/`parallel=True` inner loops; batch-level parallelism retained.
- Vectorized significant-pair extraction, CSV output, heatmap annotation, and `SpatialFeatureExtractor.extract` (`pd.Categorical` + `np.bincount`).
- Process-unique shared-memory prefixes to avoid concurrent-run collisions.
- Fixed package URL in `setup.py` to `https://github.com/LiangClub/SpaMFC`.
