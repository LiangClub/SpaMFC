# 基因相关性分析说明

`SpaMFC.correlation` 提供空间转录组基因相关性分析（Pearson / Spearman / Kendall），包括精确 P 值、全局多重检验校正、显著相关对提取与可视化。

## 入口

```python
from SpaMFC import gene_correlation, GeneCorrelationAnalyzer, CorrelationVisualizer
```

- `gene_correlation(adata, target_genes, de_genes, method="spearman", ...)`：一次性函数式调用。
- `GeneCorrelationAnalyzer(method="spearman", p_adjust="fdr_bh", ...).compute(expr, target_genes, de_genes)`：面向大数据集的流式分析器，支持 `batch_size`、`max_memory_mb`、`n_workers`、`sample_spots`。
- `CorrelationVisualizer`：散点图、Top N 网格图、相关性矩阵热图。

命令行入口：`SpaMFC corr --input data.h5ad --target-genes ... --de-genes ... --method spearman --output ./correlation_results/`。

## 统计方法（1.0.0 起）

| 项目 | 实现 |
|------|------|
| Pearson / Spearman 相关系数 | Numba JIT 内核；Spearman 使用平均秩（tie-aware） |
| 双侧 P 值 | 精确 Student-t 分布：`p = I_{df/(df+t^2)}(df/2, 1/2)`（正则化不完全 Beta 函数，Numba 编译） |
| 多重检验校正 | 对全部有效基因对全局执行：`fdr_bh`（Benjamini–Hochberg）、`bonferroni`、`holm` 或 `none` |
| NaN 处理 | 按基因对剔除缺失 spot；有效样本数少于 `min_valid_samples`（默认 3）时返回 NaN |
| Kendall | SciPy 回退实现（无 Numba 加速） |

> 早期版本使用分段线性/指数近似计算 P 值，并在 200,000 行分块内分别做 BH 校正，结果不具备统计有效性；1.0.0 已修复，并由 `tests/test_correlation_accuracy.py`（52 例）与 `tests/test_nan_handling.py` 对 SciPy / statsmodels 做回归校验。

## 输出

- `significant_pairs.csv`：显著相关对，列为 `target_gene`, `de_gene`, `correlation`, `p_value`, `abs_correlation`, `correlation_strength`, `correlation_type`, `significance_level`, `is_significant`
- `statistics.json`：分析参数与统计信息（`max_memory_mb` 为配置上限，`peak_memory_mb` 为运行峰值）
- `matrices.npz` 或 `correlation_matrix.csv.gz` / `pvalue_matrix.csv.gz`（`save_full_matrices=True` 时）

## 内存与并行

- `batch_size`：每批处理的 DE 基因数；实际批大小会受 `max_memory_mb` 约束自动下调（按 `n_spots × 4 bytes` 估算单行内存，最多使用预算的 50%）。
- `n_workers`：Numba 线程数（通过 `numba.set_num_threads` 设置，运行结束后恢复原值）。
- `sample_spots`：对 spot 采样以加速（默认使用全部 spot）。
- 共享内存名称带进程/实例唯一前缀，支持同一节点并发运行多个分析任务。

## 可视化

```python
from SpaMFC import CorrelationVisualizer

visualizer = CorrelationVisualizer(adata, output_dir="./plots/")
visualizer.plot_single_pair_scatter("COL1A1", "POSTN")
visualizer.plot_top_pairs_scatter_grid(sig_pairs, top_n=12)
```
