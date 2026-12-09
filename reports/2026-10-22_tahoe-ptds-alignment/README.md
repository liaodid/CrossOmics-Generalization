# Tahoe-100M × PTDS 对齐（2026-10-22）

## 结果摘要

- 扫描状态：`summary.json` 标记 `complete=true`、`validation_passed=true`，扫描 3,388 个 source shard，候选 3,312 个。
- 结构对齐：PTDS 63 个药物中 62 个成功解析，Tahoe 中实际形成 27 个药物匹配；另有 1 个药物（Verteporfin）仍未解析。
- 细胞系：最终只有 HS578T（Cellosaurus `CVCL_0332`）。候选阶段包含 BT20、DU4475、HCC1143、HS578T、MCF7 五个 PTDS 细胞系。
- 单细胞：选中 161,217 个细胞；基因表 62,710 个基因。
- 伪 bulk：119 行，其中 91 行 `matched_drug`、28 行 `plate_control`；控制配对表 182 行。

## 主要文件

- `results/summary.json`：运行计数和验证状态。
- `results/matched_pairs.csv`：27 个最终药物匹配。
- `results/matched_conditions.csv`：HS578T 上 91 个可生成伪 bulk 的处理条件。
- `results/pseudobulk_obs.csv`：119 行伪 bulk 元数据。
- `results/pseudobulk_control_pairs.csv`：处理条件与 plate control 的配对。
- `results/condition_coverage.csv`：候选条件是否在完整扫描中被观察到。
- `results/structure_match_review.csv`：11 个需要结构匹配复核的药物。
- `shard_inventory.json`：根据实际落盘文件生成的 shard 清单和缺失编号。`results/pseudobulk_raw_counts.h5ad` 已移至 `data/tahoe-100m/processed/ptds-alignment/pseudobulk_raw_counts.h5ad`。

## 质量注意事项

实际落盘的 shard 目录包含 3,308 个 shard 编号（13,232 个文件），而 `summary.json` 写的是 3,312 个 completed candidate shard；相对于 3,388 个 source shard，缺少 80 个编号。请在重新导出或补齐后再进行全量训练。

候选条件中有 460 行、5 个细胞系，但 481 行在 `condition_coverage.csv` 中标为 `not_observed_in_complete_scan`。这解释了为什么最终结果只剩 HS578T；它是覆盖不足后的有效子集，而不是五个细胞系的完整比较集。

伪 bulk 的 `n_cells` 跨度很大，包含单细胞级别的条件（`n_cells=1`）。下游分析应设定最小细胞数阈值，并报告过滤规则。

