# Tahoe-100M PTDS 对齐的大型产物

这些文件由 `reports/2026-10-22_tahoe-ptds-alignment/` 的处理产生，体积较大，不作为报告小文件管理。

- `parts_946c2dde4ebaa65b/`：实际保存的单细胞 shard。
- `pseudobulk_raw_counts.h5ad`：伪 bulk 原始计数矩阵。
- `archives/`：shard 归档压缩包。

当前 shard 目录实际有 3,308 个 shard 编号；汇总文件记录 3,312 个 completed candidate shard，二者需要在正式训练前核对。
