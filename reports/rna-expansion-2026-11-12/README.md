# 转录组扩充 notebook 本地验证（2026-11-12）

本目录记录验证过程，**不是 Colab/Google Drive 全量提取结果**。不应直接将本目录中的局部夹具表达矩阵用于训练。

## 真实注释检查

| 数据源 | 24 h 元数据范围 | 限制 |
|---|---:|---|
| LINCS GSE70138 | 54,173 个候选实例，其中 3,198 个对照 | 尚未与大型 GCTX 全量核对；不是独立生物学重复数 |
| LINCS GSE92742 | 75,234 个候选实例，其中 3,498 个对照 | 同上；两期分开输出、检查 ID 重复 |
| sci-Plex3 MCF7 | 344,862 个细胞，1,536 个处理孔/重复条件，含 32 个 vehicle 孔；188 种药物 | 注释统计；不把细胞数当独立处理实验数 |
| Tahoe HepG2/C3A | 1,344 个候选 sample×cell 条件，其中 28 个对照；379 种候选药物 | 来自小型元数据笛卡尔候选，实际存在须表达扫描确认；时间为研究层面 24 h |

本地药物匹配使用精确名称与已核验 8 个盐型别名；全范围在线 PubChem 别名检索没有运行，因此当前匹配数不是最终药物交集。另抽查 Afatinib Dimaleate 的线上 parent CID 与 Afatinib (BIBW2992) 别名链成功。

## 已通过的检查

- GCTX 两种轴方向、按照 ID 而非位置选择样本/基因、landmark 过滤和缺失 ID 报告：数值夹具逐值一致。
- sci-Plex 完整 pData、gene/cell 注释连接；1-based 三列表分块求和、非目标细胞排除、局部扫描 PARTIAL 标记。
- 官方 sci-Plex 原始计数前 100,000 条：完整覆盖的 30 个目标细胞，其 UMI 总数与作者 pData 一致；这不是全矩阵下载。
- Tahoe 官方真实首块 1,000 行：严格识别 token=1/count=-2 的 CLS，未知负数拒绝；原始计数非负整数、求和守恒。
- Tahoe 同一真实块端到端：提取 9 个 HepG2/C3A 细胞、2 个 pseudobulk 条件；检查 checkpoint 哈希、局部扫描保持 PARTIAL，不能误报完整。
- h5ad / NPZ / CSV 导出与行列顺序；完整标记与部分标记。
- 三个 notebook 的 JSON schema、代码单元编译与内嵌文件哈希验证；具体扩展结果见 validation.json。

## 旧 HS578T 的本地核查

源矩阵：`data/tahoe-100m/processed/ptds-alignment/pseudobulk_raw_counts.h5ad`；源 summary：`reports/2026-10-22_tahoe-ptds-alignment/results/summary.json`。验证时将两个位置的少量结果复制到临时只读检查目录，没有修改原结果。

当前矩阵为 119×62,710，汇总 161,217 个 HS578T 细胞，均为非负整数 counts，行列 ID 唯一，time_h_from_paper=24；已有处理条件都有同 plate 对照。对应报告在 `hs578t_local_audit/`。

本地没有配套完整 checkpoint，故 `complete_verified=false` 表示不能独立证明旧任务全量扫描完成，**不等于矩阵错误**。新 notebook 会在 Drive 原目录进一步验证 checkpoint。零命中分片可以没有表达输出，不能把输出分片数与 3,388 的差直接当作丢失。

## 尚未验证的部分

没有运行大规模云端表达下载、全量扫描、Google Drive 挂载写入或全部在线药物查询。LINCS 下载中断需重下当前 gzip；sci-Plex 完整原始压缩文件可复用，但汇总需重新扫描；Tahoe 支持分片恢复。免费 Colab 是否足够完成全任务取决于磁盘、网络、会话时长与实际范围，已提供预算与空间检查。
