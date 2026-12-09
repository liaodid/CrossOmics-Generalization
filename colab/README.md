# colab/：探索性 Notebook

放在 Google Colab 上运行的探索性 notebook。
成熟、需要反复运行的逻辑应整理成 `script/` 中的脚本。

约定：

- 文件开头写清目的、数据来源、运行环境，以及输出保存在哪里。
- 输出若存放在个人 Google Drive，要在本 README 中注明路径；其他成员无法直接访问，关键结论需另外记录到 [docs/findings.md](../docs/findings.md)。
- 提交前保留关键单元的输出，便于不运行也能看到结果。

上游论文的作图 notebook 不在这里，而在 `baseline/unipert-g2cp/analysis_assets/`。
它们通过 `../UniPert/...` 这样的相对路径读取文件，必须与上游代码放在一起。

## Notebook 清单

### 新增：三份大型转录组扩充 notebook（2026-11-12）

**进度显示更新（2026-11-12）**：三份均增加按字节统计的下载进度（大小、速度、耗时和当前阶段 ETA）、大文件哈希校验进度，以及表达提取/计数扫描进度。Tahoe 同时显示本轮实际 HTTP 字节和完成分片数；真实总流量未知，不把索引上界当作精确下载总量。H5AD 压缩和 NPZ 写出仅显示阶段，不提供虚构百分比。下载 100% 不代表提取和导出完成。另修正 sci-Plex3 的 pData 地址为官方 `GSM4150378_sciPlex3_pData.txt.gz`；此前按矩阵长前缀拼接不正确。

已上传 Colab 的旧版不会自动更新。正在运行的 LINCS 建议继续完成，避免为进度条重新下载一期；尚未运行的 sci-Plex3/Tahoe 请上传当前新版。若二期已完成，后续只跑一期时将 `PHASES=['GSE92742']`。不要同时向相同目录启动两份任务。Drive 空间与 Colab `/content` 临时磁盘分别计算，保留原空间检查。

旧 LINCS 也可仅替换最后一个代码单元格：复制 [lincs_last_cell_progress.py](lincs_last_cell_progress.py) 的全部内容。要求原会话变量仍在、前面的配置不变，并且当前没有运行中的任务。代码根据 `COMPLETE.json` 和四个主要输出文件是否存在自动跳过已完成的期，为旧模块临时添加压缩下载字节进度；原生进度已存在时不重复添加。正常结束或报错都会恢复原 HTTP 方法。此方式不重新执行前面的元数据筛选、不重新下载已完成期；不支持向正在运行中的下载热插入进度条。会话已经重置时，需重跑安装/挂载/配置/元数据单元格；未完成 gzip 下载仍不能断点续传。

Tahoe 如遇输出刷新干扰或希望试用更高并发，可用 [tahoe_resume_quiet.py](tahoe_resume_quiet.py) 替换第 5 节代码。先停止当前提取，等“提取线程已停止”，保持会话、BASE、范围、SAVE_SINGLE_CELL 不变；新单元格使用普通文本进度、5 秒最小刷新间隔、6 个提取线程。已完成分片须经过哈希验证后复用，中断中的分片可能重做；不能保证并发翻倍就速度翻倍，内存紧张或 429/失败增多时将该文件内 `pipeline.EXTRACT_WORKERS` 降回 3。未知总量的 HTTP 流量条已移除误导性的剩余 00:00。截图里的空白文本单元格来源未确认；这份代码没有执行任何编辑器插入/删除操作，也不声称修复未知的 Colab 前端问题。

用户上传错误文档后的检查（2026-11-12）：`tahoe_hepg2c3a_24h_hs578t_audit_drive_erro.ipynb` 实有 306 个单元格，其中 289 个空白 markdown，另有未执行的续跑代码。日志显示 349/3,388 分片成功、失败 0、读取 32.775 GiB 后 KeyboardInterrupt，线程正常停止。原文件保持不变；[修复版](tahoe_hepg2c3a_24h_hs578t_audit_drive_repaired.ipynb) 清理为 16 个单元格，单一提取入口、400 GB 预估阈值、6 并发试用、低频文本进度、仅补装缺失依赖；原始 payload 和数据范围保持一致以复用断点。新文档需从头建立会话变量，但已存在的索引和完整分片会校验复用，不等于重下全部。旧页面如仍在运行须先停止，勿同时写同一路径。具体诊断见 `reports/tahoe-notebook-repair-2026-11-12/diagnosis.json`；空白格插入的触发者仍无法由 ipynb 证明。旧 HS578T 的 13,232 项分片审计异常需进一步区分缺失文件/路径变化/哈希不符，不直接解释为数据损坏。

| Notebook | 默认范围 | Google Drive 输出根目录 |
|---|---|---|
| [lincs_full_24h_expansion_drive.ipynb](lincs_full_24h_expansion_drive.ipynb) | GSE70138＋GSE92742 的 24 h 化学扰动，蛋白组已有细胞与 HMS 六细胞面板；Level 3 实测 978 landmark，保留对照 | `MyDrive/virtualcell_lincs_full_24h_v1/` |
| [sciplex3_mcf7_24h_expansion_drive.ipynb](sciplex3_mcf7_24h_expansion_drive.ipynb) | MCF7 24 h 全部药物＋vehicle；原始 UMI 按培养板、处理孔、重复、药物、剂量汇总 | `MyDrive/virtualcell_sciplex3_mcf7_24h_v1/` |
| [tahoe_hepg2c3a_24h_hs578t_audit_drive.ipynb](tahoe_hepg2c3a_24h_hs578t_audit_drive.ipynb) | HepG2/C3A 全部单药＋DMSO_TF；只读审计旧 HS578T，可选扩充 HS578T | `MyDrive/virtualcell_tahoe_hepg2c3a_24h_v1/` |

三份均自包含，上传 notebook 到 Colab、选择 CPU、挂载 Drive 后按顺序执行即可，**不用事先下载表达矩阵或上传蛋白强度表**。内嵌截至 2026-11-12 的五蛋白元数据快照。默认保留同细胞系的全部药物用于 RNA 训练，并用 `matches_proteome` 和 `condition_links.csv.gz` 单独标记同细胞、同药、24 h 的蛋白对应；剂量不筛选。`MATCHED_ONLY=True` 可限制范围。跨组学“条件相同”不代表同一物理样本。

下载与资源：

- LINCS 一期 Level 3 gzip 约 49 GB、二期约 13 GB，须传输整份压缩矩阵；边下载边解压到本地，空间预检后分期处理。默认先二期，成功后删除本 notebook 自己下载的本地 GCTX。当前期下载中断需重下，可配置已有未压缩 GCTX。两期独立输出、原始 instance ID 保留，并审计跨期重复。HMS 检查是细胞/前缀覆盖，不声称恢复该项目全体实验。
- sci-Plex3 采用官方约 2.9 GB 三列表，以纯 Python 分块累加；没有采用需 R/Bioconductor 的约 1.6 GB MCF7 RDS。压缩原文件留在 Drive，扫描中断后重扫。逐细胞注释保留，默认输出 pseudobulk，不把它伪装成单细胞矩阵。额外 QC 阈值未强制套用；输出 hash qval、UMI、低细胞数标记。
- Tahoe 固定 HF commit `349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`；索引估计读取量，默认 200 GB 预算保护，按分片续跑。目标细胞混在源文件中，实际流量不能按最终子集大小估计。默认只保存 pseudobulk 和细胞注释，可设 `SAVE_SINGLE_CELL=True` 保存 counts 分片。旧目录 `MyDrive/virtualcell_ptds_tahoe_alignment_v1` 只读；如旧目录不在该路径需修改 `OLD_BASE`。

输出包括 h5ad、NPZ、samples、genes、条件链接、对照候选与 QC/完整性报告。矩阵方向为样本×基因，`WRITE_CSV=True` 可另导出压缩 CSV。只有 `COMPLETE.json` 的 `complete=true` 才是完整表达提取；药名查询失败另见 review，不把提取完成当作所有匹配均已解决。Tahoe study-level 24 h 证据与实际样本表无时间字段的限制明确保留。HepG2 与 HepG2/C3A 不合并。

本地验证见 [reports/rna-expansion-2026-11-12](../reports/rna-expansion-2026-11-12/)。已验证真实元数据、sci-Plex 原始 10 万条计数与其中完整 30 个目标细胞的 UMI 一致、Tahoe 真实 1,000 行数据块和完整分片→pseudobulk 流程、GCTX 两种方向与文件导出。**未下载 LINCS 全量表达、未全量扫描两个单细胞数据集、未访问用户 Drive**。元数据统计与局部验证不能替代云端全量结果。可维护代码为 `script/rna_expansion_common.py`、`script/rna_expand_{lincs,sciplex,tahoe}.py`；构建入口 `script/build_rna_expansion_notebooks.py`。

### 原有 notebook

| Notebook | 目的 | 结果 | 输出位置 |
|---|---|---|---|
| [gse186341_hcc1143_24h_proteome_alignment_drive.ipynb](gse186341_hcc1143_24h_proteome_alignment_drive.ipynb) | 从已下载 HCC1143 raw counts 提取与五个蛋白组同细胞、同药、24 h 的记录；剂量不限 | 2026-11-12 真实矩阵本地验证：与 PTDS 匹配 8 药、16 处理列＋120 对照候选，25,040 基因；其他四个蛋白组无交集。尚未在用户 Colab/Drive 运行 | `MyDrive/virtualcell_gse186341_24h_proteome_alignment_v1/results/<RUN_TAG>/` |
| [gse99116_24h_proteome_alignment_drive.ipynb](gse99116_24h_proteome_alignment_drive.ipynb) | 从已下载 CDK4/6 RNA 表提取与五个蛋白组同细胞、同药、24 h 的记录；剂量不限 | 2026-11-12 本地验证：与 PTDS 匹配 6 细胞、2 药、33 处理＋7 对照候选，49,885 基因；原值已是 log2(RPKM+1)。尚未在用户 Colab/Drive 运行 | `MyDrive/virtualcell_gse99116_24h_proteome_alignment_v1/results/<RUN_TAG>/` |
| [hepg2_alignment_drive.ipynb](hepg2_alignment_drive.ipynb) | 为 HepG2 的药物扰动蛋白组（MSV000101671）寻找同细胞、同药、同剂量、同时长的转录组数据，并做基因层面的 RNA‑蛋白对齐 | **对齐的基因行数为 0**：GSE51952 没有可用配对，LINCS Phase I 按药名匹配为 0；之后的 RNA 差异计算、蛋白统计下载和基因映射都没有执行 | 作者的 Google Drive：`MyDrive/virtualcell_hepg2_alignment_v1/` |
| [ptds_unipert_lincs_alignment_drive.ipynb](ptds_unipert_lincs_alignment_drive.ipynb) | 从 UniPert-G2CP 作者 LINCS 子集中提取与 PTDS 同细胞系、同药物的表达签名；剂量和时间不参与筛选 | 2026-10-16 本地验证：MCF7、20 种 PTDS 药物、21 个 BRD 条目、200 条 RNA 签名；另有 1 个药物名称待复核。尚未在用户 Colab 中执行 | `MyDrive/virtualcell_ptds_unipert_alignment_v1/` |
| [ptds_tahoe100m_alignment_drive.ipynb](ptds_tahoe100m_alignment_drive.ipynb) | 从 Tahoe-100M 提取与完整 PTDS 样本表同细胞系、同药物的单细胞原始 counts；剂量不限制 | 已验证官方真实数据块的格式、筛选、CLS 去除、checkpoint 与 pseudobulk 汇总；尚未全量扫描，不预填实际交集 | `MyDrive/virtualcell_ptds_tahoe_alignment_v1/` |

### 新增：两个 GEO 数据集分别提取（2026-11-12）

用户最终规则：**细胞系和药物身份须对应，双侧均为 24 h；药物剂量不要求严格一致**。当前只匹配单药，不将单药与含该药的组合处理混配。每个 notebook 自包含，可单独上传到 Colab，不需要上传脚本、assets 或五个大型蛋白矩阵。

1. 在 Google Colab 的“上传笔记本”打开对应 `.ipynb`，运行时选 CPU。
2. 按 notebook 配置将对应 `.csv` / `.csv.gz` 放到各自 Drive 的 `inputs/`；也可直接修改 `INPUT_PATH`，或等上传框出现后上传一次。
3. 本机用户给出的两个 `.csv` 路径实际是目录，实际文件位于同名子路径。直接上传旁边的 `.csv.gz` 也可，解压后 SHA-256 已验证一致。
4. 从上到下运行；输出进入 `results/<RUN_TAG>/`。只有存在 `COMPLETE.json` 且 `complete=true` 才是完整结果；中断后重新运行配置单元生成新 RUN_TAG，不覆盖旧结果。

主要输出：`matched_rna_with_controls.h5ad`、`matched_rna_expression.csv.gz`、NPZ、`matched_rna_obs.csv`、`genes.csv`、`condition_links.csv`、`matched_protein_samples.csv`、RNA/蛋白对照候选表、五数据集覆盖表、排除原因、QC、来源和完整性记录。矩阵均为**样本 × 基因**，不合并重复、不改变表达值。没有生成两种组学同一样本的配对，也没有执行模型训练。

重要区别：

- GSE186341：原始 counts，25,040 个 NCBI GeneID；184 列中大量重名，按原始列位置分配唯一 ID。匹配 8 药：Afatinib、Bosutinib、Dasatinib、Lapatinib、Neratinib、Sorafenib、Sunitinib、Vandetanib。对应 PTDS 24 个单药处理样本。保留 60 DMSO＋60 UNTREATED，分成不同对照池；CSV 不含 well/library ID，不能唯一恢复每列 GSM/批次，不自动配对或求均值。RNA 数值剂量保留，单位因原列名未编码而标为 unresolved，不冒填。
- GSE99116：GEO 样本处理说明确认原文件已经是 **log2(RPKM+1)**，不能再次 log/CPM 或视为 raw counts；49,885 个 Ensembl 基因 ID。匹配 BT20、BT549、HCC1806、HS578T、MCF7、T47D 的 Abemaciclib 和 Ribociclib，共 33 处理＋7 对照候选，对应 PTDS 33 个单药处理样本。原始 60 个 6 h 样本全部排除；HCC1419 不在当前蛋白细胞清单，Palbociclib 没有同细胞蛋白药物交集。
- 两个文件都只有 PTDS 产生处理条件交集：Sun 数据与第二个 RNA 文件共享部分细胞，但其 Lapatinib/Everolimus/MK-2206 与 CDK4/6 药物不相同；HepG2、Basu HepG2 C3a、HSP90β 的细胞不在这两份对应 RNA 数据范围。零交集不是整个 GEO/LINCS 数据库没有相关数据。
- 8 个相关药物盐型经 PubChem 精确 parent CID 关系确认，证据内嵌；不使用机制相似或模糊名称匹配。HepG2 C3a 与 HepG2 不合并。
- 蛋白元数据快照截至 2026-11-12；HepG2/Basu 的时间和剂量来源层级、Sun 数值剂量未补齐、PTDS 对照溶剂未知等限制保留在快照里。扩大范围需更新快照。

本地验证结果在 [reports/rna24h-proteome-alignment-2026-11-12](../reports/rna24h-proteome-alignment-2026-11-12/)，包括已提取矩阵。验证实际 notebook 代码（仅替换 Colab 挂载和配置），检查原矩阵逐值一致、CSV/NPZ/H5AD 行列一致、重复列保留、严格 24 h、单药范围、压缩/未压缩输入等价与复制哈希。Drive 写入仅做了本地目录模拟，未访问用户 Google Drive。共享逻辑在 `script/extract_geo24h_rna.py`，构建与验证入口为 `script/build_geo24h_notebooks.py` 和 `script/validate_geo24h_notebooks.py`。

### PTDS 与 Tahoe-100M 的提取流程

使用 CPU Colab，从上到下运行 `ptds_tahoe100m_alignment_drive.ipynb`，仅需输入 PTDS 的 `01_sample_info.xlsx`，不需要先下载 Tahoe 全集或上传蛋白强度矩阵。默认复用上一份 notebook 在 Drive 中的 PubChem 查询缓存。

- 固定 [官方 Hugging Face 数据集](https://huggingface.co/datasets/tahoebio/Tahoe-100M) 的 commit；下载四张小型元数据表。筛选范围是完整 PTDS，不限于 UniPert 的 MCF7 或 20 种药。
- 注释表中初筛为 BT20、DU4475、HCC1143、HS578T、MCF7 五个候选；最终以源表达记录中的 `(sample, cell_line_id)` 实际出现为准，不把元数据候选当作实际交集。
- 药物接受精确 PubChem CID 或标准化母体完整 InChIKey 匹配，逐条保存依据；仅连接骨架相同但立体信息不同的候选进入 `structure_match_review.csv`，不自动合并。`drug_candidate_coverage.csv` 记录每种 PTDS 药物在 Tahoe 注释中的候选数量。
- 通过 Parquet footer 的 sample min/max 筛选行组，再用元数据列做精确筛选，命中后才读取表达列。不依赖已经迁移的旧 Arc GCS 地址，也不使用预计算 DE 结果代替 raw counts。
- 默认保存筛选后的单细胞 Parquet 分片、逐细胞元数据及按 `sample + cell_line_id + plate` 求和的 `pseudobulk_raw_counts.h5ad`；保存所有匹配剂量，保留同 plate、同细胞系的 DMSO_TF 对照。
- 源数据共 3,388 个分片；筛选仍可能读取数 GB 至数十 GB，不能承诺只下载最终子集的字节数。每个分片有持久 checkpoint，可在 Colab 断开后续跑。设置 `SAVE_SINGLE_CELL=False` 可只保留 pseudobulk 和细胞元数据。
- 提取阶段默认 `EXTRACT_WORKERS=4`：有限并发、每线程独立 HTTP Session、可用时复用 CDN 下载地址；本地压缩/计算哈希后顺序复制每个文件到 Drive，避免在挂载盘上直接做压缩文件的随机写入。可以试 6 个并发；内存不足或频繁 429 时降至 2。不会自动扩大到全源分片下载。
- 可保留原 BASE、source revision 和 checkpoint；性能参数不改变匹配范围。中断后请等“提取线程已停止”再重跑，避免旧线程和新运行同时写同一分片。仍需完整扫描才能报告最终交集，不能用 `MAX_SHARDS` 缩小扫描范围来当作加速完成。
- `MAX_SHARDS=None` 为完整扫描；整数是试跑上限。失败分片和未扫描分片不会被当作无数据。最终 `scan_status.json` 只有在全扫描且校验通过后才标记 `complete=true`。
- 主要交付：`matched_conditions.csv`、`matched_pairs.csv`、`matched_ptds_samples.csv`、`condition_coverage.csv`、`pseudobulk_obs.csv`、`pseudobulk_control_pairs.csv`、原始计数 h5ad、单细胞分片及复核/错误报告。
- 本地使用官方首个行组的 1,000 条真实记录验证了 CLS 去除、非负整数 counts 检查、样本/细胞精确过滤、分片复用、计数守恒及 h5ad 读写；局部流程夹具不作为实际 PTDS 匹配结果报告。完整覆盖仍需在 Colab 执行扫描。

### PTDS 与 UniPert-G2CP 的提取流程

在 Colab 中上传并打开新 notebook，从上到下运行（CPU 即可）。先将 PTDS 的 `01_sample_info.xlsx` 放到配置的 Drive 路径，或使用首次运行时的上传框。无需上传蛋白强度矩阵。

- 数据来源：[作者 Zenodo 20355906](https://zenodo.org/records/20355906)，读取 `G2CP:data.zip` 中的 MCF7 化学扰动 h5ad 和化合物结构表；通过范围请求仅提取两个成员，压缩大小合计约 58 MB，不下载整个约 3.25 GB 压缩包。
- 已核对作者 MCF7 文件：11,138 行 × 978 基因，其中 11,137 条化学扰动记录和 1 条 `ctl_vehicle.cns` 对照；`condition=ctrl` 标识作者对照。LINCS 数据是处理后的 Level 5 表达签名，不是单细胞 counts。
- 药物匹配：PTDS 原名经 PubChem 查询结构，与作者 BRD 编号的结构比较；RDKit 标准化母体并保留立体化学。剂量和时间不参与匹配，但完整保留原始元数据。未解析、歧义和未匹配药物分别输出供复核。
- 主要输出：`matched_pairs.csv`、`matched_ptds_samples.csv`、`matched_rna_obs.csv`、`matched_rna_expression.csv`、`matched_rna_with_controls.h5ad`、`summary.json`。
- `matched_rna_expression.csv` 与 RNA 元数据按 `rna_row_index` 对齐；不生成跨组学样本的一一对应关系。最终未匹配不代表整个 LINCS 无该药，仅表示本作者 MCF7 子集及当前结构解析流程未匹配。
- 本地验证使用真实 PTDS 样本表和作者 MCF7 数据，成功执行结构匹配、CSV/h5ad 导出及 h5ad 重新读取，确认矩阵行序一致；盐型归并、立体异构体区分和不同母体区分检查通过。63 个 PTDS 名称中 62 个成功解析，`Verteporfin` 的 PubChem 名称查询返回 404，留待人工复核。当前 20 种是本轮保守结构匹配结果，不宣称完整交集。

### hepg2_alignment_drive.ipynb 的已知问题

- 只检查了 LINCS Phase I。Phase II 中 HepG2 在 24 h、10 µM 下有 268 种化合物，没有被检查。
- 药名精确匹配不去除盐型，蛋白组那边的药名（如 “Abemaciclib (methanesulfonate)”）几乎不可能对上 LINCS。
- 第 1 节的数据仓库读取失败，改用了 `jymbcrc/drug-portal`。2026‑10‑15 已核对：MassIVE 数据集的提交者账号名与它一致，基本可以确定是作者本人发布的处理结果。
- 这个 notebook 由 AI 工具生成，第 1 个单元中关于“未读到本地 PDF”等说明，描述的是生成时的工具环境。
