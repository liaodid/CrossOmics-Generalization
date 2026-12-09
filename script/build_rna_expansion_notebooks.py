"""Build standalone Colab notebooks; assets and reviewed extraction code are embedded."""
from pathlib import Path
import base64, gzip, hashlib, json, sys
import nbformat as nbf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'colab'
MODULES=['rna_expansion_common.py','rna_expand_lincs.py','rna_expand_sciplex.py','rna_expand_tahoe.py']
ASSETS=['proteome_samples_24h.csv.gz','drug_aliases_verified.json','source_manifest.json']
payload={}
for name in MODULES:payload[name]=(ROOT/'script'/name).read_bytes()
for name in ASSETS:payload['assets/'+name]=(OUT/'assets/geo24h_20261112'/name).read_bytes()
packed={k:{'data':base64.b64encode(gzip.compress(v)).decode(),'sha256':hashlib.sha256(v).hexdigest()} for k,v in payload.items()}
BOOT="""# 自包含代码与五蛋白组元数据快照；不需要额外上传矩阵或 Python 文件。
import base64, gzip, hashlib, json, sys
from pathlib import Path
BUNDLE = Path('/content/rna_expansion_bundle_20261112')
BUNDLE.mkdir(parents=True, exist_ok=True)
PAYLOAD = __PAYLOAD__
for relative, record in PAYLOAD.items():
    content = gzip.decompress(base64.b64decode(record['data']))
    assert hashlib.sha256(content).hexdigest() == record['sha256']
    path = BUNDLE / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
if str(BUNDLE) not in sys.path: sys.path.insert(0, str(BUNDLE))
ASSETS = BUNDLE / 'assets'
from rna_expansion_common import protein_snapshot, atomic_json
protein = protein_snapshot(ASSETS)
print('已载入五个蛋白组的 24 h 元数据：', protein.groupby('protein_dataset').size().to_dict())
""".replace('__PAYLOAD__',repr(packed))
INSTALL="%pip -q install numpy==2.2.6 pandas==2.3.3 scipy==1.15.3 anndata==0.12.3 h5py==3.14.0 pyarrow==20.0.0 requests==2.32.5 tqdm==4.67.1"
GENERAL="""## 使用与判断结果

在 Colab 选择 **CPU**，从上到下运行；不需要先下载表达矩阵，也不需要上传五个蛋白强度文件。第一次挂载 Google Drive 时按提示授权。建议三份 notebook 分别运行，避免同时争抢内存/网络。安装后若 Colab 提示重启会话，请重启并从挂载单元继续。

**进度显示版本：2026-11-12。** 下载条显示已接收字节/总字节、速度、耗时和预计剩余时间（ETA，格式为 `[已用时间<剩余时间, 速度]`）。ETA 仅针对当前阶段，随速度变化；源站没有总大小时只显示累计字节与速度。下载、解压、哈希校验、矩阵读取、输出分别显示阶段，不把下载 100% 当作整份数据处理完成。压缩 H5AD/写 NPZ 没有可靠百分比，会明确显示正在写出。早期 ETA、Drive 读写和不同大小分片的 ETA 可能波动较大。

**正在运行旧版时不要为换进度条中断下载。** 本机更新不会自动影响已上传 Colab。旧任务结束后重新上传新版；只有没有运行中任务时，才从安装/挂载/内嵌代码单元开始运行新版。LINCS 已完成的期应从 `PHASES` 移除（例如二期已完成则用 `['GSE92742']`），避免重复提取。不要同时启动两份 notebook 写同一个输出目录。

默认扩充同细胞系的 **全部 24 h 单药条件与对照**。`MATCHED_ONLY=True` 可只提取与蛋白组同细胞、同药的条件及相关对照。剂量保留但不作严格筛选。`matches_proteome` 与 `condition_links.csv.gz` 表示条件对应，**不是同一样本的 RNA–蛋白配对**。HepG2 与 HepG2/C3A 分开；组合药不与单药混配。药名先用精确名称和已核验盐型；在线 PubChem 扩展别名，查询失败写入 `drug_review.csv`，不冒充“数据库没有该药”。

输出矩阵方向均为 **样本 × 基因**：`expression.h5ad`、稀疏 `expression.npz`、`samples.csv`、`genes.csv`；CSV 大矩阵默认关闭，可设 `WRITE_CSV=True`。NPZ 行列顺序分别对应 samples/genes 的顺序。输出还包括条件对应、对照候选、缺失对照与完整性记录。只有最终 `COMPLETE.json` 的 `complete=true` 才表示表达提取完成；药物匹配是否完整另看 review 表。元数据候选数不等于最终表达中的样本数。

内嵌五蛋白元数据快照日期为 **2026-11-12**，已排除非 24 h。Sun 数值剂量未补齐、部分蛋白时间/剂量来源于研究层面等限制保留在源表。原始重复保留，不在这里计算 fold-change、插补、归一化或切训练集。后续先按药物/实验批次制定划分，再拟合归一化；同一个处理孔的细胞不能随机分到训练与测试两边。同一 LINCS 数据在不同来源重新发布也不能当成独立验证集。

**验证范围**：代码、真实样本注释及小规模表达/格式夹具在本地验证，详见本项目 `reports/rna-expansion-2026-11-12/validation.json`。本文件不是用户 Colab/Drive 全量执行结果；首次云端执行仍需检查源站网络、剩余空间和最终完整性标记。
"""

def md(x):return nbf.v4.new_markdown_cell(x)
def code(x):return nbf.v4.new_code_cell(x)
def write(name,cells):
    nb=nbf.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python'},'colab':{'name':name,'provenance':[]}})
    nbf.validate(nb)
    for c in cells:
        if c.cell_type=='code' and not c.source.startswith('%'):compile(c.source,name,'exec')
    nbf.write(nb,OUT/name);print(name,(OUT/name).stat().st_size)

write('lincs_full_24h_expansion_drive.ipynb',[
md('# 完整 LINCS 两期：24 h 转录组扩充与五蛋白组条件标记\n\n来源：[GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742)、[GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138)。\n\n提取 **Level 3 标准化表达及原始对照实例**，默认仅 978 个实测 landmark 基因。Level 5 扰动签名不是基线表达，不能拿全零向量当实测 DMSO。两期分开输出，保留 plate、instance ID、剂量与原始条件。'),
md(GENERAL),md('## 1. 安装、挂载与配置'),code(INSTALL),code("""from google.colab import drive
drive.mount('/content/drive')
from pathlib import Path
BASE = Path('/content/drive/MyDrive/virtualcell_lincs_full_24h_v1')
SCRATCH = Path('/content/lincs_24h_scratch')
PHASES = ['GSE70138', 'GSE92742']  # 先运行较小的二期；只跑一期也可以
MATCHED_ONLY = False
ONLINE_DRUG_SYNONYMS = True  # 可关闭，仍保留全部训练药物，但匹配覆盖会下降
LANDMARKS_ONLY = True
WRITE_CSV = False
EXISTING_GCTX = {}  # 如 {'GSE70138': '/content/drive/MyDrive/...uncompressed.gctx'}
DELETE_LOCAL_GCTX_AFTER_SUCCESS = True  # 只删本 notebook 下载的临时矩阵；不删用户指定文件
BASE.mkdir(parents=True, exist_ok=True)
"""),code(BOOT),
md('## 2. 先下载小型注释，检查细胞、时间与 HMS 面板\n\n涵盖蛋白组中出现的细胞及 HMS 六细胞面板。`hms_panel_audit.csv` 只核查细胞与 LJP 前缀覆盖，不能据此声称已恢复 HMS 所有实验。RNA plate 与 detection plate 字段分别保留来源；对照表是同 plate 候选，未擅自平均。'),
code("""import rna_expand_lincs as pipeline
import pandas as pd
prepared = {}
for phase in PHASES:
    out = BASE / 'results' / phase
    prepared[phase] = pipeline.prepare(phase, BASE/'raw', out, protein, ASSETS,
        online=ONLINE_DRUG_SYNONYMS, matched_only=MATCHED_ONLY)
    display(pd.read_csv(out/'hms_panel_audit.csv'))
all_ids = pd.concat([d[0][['inst_id']].assign(source=p) for p,d in prepared.items()])
all_ids.loc[all_ids.inst_id.duplicated(keep=False)].to_csv(BASE/'cross_phase_duplicate_instance_ids.csv',index=False)
print('下一单元会下载大型 Level 3 矩阵。可先查看各期 candidate_samples / cell_coverage。')
"""),
md('## 3. 下载并提取表达（耗时步骤）\n\n官方一期压缩文件约 **49 GB**，二期约 **13 GB**；gzip GCTX 不能直接按少量细胞随机读取，因此仍需传输完整压缩文件。代码边下载边解压，不同时保留两份；本地空间预检约一期 76 GiB、二期 25 GiB（实际由代码计算）。两期依次处理，默认成功后释放本地 GCTX。**大文件下载途中断线需要重下当前期**；已成功输出的另一期不受影响。免费 Colab 的磁盘或时限可能不足，可先只跑二期，或提供已解压矩阵路径。\n\n已完成的输出如需复用，请把该期从 PHASES 移除；不能用少量预览代替完整结果。'),
code("""summaries = {}
for phase in PHASES:
    obs, genes = prepared[phase]
    summaries[phase] = pipeline.run_phase(phase,obs,genes,BASE,SCRATCH,
        existing=EXISTING_GCTX.get(phase),landmarks=LANDMARKS_ONLY,
        write_csv=WRITE_CSV,delete_download=DELETE_LOCAL_GCTX_AFTER_SUCCESS)
    print(phase, summaries[phase]['n_samples'], '样本 ×', summaries[phase]['n_genes'], '基因',
          '完整:', summaries[phase]['complete'])
atomic_json(BASE/'run_summary.json',summaries)
"""),
md('## 4. 结果使用\n\n`results/GSE70138/` 与 `results/GSE92742/` 分开建模或显式加入来源批次。先检查 `missing_controls.csv`、`metadata_ids_absent_from_matrix.csv` 和跨期重复 ID 表。Level 3 是归一化强度，不适用 counts 专用负二项损失；不再套 CPM。HMS 面板缺失可能反映这两个 GEO 发布范围，不能解释为该细胞不存在药物实验。')])

write('sciplex3_mcf7_24h_expansion_drive.ipynb',[
md('# sci-Plex3：MCF7 24 h 原始 UMI 与处理孔 pseudobulk\n\n来源：[GSM4150378 / GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150378)。作者 pData 注释包含 MCF7 24 h **344,862 个细胞、188 种药物＋vehicle**，有 rep1/rep2。这是注释统计，最终提取还须验证表达列。'),
md(GENERAL),md('## 1. 安装、挂载与配置'),code(INSTALL),code("""from google.colab import drive
drive.mount('/content/drive')
from pathlib import Path
BASE = Path('/content/drive/MyDrive/virtualcell_sciplex3_mcf7_24h_v1')
RAW = BASE / 'raw'  # 约 3 GB 压缩矩阵留在 Drive，重连时可复用
OUT = BASE / 'results'
MATCHED_ONLY = False
ONLINE_DRUG_SYNONYMS = True
WRITE_CSV = False
MAX_CHUNKS = None  # None 才是全量；整数只试跑，输出 PARTIAL 而非 COMPLETE
for p in [RAW, OUT]:p.mkdir(parents=True,exist_ok=True)
"""),code(BOOT),
md('## 2. 检查细胞注释与处理条件\n\n仅保留 cell_type=MCF7、time_point=24。vehicle=true 且产品名 Vehicle 才定义为对照；未知药物标签不当作 DMSO。按 culture_plate、replicate、Combo（处理孔）、药物和剂量分组。剂量来自作者 nM 注释，另存 uM。先保留作者已分配细胞，输出 qval 通过率、UMI 和低细胞数标记，便于预先确定 QC 阈值后的敏感性分析。'),
code("""import rna_expand_sciplex as pipeline
obs, genes, lookup, n_source_cells, selected = pipeline.prepare(
    RAW,OUT,protein,ASSETS,online=ONLINE_DRUG_SYNONYMS,matched_only=MATCHED_ONLY)
display(obs.groupby(['replicate','is_control']).agg(n_wells=('Combo','size'),n_cells=('n_cells','sum')))
display(obs.loc[obs.low_cell_count,['rna_drug','replicate','plate','n_cells']].head(20))
"""),
md('## 3. 下载计数并分块累加\n\n作者提供约 1.6 GB 的 MCF7 RDS，但它依赖 R/Bioconductor 对象。本 notebook 为便于纯 Python/Colab 运行，采用官方约 **2.9 GB 的 gzip 三列表**（gene index、cell index、UMI）。不会把三细胞系的完整稠密矩阵放进内存；每次读取 100 万个非零条目，仅累加目标孔。Gzip 解压与扫描仍可能较慢。中断后完整下载文件可复用，计数汇总从头重扫；默认不再另存大型逐细胞 counts，逐细胞注释存为 Parquet，原始压缩三列表保留以便以后单细胞模型使用。'),
code("""summary = pipeline.run(obs,genes,lookup,n_source_cells,selected,RAW,OUT,
                       write_csv=WRITE_CSV,max_chunks=MAX_CHUNKS)
print({k:summary[k] for k in ['complete','n_samples','n_genes','n_controls','selected_cells','source_umi_mismatches']})
print('输出目录:', OUT)
"""),
md('## 4. 质量检查与训练用途\n\n`selected_cells.parquet` 可追溯每个细胞的原始列、孔、重复、hash qval 与 UMI。检查 `source_umi_equal`：若不一致，先比较源文件版本和基因范围，不能把完成标记理解为 QC 自动合格。低于 20 个细胞的孔仅标记、不自动删；阈值须结合样本分布。pseudobulk 保留 rep1/rep2 和各处理孔，不把两个重复混成一个样本。后续以处理孔为单位做 RNA→蛋白任务；如使用单细胞专用模型，应重新从留存的原始三列表构建单细胞输入，不把 pseudobulk 当单细胞。')])

write('tahoe_hepg2c3a_24h_hs578t_audit_drive.ipynb',[
md('# Tahoe：HepG2/C3A 24 h 扩充与旧 HS578T 结果核查\n\n来源：[官方 Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M)，固定 commit `349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`，与旧流程相同。目标 HepG2/C3A=CVCL_1098；HS578T=CVCL_0332。**HepG2/C3A 不等于亲本 HepG2**。24 h 来源是主筛选实验方案，样本元数据没有逐行时间字段；本 notebook 明确保留这个证据层级。'),
md(GENERAL),md('## 1. 安装、挂载与配置'),code(INSTALL),code("""from google.colab import drive
drive.mount('/content/drive')
from pathlib import Path
BASE = Path('/content/drive/MyDrive/virtualcell_tahoe_hepg2c3a_24h_v1')
OLD_BASE = Path('/content/drive/MyDrive/virtualcell_ptds_tahoe_alignment_v1')
SCRATCH = Path('/content/tahoe_hepg2c3a_scratch')
INCLUDE_HS578T = False  # 默认只核查旧 HS578T，不重提；若需要扩大到全部药物可改 True
MATCHED_ONLY = False
ONLINE_DRUG_SYNONYMS = True
SAVE_SINGLE_CELL = False  # True 额外保存目标单细胞 counts 分片，需更多 Drive 空间
EXTRACT_WORKERS = 3  # CPU 即可；内存紧张/429 时降到 1–2
MAX_SHARDS = None  # None 完整扫描；整数仅试跑
MAX_EXPRESSION_GB = 200  # 预算保护；查看索引估计后可修改，不改变样本定义
WRITE_CSV = False
BASE.mkdir(parents=True,exist_ok=True)
"""),code(BOOT),md('## 2. 只读核查旧 HS578T\n\n核查 h5ad 的 counts、细胞系、24 h 注释、低细胞数孔、同 plate 对照及旧 checkpoint 哈希。若只有结果文件，没有 checkpoint，报告“无法确认全扫描”，不武断地判为失败。无命中分片可以没有输出文件，因此不能拿 3,388 减去输出文件数作为缺失样本数。旧目录不改动。'),
code("""import rna_expand_tahoe as pipeline
audit = pipeline.audit_previous(OLD_BASE,BASE/'audit_old_hs578t')
print({k:v for k,v in audit.items() if k!='previous_summary'})
"""),md('## 3. 固定源版本，建立 HepG2/C3A 条件清单\n\n默认提取该细胞系的全部单药与 DMSO_TF。细胞注释是候选目录，实际覆盖以后面的表达扫描为准。绝不通过“药名含 DMSO”判断对照，例如 Trametinib 的 DMSO solvate 仍是药物处理。'),
code("""targets = pipeline.prepare(BASE,SCRATCH,protein,ASSETS,
    online=ONLINE_DRUG_SYNONYMS,include_hs578t=INCLUDE_HS578T,matched_only=MATCHED_ONLY,
    max_shards=MAX_SHARDS,workers=EXTRACT_WORKERS,save_single_cell=SAVE_SINGLE_CELL)
display(targets.groupby(['cell_line','is_control']).agg(n_conditions=('sample','size'),n_drugs=('rna_drug','nunique')))
"""),md('## 4. 扫描 Parquet 索引并估计读取量\n\n只从远端读取必要的字节范围，服务器不支持 Range 时直接报错，不退回整库下载。源数据混合多个细胞系，无法保证只传输最终子集大小。索引缓存与分片 checkpoint 均存 Drive；重连后使用相同 BASE、目标和配置可续跑。若读取量超预算，先查看估计，可改 MATCHED_ONLY 或预算后重跑；药物筛选缩小不一定同比减少读取量。'),
code("""with pipeline.network_progress('Tahoe 索引阶段'):
    pipeline.plan_shards()
estimated_gb = sum(g['expression_compressed_bytes'] for x in pipeline.plans for g in x['groups'])/1e9
print(f'候选表达列读取上界估计：{estimated_gb:.2f} GB（不含元数据、索引、重试）')
if estimated_gb > MAX_EXPRESSION_GB:
    raise RuntimeError(f'预计读取超过设置的 {MAX_EXPRESSION_GB} GB；先检查筛选范围和预算再运行下一节。')
"""),md('## 5. 提取、检查计数、合并 pseudobulk\n\n只删除已知 CLS 标记（token=1、count=-2），其他负数报错。分片内/跨分片细胞 ID 必须唯一，计数汇总守恒。按 sample＋cell_line_id＋plate 求和，保留每个处理孔；低细胞数孔标记但不删除。中断时等线程退出再重跑，已有通过哈希验证的分片复用。'),
code("""# 再检查预算，防止上一单元报错后误点继续。
if estimated_gb > MAX_EXPRESSION_GB: raise RuntimeError('尚未满足读取预算限制')
with pipeline.network_progress('Tahoe 提取阶段'):
    pipeline.run_extraction()
summary = pipeline.finish(protein,ASSETS,write_csv=WRITE_CSV)
if summary:
    print({k:summary[k] for k in ['complete','n_samples','n_genes','n_controls','n_actual_drugs','actual_cells']})
print('输出目录:', BASE/'results')
"""),md('## 6. 如何解释结果\n\n先查看 `scan_status.json`：只有索引、候选分片、表达校验全部完成才标 complete。`condition_coverage.csv` 区分全扫描未观察到和局部扫描未观察到，失败不能当零交集。`condition_links.csv.gz` 只保留表达中实际存在的条件；对应 Basu HepG2/C3A，不自动套用 Mississippi 亲本 HepG2。旧 HS578T 审计报告在 `audit_old_hs578t/`；新结果不覆盖它。`SAVE_SINGLE_CELL=False` 适合先做 bulk 跨组学模型；需要单细胞模型时改 True 会形成新的 checkpoint 范围并提取单细胞 counts。')])
