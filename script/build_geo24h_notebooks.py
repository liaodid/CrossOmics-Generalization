"""Build two standalone Colab notebooks with pinned, embedded metadata snapshots."""
from pathlib import Path
import base64
import gzip
import hashlib
import json
import textwrap

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / 'colab/assets/geo24h_20261112'
CORE = (ROOT / 'script/extract_geo24h_rna.py').read_text(encoding='utf-8')
SPECS = {
    'GSE186341': ('gse186341_hcc1143_24h_proteome_alignment_drive.ipynb',
                  'GSE186341_HCC1143_dream_counts.csv', 'HCC1143 原始 counts',
                  'MyDrive/virtualcell_gse186341_24h_proteome_alignment_v1'),
    'GSE99116': ('gse99116_24h_proteome_alignment_drive.ipynb',
                 'GSE99116_RPKM_acute.csv', 'CDK4/6 抑制剂 log2(RPKM+1)',
                 'MyDrive/virtualcell_gse99116_24h_proteome_alignment_v1'),
}


def md(s):
    return nbf.v4.new_markdown_cell(textwrap.dedent(s).strip())


def code(s):
    return nbf.v4.new_code_cell(textwrap.dedent(s).strip())


for acc, (nbname, filename, label, drivepath) in SPECS.items():
    note = ('原始文件有 **184 列、25,040 个基因**，其中大量列名重复。唯一 ID 按原始列位置生成，'
            '保留同名列，绝不按名字去重或平均。GEO 样本可核实条件，但原 CSV 不含 well/library ID，'
            '不能唯一恢复每列的 GSM 和批次。数值剂量保留，列名不含单位，暂标 unresolved。'
            if acc == 'GSE186341' else
            '文件有 **120 列、49,885 个基因**，含 6 h 和 24 h。本 notebook 排除 6 h。'
            '**GEO 数据处理说明明确：值已经是 log2(RPKM+1)，不能再 log1p、CPM 或当作整数 counts。**'
            '列名与 GEO 样本标题逐条精确核对，保留 rep 标签，不合并重复。')
    payload = {}
    for p in sorted(ASSETS.iterdir()):
        if p.name.endswith('_family.soft.gz') and not p.name.startswith(acc):
            continue
        if p.is_file():
            payload[p.name] = base64.b64encode(p.read_bytes()).decode('ascii')
    packed = base64.b64encode(gzip.compress(json.dumps(payload).encode('utf-8'))).decode('ascii')
    cells = [md(f'''
        # {acc}：{label}与现有五个蛋白组的 24 h 条件提取

        **规则：同细胞系 + 同药物身份 + 双侧 24 h；剂量不要求相等。仅匹配单药。**

        在 Google Colab **CPU** 运行，从上到下执行。只需你已下载的 `{filename}` 或其 `.gz`；
        无需上传五个大型蛋白矩阵，也无需下载整个 GEO 或运行 PubChem 查询。
        notebook 内嵌 2026-11-12 核实的五个蛋白组样本元数据、GEO 元数据与药物盐型证据。
        范围：PTDS、Sun 乳腺时间序列、HepG2/Mississippi、Basu FDA、HSP90β。

        {note}

        - 保留原始数值和基因 ID。输出矩阵方向为 **样本 × 基因**。
        - 盐型只通过已核实的 PubChem **同母体 CID** 映射；不按靶点或相似药名替代。
        - 保留匹配细胞的 24 h RNA 对照候选，DMSO 与 UNTREATED 分开。
        - 不做对照差值、归一化、批次校正、重复平均、训练划分或基因–蛋白映射。
        - 条件对应不是同一生物学样本的配对；剂量不同的条件不自动视为可互换。
        - 0 h 对照不混入 24 h；HepG2 C3a 不自动等同 HepG2。

        来源：[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc})；
        [GEO SOFT](https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz)；
        [PubChem parent CID 接口](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest)。
        版本：2026-11-12。以下“本地验证”输出来自本机真实文件，不代表已经在你的 Drive 上运行。
    '''), code('''
        %pip -q install "numpy>=1.26,<3" "pandas>=2.2,<3" "anndata>=0.11,<0.13" h5py
    '''), md(f'''
        ## 1. 挂载 Google Drive 并配置路径

        推荐先将 **实际 CSV 文件或 `.csv.gz`** 放到：
        `{drivepath}/inputs/{filename}`。
        也可以修改 `INPUT_PATH` 指向已有 Drive 文件；找不到文件时会出现上传框。

        Windows 上你提供的 `.../{filename}` 实际是一个文件夹，真正 CSV 在其内部。
        支持“同名文件夹内包含同名 CSV”，也支持直接上传压缩文件。
        不要把 `D:/...` 路径写进 Colab。

        每次运行生成新的 `RUN_TAG`，结果不会覆盖旧版本。下载或上传不需要 GPU。
    '''), code(f'''
        from google.colab import drive
        drive.mount('/content/drive')
        from pathlib import Path
        from datetime import datetime
        from zoneinfo import ZoneInfo
        import uuid, shutil, tempfile, json, base64, gzip

        ACCESSION = '{acc}'
        EXPECTED_FILENAME = '{filename}'
        BASE = Path('/content/drive/{drivepath}')
        INPUT_PATH = BASE / 'inputs' / EXPECTED_FILENAME  # 可改为其他 Drive 文件路径
        RUN_TAG = datetime.now(ZoneInfo('Asia/Taipei')).strftime('%Y%m%d_%H%M%S') + '_' + uuid.uuid4().hex[:6]
        WORK = Path(tempfile.mkdtemp(prefix=ACCESSION + '_', dir='/content'))
        ASSETS = WORK / 'assets'
        LOCAL_OUTPUT = WORK / 'results'
        ASSETS.mkdir()
        print('输入：', INPUT_PATH)
        print('本轮 Drive 输出：', BASE / 'results' / RUN_TAG)
    '''), md('''
        ## 2. 还原已核实的元数据和提取函数

        以下是内嵌的可追溯元数据快照和实际提取代码，不需要修改。
        输入矩阵按**解压后的 SHA-256** 验证；CSV 和其 gzip 包均可使用。
        将来蛋白数据增加或 RNA 文件更新时，应更新快照和核查结果，不能直接沿用旧版本假装已重新匹配。
    ''')]
    c = code(f'''
        _EMBEDDED = {packed!r}
        _payload = json.loads(gzip.decompress(base64.b64decode(_EMBEDDED)))
        for _name, _data in _payload.items():
            (ASSETS / _name).write_bytes(base64.b64decode(_data))
        print('元数据快照已还原：', sorted(_payload))
    ''')
    c.metadata['cellView'] = 'form'
    cells.append(c)
    cells.append(code(CORE))
    cells.extend([md('''
        ## 3. 找到矩阵；需要时上传一次并保存到 Drive

        上传只接受本 notebook 对应的 CSV / CSV.GZ。已在 Drive 的文件会复制到 Colab 临时盘处理，
        避免直接在挂载盘上进行频繁读写。原文件不修改。
    '''), code('''
        try:
            SOURCE = resolve_input(INPUT_PATH, EXPECTED_FILENAME)
        except FileNotFoundError:
            from google.colab import files
            print('请选择：', EXPECTED_FILENAME, '或', EXPECTED_FILENAME + '.gz')
            uploaded = files.upload()
            candidates = [n for n in uploaded if Path(n).name in [EXPECTED_FILENAME, EXPECTED_FILENAME + '.gz']]
            if len(candidates) != 1:
                raise ValueError('请只选择对应的一份 CSV 或 CSV.GZ，不要同时上传两个版本。')
            name = candidates[0]
            SOURCE = BASE / 'inputs' / Path(name).name
            SOURCE.parent.mkdir(parents=True, exist_ok=True)
            incoming = WORK / Path(name).name
            incoming.write_bytes(uploaded[name])
            del uploaded
            if SOURCE.exists():
                if digest(SOURCE) != digest(incoming):
                    raise FileExistsError('Drive 中已有同名但不同内容文件；请更换输入路径。')
            else:
                shutil.copyfile(incoming, SOURCE)
            assert digest(SOURCE) == digest(incoming)
        LOCAL_INPUT = WORK / SOURCE.name
        if SOURCE.resolve() != LOCAL_INPUT.resolve():
            shutil.copyfile(SOURCE, LOCAL_INPUT)
        assert digest(SOURCE) == digest(LOCAL_INPUT)
        print('矩阵已就绪：', SOURCE.name, SOURCE.stat().st_size, 'bytes')
    '''), md('''
        ## 4. 核查、筛选并导出

        提取所有命中的剂量，不挑一个“最近剂量”。同名表达列保留独立位置 ID。
        QC 报告零值比例、非零基因数与全零标记；不擅自设阈值删样本。
        `coverage_by_proteome.csv` 包含全部五个蛋白组，零交集也保留。
    '''), code('''
        summary = extract(ACCESSION, LOCAL_INPUT, ASSETS, LOCAL_OUTPUT, write_h5ad=True)
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        display(pd.read_csv(LOCAL_OUTPUT / 'coverage_by_proteome.csv'))
        display(pd.read_csv(LOCAL_OUTPUT / 'condition_links.csv').head(12))
        display(pd.read_csv(LOCAL_OUTPUT / 'matched_rna_obs.csv').head())
    '''), md('''
        ## 5. 保存到 Google Drive，并核对完整性

        先在临时盘生成并验证 H5AD / NPZ，再逐文件复制到 Drive 并比较 SHA-256。
        只有全部成功后才写入 `COMPLETE.json`。中断后请重新从配置单元生成新 RUN_TAG；
        没有 COMPLETE 的目录仅为未完成输出，不作为正式结果。
    '''), code('''
        DESTINATION = publish_to_drive(LOCAL_OUTPUT, BASE, RUN_TAG)
        print('保存完成：', DESTINATION)
        print('完成标记：', DESTINATION / 'COMPLETE.json')
        display(pd.DataFrame([{'file': p.name, 'bytes': p.stat().st_size}
                              for p in sorted(DESTINATION.iterdir()) if p.is_file()]))
    '''), md('''
        ## 输出怎么使用

        | 文件 | 含义 |
        |---|---|
        | `matched_rna_with_controls.h5ad` | 样本 × 基因；X 为原尺度值；obs 为样本信息，var 为原基因 ID |
        | `matched_rna_expression.csv.gz` | 同一表达矩阵的压缩 CSV；首列为唯一 RNA 样本 ID |
        | `matched_rna_expression.npz` | X、sample_ids、gene_ids；不含 pickle |
        | `matched_rna_obs.csv` / `genes.csv` | 行与列说明；与矩阵顺序一致 |
        | `condition_links.csv` | 同细胞、同药、24 h 的跨研究条件联系；保留两侧剂量 |
        | `matched_protein_samples.csv` | 对应蛋白样本 ID；不包含大型蛋白矩阵 |
        | `rna_control_pools.csv` / `rna_control_candidates.csv` | 对照候选；没有自动生成配对或求均值 |
        | `protein_control_candidates.csv` | 同蛋白数据集、同细胞的 24 h 对照候选 |
        | `coverage_by_proteome.csv` | 五个蛋白组逐个报告匹配情况 |
        | `all_rna_columns_audit.csv` / `excluded_rna_columns.csv` | 原始全部列及每列纳入/排除原因 |
        | `sample_qc.csv` | 提取样本的基本 QC；不替代测序原始 QC |
        | `verified_drug_aliases.csv` | 盐型映射依据和 PubChem 链接 |
        | `summary.json` / `provenance.json` / `COMPLETE.json` | 数量、来源、版本与完整性记录 |

        **下游注意：**对照候选不是已确认的同批配对；请先补齐对照/批次关系再做差值。
        所有重复保留，训练/测试须按条件整体划分。不要将 RNA 重复与蛋白重复按编号强行一一对应。
        本轮不合并两个 GEO 数据集的不同尺度、不替换基因 ID、不做模型训练。
    ''')])
    report = ROOT / 'reports/rna24h-proteome-alignment-2026-11-12' / acc / 'summary.json'
    if report.exists():
        local = json.loads(report.read_text(encoding='utf-8'))
        cells.append(md('## 2026-11-12 本地真实文件验证记录\n\n以下结果已在本机验证。Drive 挂载与写入仍需你在 Colab 运行。'))
        c = code("# 历史本地验证快照；运行时请以第 4 节的 summary 为准。\nLOCAL_VALIDATION = " + repr(local) + "\nprint(json.dumps(LOCAL_VALIDATION, ensure_ascii=False, indent=2))")
        c.execution_count = 1
        c.outputs = [nbf.v4.new_output('stream', name='stdout', text=json.dumps(local, ensure_ascii=False, indent=2) + '\n')]
        cells.append(c)
    nb = nbf.v4.new_notebook(cells=cells, metadata={
        'colab': {'name': nbname},
        'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'},
        'language_info': {'name': 'python'},
        'geo24h': {'snapshot_date': '2026-11-12', 'core_sha256': hashlib.sha256(CORE.encode()).hexdigest()}})
    nbf.validate(nb)
    path = ROOT / 'colab' / nbname
    nbf.write(nb, path)
    print(path.name, path.stat().st_size)
