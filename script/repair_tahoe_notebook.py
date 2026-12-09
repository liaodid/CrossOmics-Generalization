"""Repair the downloaded Colab document; never touch remote data or the original file."""
from pathlib import Path
import copy,json,re,hashlib,sys
import nbformat

ROOT=Path(__file__).resolve().parents[1]
INTRO='''# 修复版：清理空白单元格并保留 Tahoe 断点

这份文件由你下载的 erro.ipynb 修复得到，原文件和原日志另行保留。删除了 289 个真实空白文本单元格，合并旧提取与新续跑入口；无法仅凭 ipynb 确定是谁触发了这些空白格的插入，也没有证据证明是 tqdm 或依赖冲突造成。

**恢复方式：**确认旧页面的提取已停止（日志已有“提取线程已停止”），再上传并运行此文件。同一 Drive 目录不能同时运行两个提取任务。新 notebook 需要依次建立挂载、配置和元数据变量；相同版本、范围和 checkpoint 目录下，索引及已完成分片会校验后复用，未完成分片重新处理。日志显示旧任务结束前完成 349 个分片、失败 0 个；实际可复用数量以 Drive 中的哈希校验为准。

已将读取预算设为 400 GB，提取并发设为 6（试用值，内存紧张或 429/失败增多时降回 3），并改用低频普通文本进度。目标仍是 HepG2/C3A、全部单药、原始版本、原输出路径；不重建数据范围。进度前段包含旧文件校验，不能立即用 ETA 判断提速效果。

不再强制覆盖 Colab 预装 pandas/requests/pyarrow；仅安装缺少的包。已有会话中的包冲突不会被此文件自动回滚。旧 HS578T 审计曾报告 13,232 项分片文件检查异常，需要查看 missing / hash_mismatch 明细，不能据此认定新 C3A 下载失败或旧汇总矩阵损坏。
'''

INSTALL='''# 保留当前 Colab 已有环境，只补装未安装的包。
import importlib.util
import importlib.metadata
import subprocess
import sys
needed = {
    'numpy': 'numpy>=1.26', 'pandas': 'pandas>=2.1', 'scipy': 'scipy>=1.12',
    'anndata': 'anndata>=0.12,<0.13', 'h5py': 'h5py>=3.11',
    'pyarrow': 'pyarrow>=23.0.1', 'requests': 'requests>=2.32', 'tqdm': 'tqdm>=4.67'
}
missing_packages = [requirement for module, requirement in needed.items()
                    if importlib.util.find_spec(module) is None]
if missing_packages:
    subprocess.check_call([sys.executable, '-m', 'pip', 'install', '--quiet',
                           '--upgrade-strategy', 'only-if-needed', *missing_packages])
print('当前环境版本：')
for package in needed:
    print(package, importlib.metadata.version(package))
'''

QUIET='''
# 恢复文档时采用普通文本进度；不操作 Colab 编辑器，也不创建任何文本单元格。
from tqdm import tqdm as TextProgress
import rna_expansion_common as common
class QuietProgress(TextProgress):
    def __init__(self, iterable=None, **kwargs):
        kwargs['mininterval'] = 5
        kwargs['miniters'] = 1
        kwargs['dynamic_ncols'] = True
        if iterable is None and kwargs.get('total') is None:
            kwargs['bar_format'] = '{desc}: {n_fmt}{unit} [已用 {elapsed}, {rate_fmt}]'
        super().__init__(iterable, **kwargs)
    def set_postfix(self, ordered_dict=None, refresh=True, **kwargs):
        return super().set_postfix(ordered_dict, refresh=False, **kwargs)
common.tqdm = QuietProgress
'''

RUN='''# 唯一的提取入口：保留原范围和 checkpoint，先校验复用已完成分片。
if estimated_gb > MAX_EXPRESSION_GB:
    raise RuntimeError('预计读取量超过阈值；请先核对 MAX_EXPRESSION_GB。')
if getattr(pipeline, '_network_bar', None) is not None:
    raise RuntimeError('旧任务仍未停止，请等提取线程退出后再运行。')
pipeline.EXTRACT_WORKERS = EXTRACT_WORKERS
print('运行标识：', pipeline.SCOPE, '；并发：', pipeline.EXTRACT_WORKERS)
print('先复核旧 checkpoint，随后继续未完成分片；不会跳过哈希验证。')
with pipeline.network_progress('Tahoe 提取阶段'):
    pipeline.run_extraction()
summary = pipeline.finish(protein, ASSETS, write_csv=WRITE_CSV)
if summary:
    print('完整结果：', summary.get('complete'), '；输出：', pipeline.OUT)
'''

def repair_notebook(original):
    nb=copy.deepcopy(original);cells=[];empty=[];removed=[];run_added=False
    report={'original_cells':len(nb.cells),'empty_markdown_removed':0,'removed_redundant_code':[],
            'root_cause_of_blank_insertion':'unknown; notebook has no editor event history'}
    for i,c in enumerate(nb.cells):
        s=c.source
        if c.cell_type=='markdown' and not s.strip():empty.append(i);continue
        if c.cell_type=='code':
            if s.startswith('MAX_EXPRESSION_GB = 400'):
                removed.append(i);continue
            if 'pipeline.run_extraction()' in s:
                if run_added:removed.append(i);continue
                c.source=RUN;run_added=True
            elif s.startswith('%pip '):c.source=INSTALL
            elif 'drive.mount(' in s:
                c.source=re.sub(r'^MAX_EXPRESSION_GB\s*=\s*\d+', 'MAX_EXPRESSION_GB = 400',s,flags=re.M)
                c.source=re.sub(r'^EXTRACT_WORKERS\s*=\s*\d+', 'EXTRACT_WORKERS = 6',c.source,flags=re.M)
            elif 'PAYLOAD = ' in s and 'class QuietProgress' not in s:c.source=s+QUIET
            elif 'import rna_expand_tahoe as pipeline' in s and 'pipeline.tqdm = QuietProgress' not in s:
                c.source=s.replace('import rna_expand_tahoe as pipeline','import rna_expand_tahoe as pipeline\npipeline.tqdm = QuietProgress')
                c.source+='''
import pandas as pd
detail_path = BASE/'audit_old_hs578t'/'old_checkpoint_errors.csv'
if detail_path.exists():
    detail = pd.read_csv(detail_path)
    if len(detail):
        print('旧 HS578T 分片审计明细（不等于新 C3A 下载错误）：')
        print(detail['error'].value_counts().to_string())
        display(detail.head(5))
'''
            c.outputs=[];c.execution_count=None
            for key in ['executionInfo','outputId','collapsed','scrolled']:c.metadata.pop(key,None)
        cells.append(c)
    if not any(c.cell_type=='markdown' and c.source.startswith('# 修复版：') for c in cells):
        cells.insert(0,nbformat.v4.new_markdown_cell(INTRO))
    nb.cells=cells;nb.metadata.pop('widgets',None)
    nb.metadata.setdefault('colab',{})['name']='tahoe_hepg2c3a_24h_hs578t_audit_drive_repaired.ipynb'
    report.update(empty_markdown_removed=len(empty),empty_positions_zero_based=empty,
                  removed_redundant_code=removed,final_cells=len(cells),execution_cells=sum(c.cell_type=='code' for c in cells))
    nbformat.validate(nb)
    for c in nb.cells:
        if c.cell_type=='code':compile(c.source,'repaired-notebook','exec')
    return nb,report

def main():
    source=ROOT/'colab/tahoe_hepg2c3a_24h_hs578t_audit_drive_erro.ipynb'
    dest=ROOT/'colab/tahoe_hepg2c3a_24h_hs578t_audit_drive_repaired.ipynb'
    original=nbformat.read(source,as_version=4);before=hashlib.sha256(source.read_bytes()).hexdigest()
    cleaned,report=repair_notebook(original);nbformat.write(cleaned,dest)
    assert hashlib.sha256(source.read_bytes()).hexdigest()==before
    report.update(source=str(source),source_sha256=before,repaired=str(dest),repaired_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
        saved_run_evidence={'completed_shards':349,'total_shards':3388,'failed_shards':0,'elapsed':'50:36',
                            'read_gib':32.775,'termination':'KeyboardInterrupt; worker shutdown confirmed',
                            'six_worker_resume_executed':False},
        old_HS578T_audit={'expected_files':13232,'part_errors':13232,'reason_breakdown_not_in_attachment':True})
    folder=ROOT/'reports/tahoe-notebook-repair-2026-11-12';folder.mkdir(parents=True,exist_ok=True)
    (folder/'diagnosis.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:report[k] for k in ['empty_markdown_removed','removed_redundant_code','final_cells','execution_cells','repaired']},ensure_ascii=False,indent=2))

if __name__=='__main__':main()
