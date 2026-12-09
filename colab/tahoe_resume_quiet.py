# 用于已有 Tahoe 会话：先停止当前提取，等“提取线程已停止”后，替换第 5 节代码并运行。
# 不重置运行时，不改 BASE / 匹配范围 / SAVE_SINGLE_CELL，不重新执行 prepare。
from tqdm import tqdm as TextProgress
import rna_expansion_common as common

required = ['pipeline', 'protein', 'ASSETS', 'WRITE_CSV', 'estimated_gb', 'MAX_EXPRESSION_GB']
missing = [name for name in required if name not in globals()]
if missing:
    raise RuntimeError('会话变量缺失，须先恢复配置、元数据和索引：' + ', '.join(missing))
if getattr(pipeline, '_network_bar', None) is not None:
    raise RuntimeError('旧任务仍未停止；等待“提取线程已停止”后再运行本单元格。')
if estimated_gb > MAX_EXPRESSION_GB:
    raise RuntimeError('预计读取量仍超过阈值，请先调整 MAX_EXPRESSION_GB。')
if not all(hasattr(pipeline, name) for name in ['SCOPE', 'WORK', 'plans', 'target_keys']):
    raise RuntimeError('原提取计划不存在，请先恢复元数据与索引。')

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

# 使用普通文本进度，减少 widget 刷新；不声称这能修复来源尚未查明的空白文本单元格。
common.tqdm = QuietProgress
pipeline.tqdm = QuietProgress
pipeline.EXTRACT_WORKERS = 6  # 试用值；内存紧张、429 或失败增多时降回 3

print('保持原提取范围和断点：', pipeline.SCOPE)
print('先校验并复用已完成分片；新提取并发：', pipeline.EXTRACT_WORKERS)
print('最初包含缓存校验，需等待开始读取新分片后再比较速度。')
with pipeline.network_progress('Tahoe 提取阶段'):
    pipeline.run_extraction()
summary = pipeline.finish(protein, ASSETS, write_csv=WRITE_CSV)
if summary:
    print('完整结果：', summary.get('complete'), '；输出：', pipeline.OUT)
