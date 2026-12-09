# 将本文件全部内容粘贴到旧 LINCS notebook 的最后一个代码单元格。
# 仅在没有运行中的单元格时执行；保持前面配置不变，先前的变量须仍然存在。
import json
from contextlib import contextmanager
from tqdm.auto import tqdm

required = ['pipeline', 'BASE', 'PHASES', 'prepared', 'SCRATCH',
            'EXISTING_GCTX', 'LANDMARKS_ONLY', 'WRITE_CSV',
            'DELETE_LOCAL_GCTX_AFTER_SUCCESS', 'atomic_json']
missing = [name for name in required if name not in globals()]
if missing:
    raise RuntimeError('会话变量缺失，请先重新运行安装、挂载、配置和元数据单元格：' + ', '.join(missing))

original_get = pipeline.SESSION.get

@contextmanager
def get_with_progress(url, *args, **kwargs):
    with original_get(url, *args, **kwargs) as response:
        if '.gctx.gz' in str(url):
            total = int(response.headers.get('Content-Length', 0)) or None
            response.raw.decode_content = False
            print('下载条统计压缩文件字节，同时解压；100% 后仍需校验、提取和保存。', flush=True)
            with tqdm.wrapattr(response.raw, 'read', total=total,
                               desc='LINCS 下载', mininterval=1) as stream:
                response.raw = stream
                yield response
        else:
            yield response

summaries = {}
try:
    # 新版已有原生进度条，避免重复显示；旧版临时添加，不改磁盘中的模块。
    if not hasattr(pipeline, 'byte_progress'):
        pipeline.SESSION.get = get_with_progress
    for phase in PHASES:
        out = BASE / 'results' / phase
        marker = out / 'COMPLETE.json'
        if marker.exists():
            saved = json.loads(marker.read_text(encoding='utf-8'))
            files = ['expression.h5ad', 'expression.npz', 'samples.csv', 'genes.csv']
            if saved.get('complete') is True and all((out / name).is_file() for name in files):
                summaries[phase] = saved
                print(f'跳过 {phase}：已有完成记录与主要输出文件，{saved.get("n_samples")} 样本 × {saved.get("n_genes")} 基因。')
                continue
            raise RuntimeError(f'{phase} 完成记录或输出文件不一致，请先检查 {out}，本单元格不自动覆盖。')
        print('处理尚未完成的一期：', phase, flush=True)
        obs, genes = prepared[phase]
        summaries[phase] = pipeline.run_phase(
            phase, obs, genes, BASE, SCRATCH,
            existing=EXISTING_GCTX.get(phase), landmarks=LANDMARKS_ONLY,
            write_csv=WRITE_CSV, delete_download=DELETE_LOCAL_GCTX_AFTER_SUCCESS)
        print(phase, summaries[phase]['n_samples'], '样本 ×',
              summaries[phase]['n_genes'], '基因；完整：', summaries[phase]['complete'])
    atomic_json(BASE / 'run_summary.json', summaries)
finally:
    pipeline.SESSION.get = original_get
