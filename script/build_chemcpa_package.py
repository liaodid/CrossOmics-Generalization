"""Create a portable, checksummed Windows 5090 experiment package."""
from pathlib import Path
import shutil,json,hashlib,zipfile,subprocess
ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'output/chemcpa-crossomics-5090-20261126'
DEST.mkdir(parents=True,exist_ok=True)
for name in ['chemcpa_crossomics.py','test_chemcpa_crossomics.py']:
    (DEST/'script').mkdir(exist_ok=True);shutil.copy2(ROOT/'script'/name,DEST/'script'/name)
shutil.copytree(ROOT/'data/chemcpa-crossomics-2026-11-26',DEST/'data/chemcpa-crossomics-2026-11-26',dirs_exist_ok=True)
shutil.copytree(ROOT/'baseline/chemcpa-upstream',DEST/'baseline/chemcpa-upstream',dirs_exist_ok=True,ignore=shutil.ignore_patterns('.git','__pycache__','*.pyc'))
commit=subprocess.check_output(['git','-C',str(ROOT/'baseline/chemcpa-upstream'),'rev-parse','HEAD'],text=True).strip()
(DEST/'UPSTREAM.txt').write_text('https://github.com/theislab/chemCPA\ncommit: '+commit+'\nLicense: baseline/chemcpa-upstream/LICENSE\nBorrowed unmodified classes: MLP and GeneralizedSigmoid from chemCPA/model.py.\nOur response model is a derived baseline, not the original full chemCPA training procedure.\n',encoding='utf-8')
shutil.copy2(ROOT/'reports/chemcpa-crossomics-2026-11-26/verification.json',DEST/'cpu_smoke_verification.json')
(DEST/'requirements.txt').write_text('numpy==2.3.5\npandas==3.0.1\n',encoding='utf-8')
(DEST/'setup_5090.ps1').write_text('''$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
py -3.12 -m venv .venv
if ($LASTEXITCODE -ne 0) { throw 'Install 64-bit Python 3.12 with the py launcher first.' }
$taskPython = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
& $taskPython -m pip install --upgrade pip
if ($LASTEXITCODE -ne 0) { throw 'pip setup failed' }
& $taskPython -m pip install torch==2.7.1 --index-url https://download.pytorch.org/whl/cu128
if ($LASTEXITCODE -ne 0) { throw 'PyTorch CUDA install failed' }
& $taskPython -m pip install -r requirements.txt
if ($LASTEXITCODE -ne 0) { throw 'Dependencies failed' }
& $taskPython verify_package.py
if ($LASTEXITCODE -ne 0) { throw 'Package integrity failed' }
& $taskPython check_gpu.py
if ($LASTEXITCODE -ne 0) { throw 'GPU check failed; check NVIDIA driver and PyTorch installation.' }
& $taskPython script/test_chemcpa_crossomics.py
if ($LASTEXITCODE -ne 0) { throw 'Tests failed' }
& $taskPython -m pip freeze | Out-File environment_installed.txt -Encoding utf8
Write-Host 'Environment ready. Run run_smoke_5090.ps1 next.'
''',encoding='utf-8')
for kind,epochs,seeds in [('smoke',3,'20261126'),('full',200,'20261126 20261127 20261128')]:
    (DEST/f'run_{kind}_5090.ps1').write_text(f'''$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$taskPython = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
& $taskPython verify_package.py
if ($LASTEXITCODE -ne 0) {{ throw 'Package integrity failed' }}
& $taskPython check_gpu.py
if ($LASTEXITCODE -ne 0) {{ throw 'CUDA check failed' }}
$taskRun = 'reports/{kind}_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
New-Item -ItemType Directory -Path $taskRun | Out-Null
Start-Transcript -Path (Join-Path $taskRun 'console.log')
try {{
    & $taskPython -u script/chemcpa_crossomics.py run --device cuda --epochs {epochs} --seeds {seeds} --out $taskRun
    if ($LASTEXITCODE -ne 0) {{ throw 'Primary experiment failed' }}
    & $taskPython -u script/chemcpa_crossomics.py run --device cuda --epochs {epochs} --seeds {seeds} --arm rna --protocol pool_holdout --out $taskRun
    if ($LASTEXITCODE -ne 0) {{ throw 'Pool holdout experiment failed' }}
    Write-Host "Completed: $taskRun"
}} finally {{ Stop-Transcript }}
''',encoding='utf-8')
(DEST/'check_gpu.py').write_text('''import json, torch
from pathlib import Path
assert torch.cuda.is_available(), 'CUDA is unavailable'
device=torch.cuda.get_device_name(0)
x=torch.randn(128,128,device='cuda',requires_grad=True)
(x@x).square().mean().backward()
torch.cuda.synchronize()
assert torch.isfinite(x.grad).all()
report={'device':device,'torch':torch.__version__,'cuda':torch.version.cuda,'capability':torch.cuda.get_device_capability(0),'architectures':torch.cuda.get_arch_list(),'backward_pass':True}
print(json.dumps(report,indent=2))
Path('gpu_check.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
''',encoding='utf-8')
(DEST/'verify_package.py').write_text('''import hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parent
manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
for name,digest in manifest.items():
    path=root/name
    assert path.is_file(), f'Missing: {name}'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest, f'Checksum mismatch: {name}'
print(f'Verified {len(manifest)} files')
''',encoding='utf-8')
(DEST/'README_先读我.txt').write_text('''跨组学扰动实验包（2026-11-26）

一、在5090电脑运行
1. 将整个ZIP复制过去并解压，例如 D:\\experiments\\chemcpa-crossomics-5090-20261126。
2. 安装64位Python 3.12（安装时保留Python Launcher/py）；安装支持RTX 5090的NVIDIA驱动。
3. 打开PowerShell，cd到解压目录，依次运行：
   powershell -ExecutionPolicy Bypass -File .\\setup_5090.ps1
   powershell -ExecutionPolicy Bypass -File .\\run_smoke_5090.ps1
   powershell -ExecutionPolicy Bypass -File .\\run_full_5090.ps1
ExecutionPolicy仅作用于此次启动的进程，不改机器永久设置。脚本任一步报错即停止。
首次安装需联网下载PyTorch CUDA轮子和依赖；包不是离线环境包。训练数据和代码已包含，训练无需连接原电脑、Google Drive或在线日志服务。
无需安装完整CUDA Toolkit，使用PyTorch自带CUDA运行时。环境为Python3.12、torch2.7.1/cu128、numpy2.3.5、pandas3.0.1。
官方安装依据：https://pytorch.org/get-started/previous-versions/ （2.7.1 Windows CUDA12.8）
本机CPU冒烟使用torch2.15.0+cpu；5090指定环境仍需通过随包GPU反向传播与全流程冒烟检验。
不在包内运行prepare：已提供prepared数据；该命令重建需要原始项目的大矩阵。

二、实验内容
RNA方向：sci-Plex3 MCF7 24h，1011个条件，1024基础RNA输入、256预测基础蛋白、2000 RNA响应目标。
蛋白方向：PTDS单药24h，1380个条件，512基础蛋白输入、256预测基础RNA。
主蛋白面板331个，另加Nature Fig4a预指定20候选中训练观测覆盖>=30%且有变化的蛋白（本包17个），单独输出指标。
基础翻译器：沿用ProCan划分577训练/145验证/181测试；17个PTDS相关细胞身份不用于翻译器训练或选参。
所有输入都来自无药控制状态。24h time-matched vehicle/control不声称是实测0h。
跨平台输入在固定共同面板内转为样本内排名；预测辅助组学为标准化相对表示，不是校准的绝对浓度。

三、对照与运行预算
每个方向：仅状态state_only、单组学single、容量匹配capacity、真实跨组学cross、打乱基础配对shuffled；另输出不变预测和训练均值。
capacity/cross/shuffled下游模型参数完全相同。capacity第二分支只获得原始输入的固定随机投影，用于排除容量增加。
shuffled在ProCan训练和验证集合各自打乱配对，用相同预算训练，检验真实跨组学对应的作用。
三种固定初始化种子20261126/27/28；同一药物划分20261120。种子不是三份独立数据。
每模型最多200轮，验证集20轮无改善早停，batch64，AdamW lr0.001 weight_decay0.0001。
采用chemCPA官方MLP、GeneralizedSigmoid(logsigm)，自建门控双分支与残差响应头；没有完整复现chemCPA对抗解耦训练，不能命名为原版chemCPA成绩。
RNA另做药物与control_pool联合留出，重新在联合训练集筛选目标。PTDS仪器池不是生物批次，不伪称同批次外推。
蛋白侧剂量字段只有数值10，单位在原样本表不明确；只在本队列使用，不能声称剂量外推。

四、评估标准与理由
主指标：delta MSE。先对每条件已观测主面板目标算均方误差，再在药物内平均，最后对药物等权平均。
理由：绝对表达相关容易由基础表达主导；药物等权避免重复多或剂量多的药物支配结果。RNA与蛋白的MSE量纲不同，不直接横比数值。
核心对比：cross对single、capacity、shuffled。以三个种子的平均逐药物误差做2000次配对药物bootstrap，输出相对MSE下降和95%区间。
支持增益应至少同时优于single和capacity，且区间下界>0；还要检查shuffled、仅状态、RNA留池敏感性和逐目标结果。只在某个种子获胜不作稳定增益结论。
次指标：delta MAE、delta Pearson、非零观测变化的方向准确率；方向正确不是差异显著性。
Nature候选是次要探索面板：按训练可观测比例筛选，测试缺失标签不插补、不挑表现好的蛋白，输出每蛋白训练/验证/测试观测数和误差。
翻译器另在ProCan181测试身份报告标准化误差、训练均值参照与逐特征误差。不能用好看的扰动分数代替翻译器可靠性。
所有归一化参数、特征选择和早停只用各协议训练/验证集合。原来的药物测试划分已被历史实验查看，本实验属于探索性增益比较，不是全新确认性验证。
RNA首轮只有MCF7，不能声称跨细胞系泛化；ProCan跨实验身份配对，不能声称同一培养样本配对。
PTDS部分输入蛋白缺失，排名填0等同中位排名；覆盖率见preparation.json，此处理存在偏移风险。
本包不宣称预测组学带来独立实测信息，检验的是外部配对数据学到的先验表示。

五、看哪里、发回什么
每次启动创建独立reports/full_时间戳，已有结果不覆盖；中断后重新运行会建立新目录，不自动断点续训。
每条路线 comparison.json：跨组学相对对照的误差降低与区间。
seed_*/metrics.json：模型参数、最佳轮次、主MSE。
seed_*/*_test_drugs.csv：逐药物主面板指标；*_per_target.csv：逐目标指标与观测数。
seed_*/test_predictions.npz：测试真值变化、控制状态与预测，支持复算。
*_history.json、*.pt：验证轨迹与模型；preprocessing.npz：缩放参数。
smoke目录仅检验流程，3轮结果不作生物学结论。
完成后压缩reports/full_时间戳目录，并带上gpu_check.json、environment_installed.txt发回即可。
上游MIT许可证保留于baseline/chemcpa-upstream/LICENSE；数据仍遵循各原研究学术使用条件。
''',encoding='utf-8')
files={p.relative_to(DEST).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(DEST.rglob('*')) if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
(DEST/'manifest.json').write_text(json.dumps(files,indent=2),encoding='utf-8')
zip_path=DEST.with_suffix('.zip')
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(DEST.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts:z.write(p,Path(DEST.name)/p.relative_to(DEST))
with zipfile.ZipFile(zip_path,'r') as z:
    assert z.testzip() is None
print(json.dumps({'folder':str(DEST),'zip':str(zip_path),'bytes':zip_path.stat().st_size,'sha256':hashlib.sha256(zip_path.read_bytes()).hexdigest(),'files':len(files)}))
