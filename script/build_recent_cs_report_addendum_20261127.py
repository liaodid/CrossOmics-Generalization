"""Add two literature slides to the existing report without overwriting it."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
base = ROOT / 'script/build_recent_cs_report_20261127.py'
source = base.read_text(encoding='utf-8')

def replace_once(old, new):
    global source
    assert source.count(old) == 1, (old, source.count(old))
    source = source.replace(old, new, 1)

replace_once("近期工作汇报_计算机方向_20261127.pdf", "近期工作汇报_计算机方向_20261127_增补版.pdf")
replace_once("QA=ROOT/'tmp/pdfs/recent_cs_20261127'", "QA=ROOT/'tmp/pdfs/recent_cs_addendum_20261127'")
replace_once("txt(f'{n} / 12'", "txt(f'{n} / 14'")
replace_once("assert len(reader.pages)==12", "assert len(reader.pages)==14")
replace_once("{'pages':12", "{'pages':14")
for old, new in [(12, 14), (11, 13), (10, 12), (9, 11)]:
    replace_once(f'\nstart({old},', f'\nstart({new},')

addition = '''# 9. TabPFN: explain the source of small-data performance, not a new result.
start(9,'TabPFN：小样本预测为什么可行',
      '核心想法：先在大量模拟题上学会解题，再根据当前数据中的例子作预测。',
      '来源：Hollmann et al., Nature 637, 319–326 (2025)，Fig. 1、Methods；<link href="https://doi.org/10.1038/s41586-024-08328-6" color="#647994">doi:10.1038/s41586-024-08328-6</link>',
      tag='文献启发 · 后续候选')
table(['三个步骤','通俗理解'],[
    ['01  预先练习','生成大量不同规律的合成表格，遮住部分答案；训练 Transformer 学会补答案。'],
    ['02  提供真实例题','把当前任务中少量已知的“特征＋结果”一起输入，作为模型判断的上下文。'],
    ['03  预测新样本','输入待测样本的特征，预测数值或类别；通常无需针对这个新任务更新模型权重。'],
],[186,678],y=151,size=16,rowh=[38,57,57,62])
txt('对我们的启发',48,384,146,17,TEAL,True,maxh=27)
txt('后续可试：低维基础组学＋药物／剂量 → 单个候选蛋白的 Δ 响应；<br/>比较加入预测组学前后。降维只用训练集拟合，目前尚未开展。',207,377,705,15.5,maxh=55,leading=23)
bottom('论文验证范围：至 1 万样本、500 特征；小样本优势来自预训练，仍需真实标签。');done()

# 10. VCC 2026: distinguish reference transfer from our drug/protein task.
start(10,'虚拟细胞挑战赛：把已有响应迁移到新细胞',
      '2026 年任务：基础 RNA＋敲低靶基因 → 处理后 RNA；多数靶点在其他细胞已有扰动数据。',
      '来源：<link href="https://arcinstitute.org/news/virtual-cell-challenge-2026-wrap-up" color="#647994">Arc 官方结果（2026-11-19）</link>；<link href="https://github.com/Illumina/CellularAI/blob/main/docs/method.md" color="#647994">CellularAI 方法</link>；<link href="https://github.com/ArcInstitute/cell-eval2" color="#647994">cell-eval2</link>；<link href="https://github.com/ArcInstitute/state" color="#647994">State 官方仓库</link>（核验至 11/27）。',
      tag='文献启发 · 后续候选')
table(['排名与模型','综合分','核心做法'],[
    ['1  CellularAI','0.4399','按相似性与可靠性汇总效应，再用 SVD＋Ridge 修正'],
    ['2  FlowState','0.3348','整合公开响应数据，分别预测排序、方向和幅度'],
    ['3  X-Cell Transfer','0.3263','结合扩散模型、参考响应迁移与统计校准'],
],[236,105,523],y=150,size=15,rowh=[36,43,43,43])
txt('分数以均值响应基线与实验重复为参照归一化；0.4399 不等于 43.99% 准确率。',49,322,862,13.5,MUTED,maxh=22)
txt('比赛的贡献与结论',48,358,410,18,NAVY,True,maxh=29)
txt('建立跨细胞评测，同时看误差、方向与差异基因。<br/>参考响应迁移很强，细胞特异性响应仍难预测。',48,391,410,15,maxh=50,leading=22)
txt('我们可以借用什么',502,358,410,18,TEAL,True,maxh=29)
txt('新细胞／已见药物：增加同药响应迁移基线。<br/>State 有药物 RNA 权重，可作后续 RNA 对照。',502,391,410,15,maxh=50,leading=22)
bottom('当前继续完成 chemCPA 消融；比赛成绩不能直接证明药物或蛋白预测有效。',True);done()

'''
marker = '# 9. Architecture, clean branch diagram.'
replace_once(marker, addition + marker)
replace_once("'17 个','运行中'", "'17 个','TabPFN','CellularAI','0.4399','少量已知','目前尚未开展','运行中'")

exec(compile(source, str(base), 'exec'))
