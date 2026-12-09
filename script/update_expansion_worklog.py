"""Append verified expansion results to the user's existing weekly Markdown."""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1];REPORT=ROOT/'reports/perturbation-expansion-2026-11-22'
DATA=ROOT/'data/perturbation-expansion-2026-11-22'
DOC=ROOT/'outputs/weekly_report/硕士研究工作记录_第1至4周_截至2026-11-09.md'
NAMES={'task1_c3a':'任务一：Tahoe-C3A','task1_lincs_i':'任务一：LINCS-I','task1_lincs_ii':'任务一：LINCS-II','task3_hepg2':'任务三：HepG2'}
SEEDS=[20261120,20261121,20261122]

def main():
    runs={}
    for cohort in NAMES:
        for seed in SEEDS:
            p=REPORT/cohort/f'seed_{seed}'
            v=json.loads((p/'verification.json').read_text());assert v['passed']
            runs[cohort,seed]=(json.loads((p/'config.json').read_text()),json.loads((p/'metrics_summary.json').read_text())['test'])
    review=json.loads((REPORT/'review_record.json').read_text())
    assert review['status'].startswith('passed')
    lines=['','---','','### 6.12 11月22日补充：扩充数据已完成的Ridge实验','',
      '**本节为实际运行结果，区别于6.10的候选数量。** 已取得Tahoe-C3A和LINCS两期真实矩阵，完成源哈希、对照和数值核查；新增4个队列各跑3个固定划分，共12次主Ridge实验，并在相同划分和目标上分别训练“仅对照状态Ridge”作为消融比较。原任务一、二、三的历史结果保留。','',
      '不同来源分别训练和评分，没有把LINCS、计数型转录组及不同质谱平台直接拼成一个矩阵。下述总规模是已纳入的队列资源规模，不能称为同一个模型联合训练的规模，也不能将不同测试集上的成绩变化归因于“扩充带来的提升”。','',
      '#### 6.12.1 实际纳入与排除','',
      '| 新增队列 | 实际入模行 | 药物标签/化学身份与划分组 | 对照与目标 |',
      '|---|---:|---|---|',
      '| Tahoe-C3A | **1,288个条件** | 377标签、354结构身份、353指纹划分组 | 14个同板24 h对照池，共28孔；每轮预测2,000个基因 |',
      '| LINCS-I | **60,482个板内条件** | 6,756结构身份、6,744指纹划分组 | 实际使用214个DMSO池、3,057个对照实例；978个landmark基因 |',
      '| LINCS-II | **49,104个板内条件** | 1,723结构身份/指纹划分组 | 146个DMSO池、3,198个对照实例；978个landmark基因 |',
      '| HepG2质谱蛋白组 | **957个批次条件行**，对应160个药物条件 | 160标签、155指纹划分组 | 12个同批DMSO池、23个对照测量；每轮预测2,000个蛋白定量条目 |','',
      '**任务一规模：** 原sci-Plex3 1,011行与Tahoe-HS578T 87行保留；加C3A后，计数型队列合计 **2,386行、3个细胞背景**。再计入单独训练的两期LINCS，资源总量为 **111,972个模型行、8个细胞背景**；全部5个队列在当前编码下共有7,583个不同药物指纹。LINCS两期的完整指纹分组并集为7,456；这与前期按结构InChIKey统计的7,469不同。同一指纹的不同药物身份只在划分时归组，未因此当作同一生物学条件求平均。','',
      '8个实际训练背景为MCF7、HS578T、HepG2/C3A、BT20、HepG2、MCF10A、MDA-MB-231、SKBR3。6.10中包含GEO的13背景是更宽候选范围，本轮尚未将其余GEO队列纳入训练。两期LINCS共使用122,106个原处理实例，汇总成109,586个板内模型行；按细胞、结构、剂量和时间跨板去重仍只有31,219个名义条件，不能把11万行写成11万种独立扰动。','',
      '**任务三规模：** 原PTDS 1,380行＋HepG2 957行，已训练资源合计 **2,337个模型行**；按去仪器/批次分层的口径为 **1,271个名义条件**（1,111＋160），培养标签从18增至19，新增HepG2。前期估计新增160行是跨批次聚合口径，本轮为保持同批对照而保留957条批次测量行，并不是额外发现了957种药物条件。另保存160行跨批配对后聚合的敏感性数据视图，本轮未将其当成另一批独立样本追加训练。','',
      '**HSP90β已完成准备，但未进入模型。** 30个处理生物样本与15个对照整理为6个条件、3个对照池；恢复了源文件中以0占位的111,519个缺失位置，并验证observed_mask。NDNB1与NDNB1182剂量分别为1.1与0.35 µM，但未取得可靠的机器可读结构，不能生成已验证指纹。且仅2种药物不支持本轮未见药物训练/验证/测试三分，故不虚构药物特征或预测成绩。这6个条件不计入2,337行；MCF10A也尚未成为任务三新增训练背景。','',
      '**关键排除与变换：**','',
      '- C3A排除12个低细胞数处理孔、6个结构未解析处理孔，保留1,296个处理来源汇总为1,288条件；对照均≥30细胞。14个对照池每池2孔，池内全基因log归一化相关最低0.9847。原始计数求和后log1p(10,000×计数/库大小)。',
      '- LINCS-I排除605条结构未解析/不明确的处理实例；II保留50,975条处理实例。两期均仅纳入trt_cp、明确uM且正剂量的记录，使用原Level 3尺度，不再取log或做库大小归一化。',
      '- LINCS对照按同来源、细胞、板、24 h的唯一显式vehicle分配，实际全部为DMSO；untreated及未使用的H2O池不混入。处理记录本身没有独立溶剂字段，因此这是基于同板唯一vehicle的推断。**II仅能保证检测板匹配，不能宣称培养批次已匹配。**',
      '- HepG2排除155个QC测量、24个DFO阳性对照、1条药物身份不明记录，以及RedMix批次缺同批DMSO的12药/72个测量。正值取log2，0及非正值保守视作缺失；不能据此证明源文件全部正值都未经上游插补。',
      '- 本轮不纳入Basu作者插补队列、Sun的t0对照协议、PTDS其他时间与组合用药，以保持本轮新增队列的边界清楚。','',
      '#### 6.12.2 模型与划分','',
      '本轮输入的“未扰动状态”来自相同24 h终点的溶剂对照，作为未加药状态的参照，并非同一样本加药前实测的0 h表达。预测目标为处理表达减去匹配对照的变化量，最后加回对照得到处理后表达。','',
      '沿用对照表达加预测变化量的Ridge形式：128个训练集选择的对照特征、1,024维真实Morgan指纹、log10剂量及指纹×剂量交互。相同完整指纹必须属于同一划分组；该规则用于防止重复输入泄漏，不声称药物在生物学上等价。目标选择、输入中位数与标准化都只用训练集；目标缺失不插补，评价只用共同已观测位置。','',
      '固定种子仍为20261120、20261121、20261122；按药物组约60/20/20划分。每个模型各自用验证集选择α，不用测试集选参，也不选参后重拟合。新增“仅对照状态Ridge”不使用药物或剂量，仍使用同一目标、划分和掩码，独立在验证集选α。','',
      '| 主划分队列 | 训练/验证/测试行数 | 训练/验证/测试药物组 | 输出特征数 | Ridge α / 状态Ridge α |',
      '|---|---|---|---:|---|']
    for cohort,title in NAMES.items():
        c,_=runs[cohort,SEEDS[0]]
        lines.append(f"| {title} | "+'/'.join(str(c['split_counts'][k]) for k in ['train','validation','test'])+' | '+
            '/'.join(str(c['split_drugs'][k]) for k in ['train','validation','test'])+f" | {c['n_targets']} | {c['alpha']:g} / {c['state_only_alpha']:g} |")
    lines+=['','#### 6.12.3 主划分的独立测试结果','',
      'MSE按条件内已观测特征计算，再按药物组宏平均；相关为各条件跨特征的ΔPearson，先组内平均再取药物组中位数。表中“平均效应”使用按细胞系分别计算的训练平均效应；单细胞系队列等同全局平均。误差下降为负表示完整Ridge更差。','',
      '| 队列 | 不变预测MSE | 平均效应MSE | 仅状态Ridge MSE | 完整Ridge MSE | 相对平均效应下降 | 相对仅状态Ridge下降 | 完整Ridge Δ相关 |',
      '|---|---:|---:|---:|---:|---:|---:|---:|']
    for cohort,title in NAMES.items():
        _,m=runs[cohort,SEEDS[0]];r=m['ridge']
        lines.append(f"| {title} | {m['no_change']['macro_drug_delta_mse']:.6f} | {m['cell_mean_delta']['macro_drug_delta_mse']:.6f} | {m['state_only_ridge']['macro_drug_delta_mse']:.6f} | {r['macro_drug_delta_mse']:.6f} | {100*r['relative_mse_reduction_vs_cell_mean_delta']:.2f}% | {100*r['relative_mse_reduction_vs_state_only_ridge']:.2f}% | {r['median_drug_delta_pearson']:.4f} |")
    lines+=['','#### 6.12.4 三个划分的敏感性','',
      '| 队列 | 相对细胞系平均效应的MSE下降：三个种子 | 相对仅状态Ridge的MSE下降：三个种子 |',
      '|---|---|---|']
    for cohort,title in NAMES.items():
        values=[runs[cohort,s][1]['ridge'] for s in SEEDS]
        lines.append(f'| {title} | '+' / '.join(f"{100*v['relative_mse_reduction_vs_cell_mean_delta']:.2f}%" for v in values)+' | '+
            ' / '.join(f"{100*v['relative_mse_reduction_vs_state_only_ridge']:.2f}%" for v in values)+' |')
    lines+=['','这些是同一数据池上的划分敏感性，不是独立生物学重复的置信区间。不同来源的表达尺度、输出面板和测试集不同，不能直接比较其MSE绝对值，也不能把本次新队列分数与旧PTDS分数相减来证明扩充增益。','',
      '**解释时必须同时看状态消融。** C3A主划分完整Ridge优于平均效应，却不如仅状态Ridge；两期LINCS的三个种子也全部不如仅状态Ridge，第一期MSE约高7.73%–8.22%，第二期约高3.77%–3.92%。HepG2主划分完整Ridge优于两者，但第三个种子比仅状态Ridge差。这说明只与不变预测或均值比较不足以确认药物结构的额外贡献；不能因LINCS数据达十万行就宣称学到了稳定的药物特异性响应。样本量增大并不会自动消除对照、批次、药物覆盖和缺失模式的影响。','',
      '#### 6.12.5 复核、计算与后续边界','',
      '12次完整Ridge及其状态消融的保存预测均通过独立重建：原数据行对齐、同指纹不跨集合、训练中位数/标准化、目标变化量、Ridge正规方程及截距、训练均值比较对象、掩码、MSE/MAE和验证选参检查。C3A全部1,288条件从源H5计数独立复算；HepG2/HSP90逐条件重算；LINCS进行源哈希与轴顺序、全矩阵有限值、完整来源ID追踪及每期21条件均值抽查，未将抽查称作全量独立复算。','',
      '独立审查发现并在LINCS训练前修正了“相同无手性Morgan指纹使用不同结构ID分组”的问题，最终三种种子均无相同指纹跨集合。保留源结构及修正记录。Ridge原始/对偶求解一致性测试通过，当前审查无未解决的重要问题。','',
      '所有实验仍在本地CPU完成。较大队列采用分块累积特征维度的线性方程，避免构建数万样本之间的平方矩阵；设计矩阵使用磁盘映射。训练运行器记录的单轮时间如下，包含该轮数据准备、选参、评分与写出，不含远端下载和前期原始数据整理。','',
      '| 队列 | 三个种子运行时间（秒） |','|---|---|']
    for cohort,title in NAMES.items():lines.append(f'| {title} | '+' / '.join(f"{runs[cohort,s][0]['elapsed_seconds']:.2f}" for s in SEEDS)+' |')
    lines+=['','后续应优先检验：在固定来源、固定特征与固定测试集上增加训练药物是否有增益；使用独立来源或培养批次评价；补齐HSP90药物结构后再设计适合小药物面板的迁移/留细胞背景方案。本轮没有完成跨组学联合训练、跨来源统一模型或新细胞系泛化验证。','',
      '- [全部新增实验指标](D:/research/杭医所/CrossOmics-Generalization/reports/perturbation-expansion-2026-11-22/all_metrics.csv)、[三个划分的敏感性](D:/research/杭医所/CrossOmics-Generalization/reports/perturbation-expansion-2026-11-22/three_seed_sensitivity.csv)',
      '- [12轮配置与独立验证](D:/research/杭医所/CrossOmics-Generalization/reports/perturbation-expansion-2026-11-22/verified_runs.json)、[代码与数据准备审查](D:/research/杭医所/CrossOmics-Generalization/reports/perturbation-expansion-2026-11-22/review_record.json)',
      '- [C3A准备与源校验](D:/research/杭医所/CrossOmics-Generalization/data/perturbation-expansion-2026-11-22/task1_c3a/prep_summary.json)、[LINCS-I](D:/research/杭医所/CrossOmics-Generalization/data/perturbation-expansion-2026-11-22/task1_lincs_i/prep_summary.json)、[LINCS-II](D:/research/杭医所/CrossOmics-Generalization/data/perturbation-expansion-2026-11-22/task1_lincs_ii/prep_summary.json)',
      '- [HepG2准备与排除原因](D:/research/杭医所/CrossOmics-Generalization/data/perturbation-expansion-2026-11-22/task3_hepg2/prep_summary.json)、[HSP90已准备但未入模的原因](D:/research/杭医所/CrossOmics-Generalization/data/perturbation-expansion-2026-11-22/task3_hsp90/prep_summary.json)',
      '- [运行器](D:/research/杭医所/CrossOmics-Generalization/script/run_expansion_baseline.py)、[独立验证脚本](D:/research/杭医所/CrossOmics-Generalization/script/verify_expansion_baseline.py)及各队列目录下的样本、特征、模型与预测可用于复核。','']
    text=DOC.read_text(encoding='utf-8-sig')
    if '### 6.12 ' in text or '11月22日补充：扩充数据已完成的Ridge实验' in text:raise RuntimeError('Section already exists; update deliberately rather than append duplicate.')
    with DOC.open('a',encoding='utf-8') as stream:stream.write('\n'.join(lines))
    print('Appended 6.12 after checking all 12 verification manifests.')

if __name__=='__main__':main()
