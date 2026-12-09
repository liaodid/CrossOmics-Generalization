"""Append verified control and block-Ridge findings to the original worklog."""
from pathlib import Path
import json,re,hashlib,argparse
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'reports/control-diagnostics-2026-11-22';DOC=ROOT/'outputs/weekly_report/硕士研究工作记录_第1至4周_截至2026-11-09.md'
N={'task1_c3a':'C3A','task1_lincs_i':'LINCS-I','task1_lincs_ii':'LINCS-II'};SEEDS=[20261120,20261121,20261122]
def load(c,p):return json.loads((R/c/p/'summary.json').read_text(encoding='utf-8'))

def render(section):
    lines=['','---','',f'### {section} 11月22日补充：对照、批次与药物信息的诊断','',
    '**目的：** 解释为什么加入药物信息的旧Ridge不如仅状态Ridge。先检查对照池/实验板，再拆分对照重复，最后分别正则化状态和药物，并补充分细胞系拟合。原6.12结果保留；没有重新下载、删除或改变原始数据。','',
    '**本轮结论：** 分别正则化后，三个队列在原来的三个划分中都优于旧Ridge，但相对仅状态模型的收益较小。C3A仅状态模型几乎等同于实验板平均响应；LINCS也表现出明显的实验背景依赖。没有发现新的样本错配证据，但这不等于证明批次匹配和生物学重复已充分。','',
    f'#### {section}.1 原划分下：仅状态模型究竟超过了什么','',
    '仍按未见药物分组；主划分为20261120，目标面板、训练标准化和测试样本与6.12完全一致。新增“池均值”：只用训练药物，先组内平均、再等权平均，估计各对照池的平均变化量；未知池退回训练细胞系均值。三个队列所有测试池都曾出现在训练中。这是“已见实验背景中的新药物”评估，不是新实验板泛化。','',
    '| 队列 | 对照池数 | 细胞系均值MSE | 对照池均值MSE | 仅状态Ridge MSE |','|---|---:|---:|---:|---:|']
    for c,title in N.items():
        d=load(c,'original_20261120');m=d['models'];s=pd.read_csv(R/c/'original_20261120/splits.csv')
        lines.append(f"| {title} | {s.control_pool.nunique()} | {m['cell_mean']['mse']:.6f} | {m['pool_mean']['mse']:.6f} | {m['state']['mse']:.6f} |")
    lines+=['','C3A只有14套对照输入，其状态模型在原划分下几乎复现板平均响应。LINCS-I的池均值甚至优于状态模型和新分组Ridge。池均值可能包含技术批次、培养状态及板内药物组成差异，不能全部解释为技术误差，也不能将它解释为药物特异性预测。','',
    f'#### {section}.2 未见药物且未见对照池','',
    '在每个细胞背景内，用固定种子把对照池约60/20/20划分，再与原药物划分取交集；两种标签冲突的记录舍弃并另存。训练、验证、测试既不共享药物组，也不共享对照池。输出面板、状态特征和标准化全部按保留训练集重新选择。LINCS-II仍只能称为检测板留出，不能称为已验证培养批次留出。','',
    '| 队列 | 训练/验证/测试行 | 测试池数 | 细胞系均值MSE | 仅状态MSE | 普通Ridge MSE | 分组Ridge MSE |','|---|---|---:|---:|---:|---:|---:|']
    for c,title in N.items():
        d=load(c,'pool_holdout_20261120');m=d['models'];s=pd.read_csv(R/c/'pool_holdout_20261120/splits.csv');cnt='/'.join(str(d['counts'][k]) for k in ['train','validation','test'])
        lines.append(f"| {title} | {cnt} | {s[s.split.eq('test')].control_pool.nunique()} | {m['cell_mean']['mse']:.6f} | {m['state']['mse']:.6f} | {m['ordinary']['mse']:.6f} | {m['block']['mse']:.6f} |")
    lines+=['','这组结果中状态模型相对细胞系均值的优势缩小，支持其原有优势依赖实验背景的判断。但该协议同时改变了训练规模、测试样本和C3A目标面板，因此不能将前后MSE差直接当成批次效应大小或证明数据泄漏。C3A本轮仅64条测试记录、3个测试池，尤其需要更多独立批次确认。分组模型的验证集最优选择不保证测试集一定最好；C3A、LINCS-II留池结果也体现了这一点。','',
    f'#### {section}.3 把输入与目标的对照分开','',
    '逐池从原矩阵读取对照，按固定随机种子拆成不重叠A/B两半；C3A每半仅1个对照孔，LINCS为实例半分。核对两半并集重建的原池表达，保存来源行号，并交换A/B。C3A各半分别按计数库大小归一化；LINCS保留原Level 3尺度。来源不重叠不等于已确认生物学独立，减半本身也会增加测量噪声。','',
    '共运行3队列×2种划分背景×2种输入方向×2种目标对照=24个状态模型设置。每个背景使用其原训练集所选的固定面板，分别在验证集选择α。共享池背景下，池均值误差不随固定对照替换改变，是因为测试与训练均值中的同一对照被代数消去，不能据此说对照噪声很小。','',
    '下表只列更有辨别力的“留池且留药”结果，并**固定目标对照**比较输入是否使用另一半，避免把两个不同目标的绝对误差直接混为一谈。','',
    '| 队列 | 目标减A：输入A / 输入B的MSE | 目标减B：输入B / 输入A的MSE |','|---|---|---|']
    for c,title in N.items():
        def m(k):return load(c,f'pool_controls_{k}_20261120')['models']['state']['mse']
        lines.append(f"| {title} | {m('A_shared'):.6f} / {m('B_disjoint'):.6f} | {m('B_shared'):.6f} / {m('A_disjoint'):.6f} |")
    lines+=['','C3A两个方向不一致；LINCS两个方向的独立对照输入误差略高，但差异较小。本轮无法证明“共享对照噪声”是旧Ridge落后的主要原因，也不能排除其存在。A/B只是一次固定半分的两种方向，不是两次独立重复实验。','',
    f'#### {section}.4 状态与药物分别正则化','',
    '目标函数改为：预测残差平方和＋λ状态×状态系数平方和＋λ药物×药物/剂量/交互系数平方和，截距不惩罚。状态α为0.1至100,000的7点网格；药物α为1、100、10,000、1,000,000、100,000,000。另纳入“仅状态”极限及原普通Ridge候选，按验证集药物宏平均MSE选择；不使用测试成绩选参，不在验证后重拟合。','',
    '原三个种子的输入、目标和测试集不变，因此下面可直接与6.12比较；其测试结果此前已查看过，属于探索性改进，最终确认仍需要新的外层划分或独立批次。','',
    '| 队列 | 旧Ridge MSE | 仅状态MSE | 新分组Ridge MSE | 比旧模型下降 | 比仅状态下降 | λ状态 / λ药物 |','|---|---:|---:|---:|---:|---:|---|']
    for c,title in N.items():
        m=load(c,'original_20261120')['models'];b=m['block'];lines.append(f"| {title} | {m['ordinary']['mse']:.6f} | {m['state']['mse']:.6f} | {b['mse']:.6f} | {100*(1-b['mse']/m['ordinary']['mse']):.2f}% | {100*(1-b['mse']/m['state']['mse']):.2f}% | {b['state_alpha']:g} / {b['drug_alpha']:g} |")
    lines+=['','| 队列 | 三种子：比旧Ridge下降 | 三种子：比仅状态下降 |','|---|---|---|']
    for c,title in N.items():
        ms=[load(c,f'original_{seed}')['models'] for seed in SEEDS]
        lines.append(f'| {title} | '+' / '.join(f"{100*(1-m['block']['mse']/m['ordinary']['mse']):.2f}%" for m in ms)+' | '+' / '.join(f"{100*(1-m['block']['mse']/m['state']['mse']):.2f}%" for m in ms)+' |')
    lines+=['','三队列主划分均选择药物α=1,000,000，状态α仅1或10。结果支持“统一正则化会牺牲状态拟合”是原模型落后的一个重要机制：允许状态保留、药物强收缩后，主要追回了原先丢失的状态预测能力。新模型相对仅状态虽有小幅增益，但不能把相对旧模型的较大改善全部算作新学到的药物效应。未计算独立实验置信区间，三个种子不等于三份独立数据。','',
    f'#### {section}.5 响应可靠性及细胞背景补充诊断','',
    '按细胞、药物标签、剂量、24 h配对不同池的同名义条件，计算跨特征的变化量Pearson；先对每个名义条件内的配对求平均，再取条件中位数，避免重复多的参照药物支配汇总。不以这些测试标签衍生的质量分数筛掉测试样本。','',
    '| 队列 | 跨池配对数 | 涉及名义条件数 | 条件平均Δ相关的中位数 |','|---|---:|---:|---:|']
    for c,title in N.items():
        d=pd.read_csv(R/c/'split_controls/cross_pool_repeated_conditions.csv');v=d.groupby(['cell','drug','dose']).delta_pearson.mean();lines.append(f'| {title} | {len(d):,} | {len(v):,} | {v.median():.4f} |')
    lines+=['','LINCS的跨池重复变化一致性偏低，提示批次差异、弱响应或测量噪声可能限制可学习信号；这里无法分解三者贡献。上述配对不是独立生物学样本数，只有存在重复条件的子集可评价；相关性也不是预测准确率上限。','',
    '进一步在LINCS主划分内按7个细胞系分别拟合普通Ridge与仅状态Ridge，保留原训练所选输入/目标及未见药物划分，每个细胞系单独验证选α。这相当于允许状态和药物系数随细胞系变化，但不能外推新细胞系。','',
    '| 队列 | 池化仅状态MSE | 分细胞仅状态MSE | 池化普通Ridge MSE | 分细胞普通Ridge MSE |','|---|---:|---:|---:|---:|']
    for c in ['task1_lincs_i','task1_lincs_ii']:
        d=json.loads((R/c/'cellwise_20261120/cellwise_summary.json').read_text(encoding='utf-8'));m=load(c,'original_20261120')['models'];v=d['models'];lines.append(f"| {N[c]} | {m['state']['mse']:.6f} | {v['cellwise_state']['mse']:.6f} | {m['ordinary']['mse']:.6f} | {v['cellwise_ordinary']['mse']:.6f} |")
    lines+=['','两期分细胞普通Ridge都只小幅改善，仍明显不如相应的分细胞仅状态Ridge，故本轮未支持“只要分开细胞背景就能解决药物建模问题”。分细胞实验同时改变了可共享的训练信息和每个模型的样本量，因此其变化不能单独归因于药物×细胞交互。本轮是诊断，不据测试结果挑选最终模型。','',
    f'#### {section}.6 可向导师汇报的判断与下一步','',
    '**汇报表述：** 旧Ridge不如仅状态模型，不等于药物无效。分组正则化修复了部分建模限制，但新增药物信息的净收益仍小；仅状态模型的优势与已见实验背景密切相关，LINCS跨池响应一致性也偏低。现有证据尚不足以认定某一种对照匹配错误是主因。','',
    '后续优先固定新的外层测试批次，用独立实验重复验证：保留细胞系均值、池均值（仅适用于已见池）、仅状态和分组Ridge四类比较；按预先规定的重复质量分层报告，同时保留全量结果。获取更多可靠的培养批次与重复注释，比单纯继续增加板内行数更有价值。对照可在真实预测时获得与否，应在任务定义中单独写清楚。','',
    '本轮在CPU完成9轮原划分比较、3轮联合留出、24个对照半分设置，以及LINCS两期共28个分细胞模型。双惩罚求解已通过独立正规方程测试；保存的模型、预测、宏平均指标、验证选参与切分另行重建核查。原始输入和6.12实验均未覆盖。','',
    '- [独立复核索引](D:/research/杭医所/CrossOmics-Generalization/reports/control-diagnostics-2026-11-22/independent_verification_index.json)、[代码与科学解释审查](D:/research/杭医所/CrossOmics-Generalization/reports/control-diagnostics-2026-11-22/review_record.json)',
    '- [完整指标汇总](D:/research/杭医所/CrossOmics-Generalization/reports/control-diagnostics-2026-11-22/all_results.csv)、[诊断运行器](D:/research/杭医所/CrossOmics-Generalization/script/run_control_diagnostics.py)、[对照半分脚本](D:/research/杭医所/CrossOmics-Generalization/script/control_split_diagnostics.py)、[分别正则化求解器](D:/research/杭医所/CrossOmics-Generalization/script/block_ridge.py)','']
    return '\n'.join(lines)

def main(append=False):
    data=[]
    for p in sorted(R.glob('*/*/summary.json')):
        d=json.loads(p.read_text(encoding='utf-8'))
        for name,m in d['models'].items():data.append(dict(cohort=d['cohort'],protocol=d['protocol'],seed=d['seed'],model=name,**m))
    for p in sorted(R.glob('*/cellwise_20261120/cellwise_summary.json')):
        d=json.loads(p.read_text(encoding='utf-8'))
        for name,m in d['models'].items():data.append(dict(cohort=d['cohort'],protocol='cellwise',seed=d['seed'],model=name,**m))
    pd.DataFrame(data).to_csv(R/'all_results.csv',index=False,encoding='utf-8-sig')
    before=DOC.read_bytes();text=before.decode('utf-8-sig');heading='11月22日补充：对照、批次与药物信息的诊断'
    assert heading not in text
    numbers=[int(v) for v in re.findall(r'^### 6\.(\d+) ',text,re.M)];section=f'6.{max(numbers)+1}';addition=render(section)
    (R/'worklog_append_preview.txt').write_text(addition,encoding='utf-8')
    if append:
        checks=json.loads((R/'independent_verification_index.json').read_text(encoding='utf-8'));assert len(checks['runs'])==36 and len(checks['cellwise'])==2 and all(v['passed'] for v in checks['runs']+checks['cellwise'])
        review=json.loads((R/'review_record.json').read_text(encoding='utf-8'));assert review['status']=='passed'
        with DOC.open('a',encoding='utf-8') as f:f.write(addition)
        after=DOC.read_bytes();assert after.startswith(before)
        links=re.findall(r'\]\((D:/[^)]+)\)',addition);assert all(Path(p).exists() for p in links)
        manifest={'section':section,'document':str(DOC),'original_prefix_preserved':True,'before_sha256':hashlib.sha256(before).hexdigest(),'after_sha256':hashlib.sha256(after).hexdigest(),'verified_protocol_runs':36,'verified_cellwise_cohorts':2,'links_checked':len(links)}
        (R/'completion_summary.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8');print('Appended',section)
    else:print('Preview prepared',section)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--append',action='store_true');a=p.parse_args();main(a.append)
