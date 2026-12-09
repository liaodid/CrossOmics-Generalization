"""Produce auditable three-seed summaries and a Chinese experiment report."""
from pathlib import Path
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'reports/perturbation-baselines-2026-11-20'
DATA=ROOT/'data/perturbation-baselines-2026-11-20'
NAMES={'task1_sciplex3':'任务一主数据 sciPlex3 / MCF7','task1':'任务一补充 Tahoe / HS578T','task3':'任务三 PTDS / 单药24h'}
SEEDS=[20261120,20261121,20261122]

def main():
    rows=[];configs={};verifications=[]
    for cohort in NAMES:
        for seed in SEEDS:
            out=REPORT/cohort/f'seed_{seed}'
            config=json.loads((out/'config.json').read_text())
            configs[cohort,seed]=config
            v=json.loads((out/'verification.json').read_text());assert v['passed']
            verifications.append(v)
            scores=json.loads((out/'metrics_summary.json').read_text())['test']
            for model,m in scores.items():
                rows.append(dict(cohort=cohort,seed=seed,model=model,n_targets=config['n_targets'],
                    **m,relative_mse_reduction_vs_cell_mean=1-m['macro_drug_delta_mse']/scores['cell_mean_delta']['macro_drug_delta_mse'],
                    elapsed_seconds=config['elapsed_seconds']))
    frame=pd.DataFrame(rows)
    frame.to_csv(REPORT/'all_test_metrics.csv',index=False,encoding='utf-8-sig')
    ridge=frame[frame.model.eq('ridge')]
    columns=['macro_drug_delta_mse','median_drug_delta_pearson','relative_mse_reduction_vs_no_change',
             'relative_mse_reduction_vs_mean_delta','relative_mse_reduction_vs_cell_mean']
    ridge.groupby('cohort')[columns].agg(['mean','std','min','max']).to_csv(REPORT/'ridge_three_seed_sensitivity.csv',encoding='utf-8-sig')
    (REPORT/'verification.json').write_text(json.dumps(verifications,indent=2),encoding='utf-8')
    text=['任务一与任务三：本地CPU线性扰动基线实验报告','日期：2026-11-20',
          '任务一优先使用sciPlex3，Tahoe单独补充；任务三使用PTDS单药24h。任务二原结果未改动。',
          '本轮已完成三个队列各三个固定划分，共9次实验；不是State原论文的精确复现。','',
          '一、可用数据与处理',
          'sciPlex3：本地MCF7、24h、人类基因伪bulk原始UMI。源数据1536孔：1504处理孔、32对照孔、188药物标签。',
          '按每孔至少30个细胞筛选，排除18个处理孔，YM155的全部8孔被排除；保留1486处理孔、187药物标签。',
          '用实验标签的精确名称/标签内明确别名匹配本地真实化学结构，127个药物标签有可用结构；另外60个标签、475孔排除。',
          '模型最终1011孔、127药物标签、126结构表示分组；16个同细胞/培养板/重复/24h对照池，每池2对照孔。',
          'Tahoe：本地PTDS对齐的HS578T、24h子集，源119行=91处理+28对照；排除1个低细胞数处理行。',
          '90个处理来源按同板、同细胞、同时间、同药物和剂量汇总，得到87条件、27标签、26结构分组，14个对照池。',
          '两套RNA数据分别对原始UMI求和，再按库大小归一化至10000并log1p；不混合两个数据集，不把细胞数当独立样本数。',
          'PTDS：从原始样本注释与蛋白强度Excel筛选24h单药处理，3131处理测量；扫描377对照测量，其中284个不同对照测量实际进入匹配池。',
          '按细胞标签、药物ID、剂量、时间、仪器聚合处理重复；对照按细胞标签、时间、仪器、Drug_Type匹配。',
          '得到1380个条件、63药物标签、62指纹分组、18细胞培养标签、27对照池、5585个原始蛋白行。',
          '18为本轮培养标签数，MDA-MB-453与MDA-MB-453(ATCC)保留分别计数，不等于任务二去别名的细胞系身份数。',
          '正强度先log2，再对已观测重复取算术平均；不填补蛋白目标缺失，不额外归一化原始样本强度。',
          '原表8行不同蛋白共用ENSEMBL通用标签（7次重复），保留原始行，以原Excel行号|原标识组成唯一ID；这不是7个重复生物蛋白。',
          '独立审查发现这8行gene_name为ENSBTAP牛源命名空间：按注释将其从所有模型输入和目标候选排除，三个PTDS种子全部重跑。',
          '物种依据：Ensembl前缀表 https://www.ensembl.org/info/genome/stable_ids/prefixes.html 及Ensembl REST lookup ENSBTAP00000018574（bos_taurus）。这只是已知牛源排除，不是完整物种审核。',
          'PTDS数字剂量均为10，源样本表未给单位，不能据此写作10µM。对照BioRep未标注，仅称对照测量，不声称独立生物学重复。','',
          '二、模型、划分与指标',
          '预测式：处理后表达 = 匹配对照表达 + Ridge预测的变化量。',
          '输入：训练集选择的128个高方差对照特征、真实药物指纹、log10剂量及指纹×log10剂量。',
          'RNA指纹为本地结构生成的1024维Morgan；PTDS为作者文件按精确药物ID提取的881位完整指纹。',
          'PTDS作者935维原始描述符中的54个理化维度未用（其中一个药物25维缺失）；作者表达矩阵、目标向量、合成0h未用于训练。',
          '所有特征选择、状态输入中位数填补、标准化仅用训练集。目标为训练中对照与处理均完整且变化方差>1e-8的特征，最多取2000个高变化方差目标；RNA另要求训练表达>0比例至少10%。',
          '按药物表示分组留出，约60/20/20训练/验证/测试；一个分组的所有剂量、细胞与重复处于同一集合。',
          '主随机种子20261120；20261121、20261122作为预先固定的划分敏感性检查，未按测试结果挑最佳种子。',
          'alpha候选0.1、1、10、100、1000、10000、100000，以验证集按药物分组宏平均的变化量MSE选定；测试集不调参、不重新拟合。',
          '比较不变预测、训练药物平均变化、按细胞系的训练药物平均变化、Ridge；训练平均变化先按药物分组平均再等权汇总。',
          'PTDS主要比较对象为按细胞系的平均变化，比全局平均更强；RNA只有一个细胞系，两种平均相同。',
          '指标在每个条件的共同已观测目标上计算，再先对每药物分组平均、最后各分组等权。',
          'ΔPearson为每条件跨目标变化相关，再取各药物组平均相关的中位数；不变预测的Δ相关未定义，存为null。',
          '不同队列量纲不同，不直接跨队列比较MSE大小。绝对表达相关仅辅助，不能代替变化量指标。','',
          '三、主划分结果（seed=20261120）']
    for cohort,title in NAMES.items():
        c=configs[cohort,SEEDS[0]];part=frame[frame.cohort.eq(cohort)&frame.seed.eq(SEEDS[0])]
        r=part[part.model.eq('ridge')].iloc[0]
        text.extend(['',title,
            f"处理条件 {c['n_conditions']}；训练/验证/测试 {c['split_counts']['train']}/{c['split_counts']['validation']}/{c['split_counts']['test']}；药物分组 {c['split_drugs']['train']}/{c['split_drugs']['validation']}/{c['split_drugs']['test']}。",
            f"目标 {c['n_targets']}；alpha={c['alpha']:g}；运行器耗时 {c['elapsed_seconds']:.2f} 秒（含该轮输入读取与结果写出，不含原始大文件整理）。"])
        for _,m in part.iterrows():
            corr='未定义' if pd.isna(m.median_drug_delta_pearson) else f'{m.median_drug_delta_pearson:.4f}'
            text.append(f"  {m.model}: ΔMSE={m.macro_drug_delta_mse:.6f}; ΔMAE={m.macro_drug_delta_mae:.6f}; ΔPearson中位数={corr}")
        text.append(f"Ridge误差下降：相对不变预测 {100*r.relative_mse_reduction_vs_no_change:.2f}%；相对全局平均变化 {100*r.relative_mse_reduction_vs_mean_delta:.2f}%；相对细胞系平均变化 {100*r.relative_mse_reduction_vs_cell_mean:.2f}%。负值表示Ridge更差。")
        v=next(v for v in verifications if v['cohort']==cohort and v['seed']==SEEDS[0])['target_coverage']['test']
        text.append(f"测试目标可评估比例 {100*v['fraction']:.2f}%；每条件已观测目标数 {v['min_observed']}–{v['max_observed']}。")
    text.extend(['','四、三个固定划分的敏感性（不是独立重复实验的置信区间）'])
    for cohort,title in NAMES.items():
        part=ridge[ridge.cohort.eq(cohort)]
        ref='relative_mse_reduction_vs_cell_mean' if cohort=='task3' else 'relative_mse_reduction_vs_mean_delta'
        values=100*part[ref]
        text.append(f"{title}：相对主要平均效应基线，3种子误差下降依次为 "+' / '.join(f'{x:.2f}%' for x in values)+f'；均值{values.mean():.2f}%，范围[{values.min():.2f}%, {values.max():.2f}%]。')
        text.append('  各种子目标数='+','.join(str(x) for x in part.n_targets)+'；α='+','.join(f"{configs[cohort,s]['alpha']:g}" for s in SEEDS))
    text.extend(['','五、结论与适用边界',
          '本轮已建立可重复的本地线性基线。sciPlex3与PTDS主划分Ridge优于主要平均效应比较对象；Tahoe主划分Ridge略差于平均效应，应如实保留负结果。',
          '1. 这里的输入是24h匹配未处理/vehicle对照，不是真实测量0h，也不是同一样本纵向前后配对。',
          '2. RNA仅覆盖MCF7和HS578T两个分别建模的队列；PTDS为未见药物留出、不是未见细胞系或跨研究外部验证。',
          '3. sciPlex3仅使用可明确获得结构的127个药物标签；扩充剩余60个标签必须先补齐并审核化学映射，再另立实验版本。',
          f"4. 主PTDS仅{configs['task3',SEEDS[0]]['n_targets']}个训练完整蛋白，不代表全部5585行。缺失可能与丰度相关，此面板偏向易测蛋白；其他种子的面板不同。",
          '5. 同指纹/源结构的药物保守放在同一划分：Tahoe与PTDS的Doxorubicin/Epirubicin，sciPlex3的Ruxolitinib/S-Ruxolitinib。源立体化学/指纹有区分不足，不表示这些药物生物学等价。',
          '6. PTDS的Machine仅仪器字段，不能当生物批次；溶剂、培养批次信息不足。原强度未新增样本级归一化，模型可能学习细胞/仪器或系统偏移。',
          '7. 虽已比较细胞系平均变化，尚未单独做去掉药物输入的状态-only Ridge消融；不能把全部提升归因于化学结构带来的药物特异性泛化。',
          '8. Tahoe为小型PTDS对齐子集，药物/剂量与板可能混杂；主测试仅6结构组，结果不稳定。上游H5有complete标记，未重新审计全部原始分片（旧README存在3308/3312差异）。',
          '9. 本轮以共享对照作为推理时可用协变量，各划分可共用对照池；没有跨划分复用处理重复。不等于独立培养批次外推。','',
          '六、复核与复现文件',
          '9轮独立验证全部通过：原始整理数组对齐、特征ID唯一、药物与相同指纹隔离、训练集统计量、模型参数重建预测、Ridge正规方程、观察掩码、MSE/MAE宏平均、验证alpha选择。',
          'RNA每行从原始H5计数独立重算；PTDS原始Excel另行抽查，详见data目录verification.json。',
          'task3_before_species_filter为已归档、未排除已知牛源行的早期结果，不能作为最终结果；正式结果以task3目录为准。',
          '运行器：script/perturbation_linear_baselines.py；独立验证：script/verify_perturbation_baselines.py；汇总：script/summarize_perturbation_baselines.py。',
          '用环境中的numpy/pandas执行 python script/perturbation_linear_baselines.py task1_sciplex3 --seed 20261120；另外两队列参数为task1、task3。',
          '输入整理数据：data/perturbation-baselines-2026-11-20/<cohort>/；原始输入未改写。',
          '结果：reports/perturbation-baselines-2026-11-20/<cohort>/seed_<seed>/，含划分、排除名单、目标、alpha、模型、逐条件/逐药物指标和预测。',
          'all_test_metrics.csv为完整指标；ridge_three_seed_sensitivity.csv为划分敏感性；verification.json为9轮验证。',
          '计算：本地CPU完成，无需5090。大Excel解包与样本整理比Ridge求解更费时。'])
    path=REPORT/'任务一与任务三_基线结果报告.txt'
    path.write_text('\n'.join(text)+'\n',encoding='utf-8-sig')
    print(ridge[['cohort','seed','n_targets','macro_drug_delta_mse','relative_mse_reduction_vs_mean_delta','relative_mse_reduction_vs_cell_mean','elapsed_seconds']].to_string(index=False))
    print(path)

if __name__=='__main__':main()
