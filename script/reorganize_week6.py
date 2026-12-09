"""Reorganize only week six in the user's original worklog, with an exact backup."""
from pathlib import Path
import re,json,hashlib,argparse
ROOT=Path(__file__).resolve().parents[1]
DOC=ROOT/'outputs/weekly_report/硕士研究工作记录_第1至4周_截至2026-11-09.md'
AUDIT=ROOT/'reports/week6-reorganization-2026-11-22'
FIG=ROOT/'outputs/weekly_report/figures'

def sha(b):return hashlib.sha256(b).hexdigest()
def image_block(stem,caption):
    return f'![{caption}]({(FIG/(stem+".png")).as_posix()})\n\n*{caption}。* [可编辑SVG]({(FIG/(stem+".svg")).as_posix()})\n\n'

def build(text):
    start=text.index('## 第六周：');prefix=text[:start];old=text[start:]
    assert '### 6.13 11月22日补充：对照、批次与药物信息的诊断' in old,'Unexpected or already reorganized source'
    matches=list(re.finditer(r'^### 6\.(\d+) (.+)$',old,re.M));sections={}
    for i,m in enumerate(matches):sections[int(m.group(1))]=(m.group(2),old[m.end():matches[i+1].start() if i+1<len(matches) else len(old)].strip().removesuffix('---').strip())
    assert set(sections)==set(range(1,14))
    introduction='''## 第六周：三阶段线性基线、数据扩充与原因诊断

**记录区间：2026-11-17至2026-11-22。首次基线产物日期为11月20日；扩充与诊断产物日期为11月22日。本次为文档重整与绘图，没有重新训练模型。** 沿用原有周次编号；所有结果依据保存的配置、预测与复核文件。

### 6.1 本周主线：三个任务、三个实验阶段

本周工作的顺序是：**先建立三个任务的线性起点，再扩充数据，最后解释扩充实验暴露的问题。** 三个阶段不是三个可以只按分数高低挑选的模型；第三阶段也不能替换或掩盖第二阶段的原始成绩。

| 阶段 | 目的与范围 | 实际完成内容 | 在研究中的定位 |
|---|---|---|---|
| 第一次：初始基线 | 跑通任务一、二、三的监督、划分和评价 | sci-Plex3、Tahoe-HS578T、ProCan、PTDS | 前期可行性验证；任务二目前的正式基线来源 |
| 第二次：扩充数据基线 | 优先增加任务一、三的药物和细胞背景 | 新增C3A、LINCS-I、LINCS-II、HepG2，4队列各3个划分 | 当前主要基准数据与评价框架；各来源分别建模 |
| 第三次：原因诊断与候选强基线 | 解释完整Ridge为何不如仅状态Ridge | 仅C3A及两期LINCS：36个诊断设置＋28个分细胞模型 | 诊断性补充；分组正则化Ridge为候选强线性基线 |

**阅读顺序：** 6.2首次基线 → 6.3扩充基线 → 6.4原因诊断；三张图分别位于对应阶段开头。6.5说明以后保留哪些基线；6.6保留文献与竞赛进展；6.7列出尚未入模的候选；6.8为证据索引。

'''
    intro=sections[1][1].replace('本轮使用的数据','首次使用的数据').replace('本轮的三个模型','首次实验的三个任务模型')
    intro=intro.replace('将研究问题拆为三个任务，先用简单的 **Ridge线性回归** 检查数据能支持什么预测。Ridge是在普通线性回归中限制权重过大，适合当前“特征很多、样本相对有限”的首轮基线。','将研究问题拆为以下三个任务，先用简单的线性模型检查数据能支持什么预测。')
    model_explanation='''

**模型名称说明。** Ridge（岭回归）是在预测误差之外惩罚过大的回归权重，α越大，约束越强。任务一、三使用“预测变化量的Ridge”：先学习 `Δ = 处理表达T − 匹配对照C`，再以 `C＋预测Δ` 还原处理后表达。这里的“残差”是相对于对照的差值，不是两阶段模型纠错。任务二则从基础RNA直接预测基础蛋白丰度。

| 名称 | 输入和约束 | 用途 |
|---|---|---|
| 普通完整残差Ridge | 状态＋药物指纹＋剂量/交互，共用一个α | 简单、可复现的基础线 |
| 仅状态Ridge | 只有对照状态，不输入药物或剂量 | 检验药物信息是否提供额外价值的强对照 |
| 分组正则化Ridge | 状态和药物/剂量块使用不同α，仍预测Δ | 第三阶段检验统一正则化是否不合适；仍是线性模型 |

图中实线表示实际输入或预测流，橙色虚线表示实测目标的训练监督与测试比较；实测处理表达不作为预测输入。

'''
    first='### 6.2 第一次：三个任务的初始基线\n\n**目的：** 建立可复现的起点，确认数据配对、模型输入输出和独立测试流程。以下为11月20日原始实验；任务二在后两阶段保持不变。\n\n'+image_block('baseline_01_initial_dataflow','图6-1｜第一次基线：三个任务分别训练的数据流')
    titles={2:'使用的数据与样本量',3:'模型输入与输出',4:'训练、验证、测试划分',5:'评价指标与比较对象',6:'原始测试结果',7:'复核、计算与边界'}
    for n in range(2,8):
        body=sections[n][1]
        if n==7:body=body.replace('任务三仍未做“去掉药物输入、只用对照状态”的Ridge消融','原PTDS队列仍未做“去掉药物输入、只用对照状态”的Ridge消融（第二阶段的HepG2队列已另做）')
        first+=f'#### 6.2.{n-1} {titles[n]}\n\n{body}\n\n'
    second=sections[12][1]
    second=re.sub(r'#### 6\.12\.(\d+)',r'#### 6.3.\1',second)
    second=second.replace('区别于6.10的候选数量','区别于扩充前盘点的候选数量').replace('6.10中','扩充前盘点中')
    second='### 6.3 第二次：扩充数据后的基线\n\n**目的：** 增加药物与细胞背景覆盖，沿用普通Ridge检验不同队列；没有固定同一测试集只增加训练量，因此本阶段不能单独证明“扩充提高了模型性能”。任务二继续沿用ProCan。\n\n'+image_block('baseline_02_expanded_dataflow','图6-2｜第二次基线：新增队列独立处理、训练与评价')+second+'\n\n'
    third=sections[13][1]
    third=re.sub(r'#### 6\.13\.(\d+)',r'#### 6.4.\1',third).replace('6.12','第二阶段')
    third='### 6.4 第三次：原因诊断与候选强线性基线\n\n**范围：仅任务一的C3A和LINCS-I/II。** 本阶段没有给任务二或蛋白组任务三更换正则化方式，也没有加入新数据集。\n\n'+image_block('baseline_03_diagnostic_dataflow','图6-3｜第三次实验：对照与批次诊断，以及分别正则化的模型比较')+third+'\n\n'
    positioning='''### 6.5 研究判断：基础线、强对照和候选强基线

**以第二阶段的数据和划分作为当前主要基准框架。** 普通Ridge保留为基础线；仅状态Ridge是药物预测必须比较的强对照；第三阶段的分组正则化Ridge为候选强线性基线。第一次结果保留为前期验证，任务二继续使用第一次的ProCan基线，不把三个阶段不同测试集的分数直接排名。

| 后续保留的比较 | 角色 | 适用边界 |
|---|---|---|
| 不变预测、训练平均效应 | 最简单参照 | 任务一、三；任务二使用训练蛋白均值 |
| 普通完整Ridge | 基础线 | 便于与前两阶段衔接，原结果保留 |
| 仅状态Ridge | 强对照基线 | 检查药物/剂量信息是否超出状态与实验背景的贡献 |
| 分组正则化Ridge | 候选强线性基线 | 目前只在C3A与LINCS验证；新外层划分或独立批次确认后再作为正式强基线 |
| 对照池均值 | 已见实验背景的条件基线 | 需要该池其他训练药物的响应；不能直接用于未知池，新池须退回训练细胞系均值 |

**为什么第三次改了Ridge？** 原模型用一个α同时约束状态和药物，而两部分可能需要不同强度。第三阶段将二者分开，是检验这一训练设置是否不合适。它仍然是线性模型；结果主要追回了原普通Ridge丢失的状态拟合能力，不能把相对旧模型的改善全部算成药物效应预测的突破。

**是否继续优化？** 当前已足以建立公平的线性比较起点，先固定协议，再验证核心研究方法。下一步依次为：

1. 用新外层划分或独立批次确认普通Ridge、仅状态Ridge和分组Ridge；保留全部测试样本，按预先规定的重复质量分层报告。
2. 蛋白组方向先补原PTDS的仅状态消融；若迁移分组正则化，需要独立实验，不能直接引用转录组上的收益。
3. 在相同蛋白监督、目标、划分和计算预算下，比较蛋白单任务与转录组辅助方案，检验真正的跨组学增益。
4. 任务二补充划分敏感性和真实PTDS平台迁移验证；蛋白面板扩展需显式处理缺失标签，不通过填0扩大监督。

**向导师汇报的简短表述：**

> 本周先完成三个任务的线性基线，再扩充任务一与任务三，最后对扩充结果中的问题进行诊断。任务一队列资源合计111,972条记录，任务三合计2,337条，均按来源独立建模；任务二保留920个ProCan配对细胞系身份。首次基线中sci-Plex3、PTDS和ProCan优于相应均值参照；扩充后发现C3A与LINCS的完整Ridge不如仅状态模型。进一步诊断表明，统一正则化与实验背景依赖影响了比较：分组正则化改善了旧模型，但药物信息的额外收益仍小。我们已建立可追溯的基础线和强对照，下一步在固定评价协议下检验跨组学方法，而不是持续根据已有测试集调优Ridge。

'''
    literature='### 6.6 文献与竞赛进展：TabPFN及2026虚拟细胞挑战赛\n\n'+re.sub(r'#### 6\.11\.(\d+)',r'#### 6.6.\1',sections[11][1])+'\n\n'
    candidates='''### 6.7 尚未纳入的数据与候选审计

扩充前盘点是历史候选清单，不能与第二阶段的实际入模规模混用。**当前已训练规模以6.3为准**：例如HepG2最终保留957条批次记录，对应160个药物条件；HSP90的6个条件尚未入模。原先“1,546个候选模型行”等推算不再用作本周最终样本量。

| 任务 | 仍可进一步检查的资源 | 尚未纳入的原因或限制 |
|---|---|---|
| 任务一 | GSE186341、GSE99116、GSE51952，以及sci-Plex3未映射结构的处理孔 | 需核定批次、溶剂、真实结构与平台尺度；GEO完整集已包含部分旧子集，不能重复相加 |
| 任务二 | HepG2、SK-BR-3、ZR-75-1三个跨来源配对身份候选 | 最多讨论920→923身份，但亲缘独立组仅920→921；HepG2/C3A及SKBR3/AU565须分别归入同组，仍需平台/状态质控 |
| 任务二 | MCF10A的L1000＋基础蛋白组候选 | 仅978个实测基因，不能直接填入现有5,000基因模型；924不是已建训练集 |
| 任务三 | HSP90β：6条件、2药物、3背景 | 缺已核实的机器可读药物结构，且2药物不能支持当前训练/验证/测试药物三分 |
| 任务三 | Basu：78候选行；Sun：27个24 h条件 | Basu为作者插补矩阵且缺原始观测掩码；Sun使用t0对照，均需独立协议 |
| 任务三 | PTDS其他时间和组合用药 | 会改变当前24 h单药任务；元数据盘点不等于完成矩阵与对照质控 |

ProCan另有25个蛋白身份缺配套转录组，当前核查未找到可救回的匹配；PRDB为按蛋白条目汇总的组织丰度表，不能计作逐细胞系配对样本。增加重复、时间点或板内记录不等于新增独立药物或细胞系。

- [任务一候选来源数量](D:/research/杭医所/CrossOmics-Generalization/reports/data-expansion-audit-2026-11-22/task1_source_summary.csv)、[结构与背景审计](D:/research/杭医所/CrossOmics-Generalization/reports/data-expansion-audit-2026-11-22/task1_summary.json)
- [任务二候选身份审计](D:/research/杭医所/CrossOmics-Generalization/reports/data-expansion-audit-2026-11-22/task2_summary.json)、[新增身份质控](D:/research/杭医所/CrossOmics-Generalization/reports/data-expansion-audit-2026-11-22/task2_new_identity_candidates.json)
- [任务三来源与扩充候选](D:/research/杭医所/CrossOmics-Generalization/reports/data-expansion-audit-2026-11-22/task3_summary.json)

'''
    evidence=sections[9][1];evidence=evidence[evidence.index('本节数值使用最终版本'):]
    index='### 6.8 可追溯文件与图件\n\n'+evidence+'\n\n第二、三阶段的配置、指标与独立验证链接保留在6.3、6.4各阶段末尾。三张流程图均为2800×1800像素PNG，同时保存SVG和可复现绘图脚本；图中数据量、目标维度及模型范围对应实际实验。\n\n'
    for stem in ['baseline_01_initial_dataflow','baseline_02_expanded_dataflow','baseline_03_diagnostic_dataflow']:
        index+=f'- [{stem}.png]({(FIG/(stem+".png")).as_posix()}) · [SVG]({(FIG/(stem+".svg")).as_posix()})\n'
    chapter=introduction+intro+model_explanation+first+second+third+positioning+literature+candidates+index
    # All numeric result tables in the three completed experiment stages survive unchanged.
    preserved=[]
    for n in [2,3,4,5,6,7,12,13]:
        for line in sections[n][1].splitlines():
            if line.startswith('|'):assert line in chapter,('Missing table row',line);preserved.append(line)
    assert chapter.count('![')==3
    assert not re.search(r'(?<![\d/])6\.(?:10|11|12|13)(?!\d)',chapter)
    return prefix+chapter,{'preserved_table_rows':len(preserved),'original_chapter_chars':len(old),'new_chapter_chars':len(chapter),'prefix_chars':len(prefix)}

def main(apply=False):
    before=DOC.read_bytes();text=before.decode('utf-8-sig').replace('\r\n','\n');result,checks=build(text)
    AUDIT.mkdir(parents=True,exist_ok=True)
    links=re.findall(r'\]\((D:/[^)]+)\)',result[result.index('## 第六周：'):]);missing=[p for p in links if not Path(p).exists()];assert not missing,missing
    preview=ROOT/'tmp/week6_reorganized_preview.txt';preview.parent.mkdir(exist_ok=True);preview.write_text(result,encoding='utf-8',newline='\n')
    if apply:
        backup=DOC.parent/'.history'/'硕士研究工作记录_重整第六周前_2026-11-22.md';backup.parent.mkdir(exist_ok=True)
        if backup.exists():assert backup.read_bytes()==before,'Existing backup differs'
        else:backup.write_bytes(before)
        assert DOC.read_bytes()==before,'Document changed during generation'
        # Byte-for-byte preserve everything before week six, including its newline format.
        marker='## 第六周：'.encode('utf-8');idx=before.index(marker);prefix=before[:idx];chapter=result[result.index('## 第六周：'):].encode('utf-8')
        DOC.write_bytes(prefix+chapter);after=DOC.read_bytes();assert after.startswith(prefix)
        manifest={**checks,'original_prefix_preserved':True,'before_sha256':sha(before),'after_sha256':sha(after),'backup':str(backup),'document':str(DOC),'image_embeds':3,'local_links_checked':len(links)}
        (AUDIT/'verification.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8');print('Updated original worklog; 3 figures embedded;',checks)
    else:print('Prepared preview;',checks)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--apply',action='store_true');a=p.parse_args();main(a.apply)
