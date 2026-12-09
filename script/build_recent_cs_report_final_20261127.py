"""Produce an 11-slide completed-work report; planned fusion work stays on the last slide."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
wrapper=(ROOT/'script/build_recent_cs_report_addendum_20261127.py').read_text(encoding='utf-8')
ns={'__file__':__file__}
exec(compile(wrapper.split("exec(compile(source,")[0],'<source assembly>','exec'),ns)
source=ns['source']
source=source.replace('近期工作汇报_计算机方向_20261127_增补版.pdf','近期工作汇报_计算机方向_20261127_修订版.pdf').replace('recent_cs_addendum_20261127','recent_cs_final_20261127')
source=source.replace("f'{n} / 14'","f'{n} / 11'").replace('len(reader.pages)==14','len(reader.pages)==11').replace("{'pages':14","{'pages':11")
source=source.replace("'17 个','TabPFN','CellularAI','0.4399','少量已知','目前尚未开展','运行中','尚未汇总'","'TabPFN','CellularAI','0.4399','少量已知','目前尚未开展'")
source=source.replace("'formal experiment running per user; no formal results claimed'","'completed work reported; crossomics work summarized only as next steps'")
start=source.index('# 1. A substantive overview')
end=source.index('# 2. Explain')
source=source[:start]+'''# 1. Completed work and research direction.
start(1,'近期工作：基线实验、原因诊断与方法调研','汇报范围：11 月 5 日第四周计算机组会之后的工作，截至 2026 年 11 月 27 日',
      '依据：工作记录第四周第二次、第五周、第六周；实验与诊断报告；文献调研。')
for x,num,label in [(48,'3','轮基线与原因诊断'),(343,'2','项重点方法调研'),(638,'下一阶段','跨组学增益检验')]:
    rect(x,153,274,89);txt(num,x+16,162,242,31,NAVY,True,maxh=45);txt(label,x+16,209,242,15,MUTED,maxh=23)
for y,title,body in [(263,'已完成','数据扩充与质控；三个预测任务的 Ridge 基线；对照与正则化诊断'),(321,'主要发现','加入药物信息未必降低误差，需区分状态拟合与药物响应学习'),(379,'方法启发','TabPFN 的小样本学习；虚拟细胞挑战赛的参考响应迁移')]:
    txt(title,52,y,110,18,TEAL,True,maxh=28);txt(body,175,y,724,16,maxh=46)
bottom('本次重点：已有结果说明了什么，以及下一步如何检验跨组学信息的价值。');done()

'''+source[end:]
start=source.index('# 9. Architecture, clean branch diagram.')
end=source.index('c.save()',start)
source=source[:start]+'''# 11. Brief next-step plan, with no in-progress results slides.
start(11,'下一步：检验基础跨组学表示能否改善响应预测','先补出基础状态的另一组学，再与原组学、药物和剂量共同预测变化量',
      '计划依据：工作记录、11/26 实验方案；本页为后续工作，不作跨组学效果结论。',tag='下一步计划')
for y,n,title,body in [(157,'01','借用 chemCPA 的药物与剂量建模思路','构建双分支：基础 RNA＋预测蛋白 → ΔRNA；基础蛋白＋预测 RNA → Δ蛋白'),(227,'02','完成结果核验与公平比较','比较单组学、容量匹配和打乱配对；以按药物等权的 ΔMSE 为主指标'),(297,'03','检查可靠性与泛化','汇总多个种子与误差区间；检查新对照池，并安排独立划分／批次验证'),(367,'04','再补充适合任务的模型对照','候选蛋白可试 TabPFN；RNA 可补 State；新细胞任务可试同药响应迁移')]:
    txt(n,48,y,55,26,TEAL,True,maxh=38);txt(title,112,y,800,18,NAVY,True,maxh=29);txt(body,112,y+31,800,15,maxh=28)
bottom('只补基础状态，不输入处理后的另一组学；先验证稳定增益，再增加模型复杂度。');done()

'''+source[end:]
source=source.replace('当前继续完成 chemCPA 消融；比赛成绩不能直接证明药物或蛋白预测有效。','比赛成绩不直接等于药物或蛋白预测能力；迁移方法需在我们的任务上单独验证。')
exec(compile(source,__file__,'exec'))
