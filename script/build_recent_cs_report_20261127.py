"""Twelve-page recent-work PDF, continuing the 2026-11-05 computer-science report."""
from pathlib import Path
import json
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, white
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, Table, TableStyle
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/weekly_report/近期工作汇报_计算机方向_20261127.pdf'
QA=ROOT/'tmp/pdfs/recent_cs_20261127';QA.mkdir(parents=True,exist_ok=True)
pdfmetrics.registerFont(TTFont('YaHei','C:/Windows/Fonts/msyh.ttc',subfontIndex=0))
pdfmetrics.registerFont(TTFont('YaHei-Bold','C:/Windows/Fonts/msyhbd.ttc',subfontIndex=0))
pdfmetrics.registerFontFamily('YaHei',normal='YaHei',bold='YaHei-Bold',italic='YaHei',boldItalic='YaHei-Bold')
W,H=960,540
NAVY,TEAL,INK,MUTED,PALE,BLUE,LINE,AMBER,ORANGE=map(HexColor,['#17366F','#00878B','#2D3A4B','#647994','#E4F3F2','#EDF3FA','#D6E2F1','#FFF5E3','#A8650D'])
c=canvas.Canvas(str(OUT),pagesize=(W,H),pageCompression=1)
c.setTitle('近期工作汇报：从单组学基线到跨组学扰动响应预测')
c.setAuthor('廖迪 · 杭州电子科技大学')
page=0;boxes=[]

def txt(s,x,y,w,size=17,color=INK,bold=False,maxh=100,leading=None):
    style=ParagraphStyle('p',fontName='YaHei-Bold' if bold else 'YaHei',fontSize=size,leading=leading or size*1.4,textColor=color,wordWrap='CJK')
    p=Paragraph(s,style);_,h=p.wrap(w,1000)
    if h>maxh+.1 or y+h>H-7:raise ValueError(f'Overflow page {page}: {s[:45]} height {h}>{maxh}')
    p.drawOn(c,x,H-y-h);boxes.append(dict(page=page,x=x,y=y,w=w,h=h,text=s))
    return h
def rect(x,y,w,h,color=BLUE,r=6):
    c.setFillColor(color);c.roundRect(x,H-y-h,w,h,r,fill=1,stroke=0)
def line(x,y,x2,y2,color=LINE,width=1):
    c.setStrokeColor(color);c.setLineWidth(width);c.line(x,H-y,x2,H-y2)
def arrow(x,y,x2,color=TEAL):
    line(x,y,x2,y,color,1.7);line(x2-6,y-4,x2,y,color,1.7);line(x2-6,y+4,x2,y,color,1.7)
def start(n,title,sub,source,tag='近期工作汇报'):
    global page
    page=n;c.setFillColor(white);c.rect(0,0,W,H,fill=1,stroke=0)
    txt('计算机方向 / '+tag,48,23,750,12,TEAL,True,maxh=20)
    txt(title,48,52,864,27,NAVY,True,maxh=40)
    txt(sub,48,99,864,14,MUTED,maxh=22)
    line(48,132,912,132)
    txt(source,48,495,864,8.5,MUTED,maxh=20,leading=11)
    txt('廖迪 · 杭州电子科技大学 | 2026.11.27',48,519,760,9,MUTED,maxh=13)
    txt(f'{n} / 12',865,519,47,10,MUTED,maxh=15)
def bottom(s,caution=False):
    rect(48,446,864,40,AMBER if caution else PALE)
    txt(s,61,455,838,14,ORANGE if caution else TEAL,True,maxh=25,leading=19)
def table(headers,rows,widths,y=155,size=15,rowh=None):
    def p(t,head=False):
        return Paragraph(str(t).replace('\n','<br/>'),ParagraphStyle('t',fontName='YaHei-Bold' if head else 'YaHei',fontSize=size,leading=size*1.35,textColor=NAVY if head else INK,wordWrap='CJK'))
    obj=Table([[p(t,True) for t in headers]]+[[p(t) for t in r] for r in rows],colWidths=widths,rowHeights=rowh)
    obj.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),BLUE),('ROWBACKGROUNDS',(0,1),(-1,-1),[white,HexColor('#F7F9FC')]),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('LEFTPADDING',(0,0),(-1,-1),12),('RIGHTPADDING',(0,0),(-1,-1),10),('TOPPADDING',(0,0),(-1,-1),10),('BOTTOMPADDING',(0,0),(-1,-1),10),('LINEBELOW',(0,0),(-1,0),.8,LINE),('LINEBELOW',(0,1),(-1,-1),.4,LINE)]))
    tw,th=obj.wrap(sum(widths),1000)
    if y+th>436:raise ValueError(f'Table page {page}: bottom {y+th}')
    obj.drawOn(c,48,H-y-th);boxes.append(dict(page=page,x=48,y=y,w=tw,h=th,text='TABLE'))
    return th
def done():c.showPage()

# 1. A substantive overview instead of a separate title-only page.
start(1,'从单组学基线，推进到跨组学增益检验','汇报范围：11 月 5 日第四周计算机组会之后的工作，截至 2026 年 11 月 27 日',
      '依据：工作记录第四周第二次、第五周、第六周；11/26 实验包；11/27 用户提供的运行状态。')
for x,num,label in [(48,'3','轮基线与原因诊断'),(343,'2','条跨组学增强路线'),(638,'运行中','5090 正式融合实验')]:
    rect(x,153,274,89)
    txt(num,x+16,162,242,31,NAVY,True,maxh=45)
    txt(label,x+16,209,242,15,MUTED,maxh=23)
for y,title,body in [(263,'已完成','数据扩充与质控；三个预测任务的 Ridge 基线；对照与正则化诊断'),(321,'正在做','借用 chemCPA 模块，检验“原组学＋预测基础组学”的响应预测能力'),(379,'下一步','回收训练结果，复算指标与消融，再决定模型和数据如何改进')]:
    txt(title,52,y,110,18,TEAL,True,maxh=28);txt(body,175,y,724,16,maxh=46)
bottom('当前已有可比较的基线；跨组学是否带来稳定提升，仍等待正式结果。',True);done()

# 2. Explain the change of task rather than implying the old planned experiment finished.
start(2,'研究重点从药效分类，转向分子响应预测','上次重点是 ProteinTalks 的训练与评估流程；近期先把“输入什么、预测什么”拆清楚',
      '依据：第四周计算机汇报第 1、5 页；工作记录 §5.7、§6.1；当前实验方案。')
rect(48,159,410,205);rect(502,159,410,205,PALE)
txt('上次：蛋白模型复现',66,176,374,20,NAVY,True,maxh=32)
txt('完成 17 折留细胞系训练与测试<br/>关注药效分类：AP、AUROC 等<br/><br/>蛋白→RNA 药效迁移仍是当时计划',66,222,374,17,maxh=130)
txt('现在：跨组学辅助响应预测',520,176,374,20,TEAL,True,maxh=32)
txt('预测用药后的基因／蛋白变化<br/>先建立单组学与基础翻译基线<br/><br/>再检验预测的另一组学是否有用',520,222,374,17,maxh=130)
txt('近期主线',48,392,110,17,TEAL,True,maxh=26)
txt('基础状态 → 药物扰动 → 分子变化量，而非直接预测药效标签',166,392,740,18,NAVY,True,maxh=28)
bottom('AP / AUROC 与响应误差回答不同问题，不能把两类分数直接横向比较。',True);done()

# 3. Evidence-defined data layers.
start(3,'数据工作：扩充资源，同时明确“怎样配对”','完成样本字段整理、重复合并、基因身份核查和缺失标记，减少混用不同数据口径',
      '依据：工作记录 §4.11–4.15、§5.1–5.5、§6.2；条件对应数为 11/16 清单，非当前入模规模。')
table(['已完成工作','实际得到什么','使用边界'],[
    ['蛋白资源与质控','HSP90β：45 个生物样本\n30 处理＋15 对照','技术重复已合并；保留缺失掩码'],
    ['跨研究条件对应','3,966 条 RNA 处理记录\n关联 437 条蛋白处理测量','同细胞、药物、24 h；剂量可不同'],
    ['基础状态配对','ProCan：920 个细胞系身份\n用于 RNA 与蛋白基础翻译','同身份跨实验关联；非同份样本'],
],[208,340,316],size=15,rowh=[42,69,69,69])
bottom('条件对应 ≠ 同批样本配对；矩阵行数 ≠ 独立扰动数量。',True);done()

# 4. Baseline task decomposition.
start(4,'第一次实验：分别建立三个线性基线','三个任务独立训练，先确认数据与任务本身能否支持预测；此时尚未串联跨组学模型',
      '依据：工作记录 §6.2；11/20 三任务实验配置及独立复核记录。')
for y,label,inp,model,outp in [
    (158,'任务一','对照 RNA＋药物／剂量','Ridge 预测 ΔRNA','用药后 RNA'),
    (249,'任务二','基础 RNA','Ridge 预测基础丰度','基础蛋白'),
    (340,'任务三','对照蛋白＋药物／剂量','Ridge 预测 Δ蛋白','用药后蛋白')]:
    txt(label,48,y+22,92,16,TEAL,True,maxh=25)
    rect(148,y,259,70);txt(inp,161,y+21,232,16,NAVY,True,maxh=27)
    arrow(413,y+35,446);rect(454,y,240,70,HexColor('#F3F7FA'));txt(model,467,y+21,214,15.5,maxh=27)
    arrow(701,y+35,729);rect(737,y,175,70,PALE);txt(outp,750,y+21,149,16,TEAL,True,maxh=27)
bottom('扰动任务预测“处理－对照”的变化，再加回对照；基础翻译任务没有药物输入。');done()

# 5. Report initial outcomes with explicit comparator and negative result.
start(5,'初始结果：三个主任务优于相应均值基线','下表是首轮主划分；相对误差变化均在各自任务内计算，不构成跨任务模型排名',
      '依据：工作记录 §6.2.5–6.2.6；11/20 扰动基线报告、ProCan 核查报告。')
table(['数据与任务','实际入模规模','对照基线','MSE 变化'],[
    ['sci-Plex3：RNA 响应','1,011 条件 / 2,000 基因','训练药物平均响应','降低 21.76%'],
    ['ProCan：基础 RNA→蛋白','920 身份 / 1,002 蛋白','每蛋白训练均值','降低 36.41%'],
    ['PTDS：蛋白响应','1,380 条件 / 331 蛋白','细胞系平均响应','降低 21.27%'],
    ['Tahoe-HS578T：补充','87 条件 / 2,000 基因','训练药物平均响应','增加 3.28%'],
],[225,257,219,163],size=14,rowh=[41,48,48,48,48])
txt('ProCan 独立测试：181 个细胞系；逐蛋白 Pearson 中位数 0.5785。',50,404,850,15,MUTED,maxh=23)
bottom('得到后续模型的比较起点；Tahoe 保留负结果，不能宣称所有队列都有稳定提升。',True);done()

# 6. Second-stage expansion.
start(6,'第二次实验：数据变多后，药物输入未必带来收益','新增四个队列分别建模；加入“只看对照状态、不看药物”的 Ridge 强对照',
      '依据：工作记录 §6.3；11/22 扩充基线 all_metrics.csv。表中为主划分。')
table(['扩充队列','实际模型记录','完整 Ridge 相对仅状态'],[
    ['Tahoe-C3A RNA','1,288 条件','误差增加 11.14%'],
    ['LINCS-I RNA','60,482 条板内模型行','误差增加 8.22%'],
    ['LINCS-II RNA','49,104 条板内模型行','误差增加 3.77%'],
    ['HepG2 蛋白','957 条批次条件行 / 160 药物条件','降低 30.55%；另一个划分变差'],
],[221,328,315],size=14.5,rowh=[42,48,48,48,54])
txt('板内模型行包含重复与批次结构，不能按行数理解为同等数量的独立药物。',50,407,850,14,MUTED,maxh=22)
bottom('仅超过均值基线还不够：必须检查模型是否真正利用了药物信息。');done()

# 7. Pool diagnostic.
start(7,'第三次实验：先排查模型是否在识别实验背景','检查对照池均值、未见对照池，以及输入／目标是否共用同一份对照',
      '依据：工作记录 §6.4.1–6.4.3；C3A 主划分。池留出同时改变样本与训练规模。')
txt('发现：C3A 仅状态模型接近池均值',48,155,445,19,NAVY,True,maxh=30)
for x,val,label in [(48,'0.019586','对照池平均响应 ΔMSE'),(274,'0.019573','仅状态 Ridge ΔMSE')]:
    rect(x,200,211,101);txt(val,x+13,214,185,25,NAVY,True,maxh=38);txt(label,x+13,260,185,13,MUTED,maxh=22)
txt('14 套对照输入被多种药物重复使用。<br/>仅状态模型可能学到板／培养背景的平均响应。',48,323,437,16,maxh=86)
line(512,154,512,422)
txt('已完成的诊断',539,155,373,19,TEAL,True,maxh=30)
for y,n,title,body in [(204,'01','同时留出药物与对照池','状态模型相对细胞均值的优势缩小'),(275,'02','把对照拆成 A / B 两半','输入和目标分用不重叠的对照来源'),(346,'03','固定目标再比较','尚不能认定共享对照噪声是主因')]:
    txt(n,539,y,39,17,TEAL,True,maxh=26);txt(title,583,y,329,17,NAVY,True,maxh=26);txt(body,583,y+29,329,14.5,maxh=43)
bottom('已见实验背景中的新药物预测，与新对照池泛化，是两个不同的评价问题。');done()

# 8. Block Ridge and interpretation.
start(8,'分组正则化改善了拟合，但药物净增益仍小','让状态特征与药物特征分别选择惩罚强度，检验统一正则化是否限制了模型',
      '依据：工作记录 §6.4.4–6.4.5；原主划分同输入、同目标、同测试集比较。')
rect(48,154,864,48,BLUE);txt('总损失＝响应误差＋λ状态 × 状态系数惩罚＋λ药物 × 药物系数惩罚',64,165,832,17,NAVY,True,maxh=28)
table(['队列','相对旧 Ridge：误差降低','相对仅状态：误差降低'],[
    ['C3A','10.05%','0.03%'],['LINCS-I','7.93%','0.37%'],['LINCS-II','3.78%','0.15%'],
],[224,320,320],y=221,size=16,rowh=[43,43,43,43])
txt('补充检查：LINCS 跨池重复响应相关中位数约 0.05–0.06，信号可靠性也需关注。',49,410,862,13.5,MUTED,maxh=22)
bottom('这主要追回了状态拟合能力，不能把相对旧模型的改善都解释为药物响应学习。',True);done()

# 9. Architecture, clean branch diagram.
start(9,'当前模型：只补基础状态，再预测扰动响应','基础输入采用匹配的 24 h 无药对照，并非实测给药前 0 h；翻译器训练后冻结',
      '依据：11/26 实验方案。借用 chemCPA 的 MLP 与剂量模块，自建融合模型；基础翻译训练排除 17 个 PTDS 身份。',tag='当前实验 · 运行中')
for y,src,aux,target in [(159,'实测基础 RNA','预测基础蛋白','预测 ΔRNA'),(301,'实测基础蛋白','预测基础 RNA','预测 Δ蛋白')]:
    rect(48,y+21,198,69);txt(src,62,y+43,170,17,NAVY,True,maxh=29)
    arrow(253,y+56,292)
    rect(301,y+21,207,69,BLUE);txt('冻结的基础翻译器',314,y+31,181,14,MUTED,maxh=22);txt(aux,314,y+58,181,17,NAVY,True,maxh=28)
    arrow(516,y+56,558)
    rect(568,y+21,161,69,PALE);txt('门控融合',584,y+43,129,18,TEAL,True,maxh=29)
    # Original measured state follows a separate bypass into fusion.
    line(147,y+21,147,y+3,TEAL,1.4);line(147,y+3,648,y+3,TEAL,1.4);line(648,y+3,648,y+21,TEAL,1.4)
    txt('原始组学保留',332,y-18,169,12.5,TEAL,maxh=19)
    arrow(736,y+56,775);rect(784,y+21,128,69,PALE);txt(target,795,y+43,110,17,TEAL,True,maxh=29)
    txt('药物表示＋剂量 → 响应预测模块',568,y+99,344,13.5,MUTED,maxh=21)
bottom('检验跨组学先验表示是否有帮助；输入中没有处理后的另一组学。');done()

# 10. Running study configuration.
start(10,'正式实验正在跑，结果尚未汇总','实验代码、数据包及 CPU 流程试跑已完成；当前等待 5090 正式训练结果',
      '依据：11/26 实验包说明与流程复核；运行状态由用户于 11/27 提供。CPU 试跑不作效果结论。',tag='当前实验 · 运行中')
txt('两条路线',48,156,410,19,NAVY,True,maxh=30)
rect(48,198,410,83);txt('RNA 响应',63,208,380,17,TEAL,True,maxh=28);txt('1,011 条件 → 2,000 个基因<br/>sci-Plex3，MCF7，24 h',63,238,380,15,maxh=43)
rect(48,297,410,93);txt('蛋白响应',63,307,380,17,TEAL,True,maxh=28);txt('1,380 条件 → 331 个主目标<br/>另评估 17 个 Nature SHAP 候选蛋白',63,337,380,15,maxh=43)
txt('公平对照',502,156,410,19,NAVY,True,maxh=30)
for y,title,body in [(203,'仅状态 / 单组学','区分状态拟合和非线性模型自身的收益'),(265,'容量匹配双分支','检查是否只是模型参数增加'),(327,'真实配对 / 打乱配对','检查收益是否依赖跨组学对应关系')]:
    txt(title,502,y,410,17,TEAL,True,maxh=27);txt(body,502,y+29,410,15,maxh=25)
txt('统一预算：3 个初始化种子；最多 200 轮；验证集早停。',49,410,862,15,MUTED,maxh=23)
bottom('当前不展示收益百分比；必须等完整消融与独立复算后再判断是否有效。',True);done()

# 11. Metrics as a concise mapping, not a dense statistics lecture.
start(11,'评估重点：预测对“变化”，并排除额外容量的解释','先看跨组学分支是否同时优于单组学和容量匹配对照，再看结果是否稳定',
      '依据：当前实验包评估协议。历史药物测试划分已查看，当前定位为探索性比较。')
table(['评价设计','为什么这样做'],[
    ['主指标：变化量 ΔMSE','避免基础丰度相似掩盖响应预测错误'],
    ['条件先在药物内平均，再药物等权','避免重复多、剂量多的药物主导成绩'],
    ['3 个种子＋药物配对 bootstrap','报告误差降低及 95% 区间，检查波动'],
    ['RNA 再做药物＋对照池联合留出','检查提升是否依赖已经见过的实验背景'],
],[370,494],size=16,rowh=[42,47,47,47,47])
txt('辅助指标：ΔMAE、ΔPearson、方向准确率；候选蛋白逐个报告误差与观测数。',49,408,862,14.5,MUTED,maxh=23)
bottom('测试缺失标签不插补；RNA 首轮仅 MCF7，暂不声称跨细胞系泛化。',True);done()

# 12. Concrete follow-through with negative-result branch preserved.
start(12,'下一步：先确认有没有增益，再决定怎样改模型','按“回收结果 → 复核比较 → 分析原因 → 独立验证”的顺序推进',
      '计划依据：工作记录 §6.5、当前实验方案；本页均为待开展工作。',tag='下一步计划')
for y,n,title,body in [(157,'01','回收并复算正式结果','核对训练日志、最佳权重和预测文件；形成逐药物、逐蛋白结果表'),(227,'02','判断跨组学增益是否稳定','同时检查单组学、容量匹配、打乱配对和留池结果；不挑最好种子'),(297,'03','解释哪些蛋白受益、哪些没有','检查基础翻译质量、平台偏移与缺失；分析 17 个预指定候选蛋白'),(367,'04','根据结果安排下一轮验证','若有稳定增益，做新外层划分／独立批次；若无增益，先定位瓶颈')]:
    txt(n,48,y,55,26,TEAL,True,maxh=38);txt(title,112,y,800,18,NAVY,True,maxh=29);txt(body,112,y+31,800,15,maxh=28)
bottom('下一次汇报目标：给出“是否提升、在哪些条件提升、证据是否稳健”的明确回答。');done()

c.save()
reader=PdfReader(OUT);assert len(reader.pages)==12
text='\n\n'.join('PAGE '+str(i+1)+'\n'+p.extract_text() for i,p in enumerate(reader.pages))
for key in ['21.76%','36.41%','21.27%','3.28%','10.05%','0.03%','17 个','运行中','尚未汇总','2026.11.27']:
    assert key in text,key
(QA/'extracted.txt').write_text(text,encoding='utf-8')
(QA/'layout.json').write_text(json.dumps(boxes,ensure_ascii=False,indent=2),encoding='utf-8')
(QA/'verification.json').write_text(json.dumps({'pages':12,'size':[W,H],'pdf':str(OUT),'reference_date':'2026-11-05','report_date':'2026-11-27','status':'formal experiment running per user; no formal results claimed','text_checks':'passed','visual_review':'pending'},ensure_ascii=False,indent=2),encoding='utf-8')
print(str(OUT))
