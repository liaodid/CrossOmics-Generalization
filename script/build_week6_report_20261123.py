"""Week-six report: original baselines plus a plain-language TabPFN reading."""
from pathlib import Path
import json
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, Color, white
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, Table, TableStyle
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs/weekly_report/第六周汇报_首次基线与TabPFN_20261123.pdf'
QA = ROOT / 'tmp/pdfs/week6_20261123'
QA.mkdir(parents=True, exist_ok=True)
pdfmetrics.registerFont(TTFont('YaHei', 'C:/Windows/Fonts/msyh.ttc', subfontIndex=0))
pdfmetrics.registerFont(TTFont('YaHei-Bold', 'C:/Windows/Fonts/msyhbd.ttc', subfontIndex=0))
pdfmetrics.registerFontFamily('YaHei', normal='YaHei', bold='YaHei-Bold', italic='YaHei', boldItalic='YaHei-Bold')
W, H = 960, 540
NAVY, TEAL, INK, MUTED = map(HexColor, ['#17366F', '#00878B', '#2D3A4B', '#647994'])
BLUE, LINE, PALE, AMBER, ORANGE = map(HexColor, ['#EDF3FA', '#D6E2F1', '#E4F3F2', '#FFF5E3', '#A8650D'])
c = canvas.Canvas(str(OUT), pagesize=(W, H), pageCompression=1)
c.setTitle('第六周研究汇报：首次线性基线与TabPFN文献启发')
c.setAuthor('廖迪 · 杭州电子科技大学')
c.setSubject('首次线性基线；文献与后续计划')
boxes = []
page_no = 0

def para(text, x, y, width, size=15, color=INK, bold=False, leading=None, max_h=None):
    style = ParagraphStyle('p', fontName='YaHei-Bold' if bold else 'YaHei', fontSize=size,
                           leading=leading or size * 1.43, textColor=color, wordWrap='CJK',
                           spaceBefore=0, spaceAfter=0, allowWidows=0, allowOrphans=0)
    p = Paragraph(text, style)
    _, height = p.wrap(width, 1000)
    if max_h is not None and height > max_h + 0.1:
        raise ValueError(f'Page {page_no} overflow {height:.1f}>{max_h}: {text[:75]}')
    if y + height > H - 12:
        raise ValueError(f'Page {page_no} out of page: {text[:75]}')
    p.drawOn(c, x, H - y - height)
    boxes.append(dict(page=page_no, x=x, y=y, width=width, height=height, text=text))
    return height

def rect(x, y, w, h, color=BLUE, radius=8, stroke=None):
    c.setFillColor(color)
    c.setStrokeColor(stroke or color)
    c.roundRect(x, H-y-h, w, h, radius, fill=1, stroke=bool(stroke))

def line(x1, y1, x2, y2, color=LINE, width=1):
    c.setStrokeColor(color); c.setLineWidth(width)
    c.line(x1, H-y1, x2, H-y2)

def arrow(x1, y, x2, color=TEAL):
    line(x1, y, x2, y, color, 1.8)
    line(x2-6, y-4, x2, y, color, 1.8)
    line(x2-6, y+4, x2, y, color, 1.8)

def start(n, tag, title, sub, source, source_url=None):
    global page_no
    page_no = n
    c.setFillColor(white); c.rect(0, 0, W, H, stroke=0, fill=1)
    para('第六周研究汇报  /  ' + tag, 48, 25, 700, 12, TEAL, True)
    para(title, 48, 52, 870, 27, NAVY, True, max_h=40)
    para(sub, 48, 99, 864, 13.5, MUTED, max_h=21)
    line(48, 129, 912, 129)
    para(source, 48, 503, 800, 8.5, MUTED, max_h=25)
    if source_url:
        c.linkURL(source_url, (48, 11, 850, 39), relative=0, thickness=0)
    para(f'{n} / 7', 858, 503, 54, 10, MUTED)

def ribbon(text, caution=False):
    rect(48, 447, 864, 42, AMBER if caution else PALE, 6)
    para(text, 61, 453, 838, 14, ORANGE if caution else TEAL, leading=18.5, max_h=37)

def table(headers, rows, x, y, widths, size=13.5, row_heights=None):
    def p(s, head=False):
        return Paragraph(str(s), ParagraphStyle('t', fontName='YaHei-Bold' if head else 'YaHei',
                         fontSize=size, leading=size*1.3, wordWrap='CJK', textColor=NAVY if head else INK))
    data = [[p(h, True) for h in headers]] + [[p(v) for v in row] for row in rows]
    t = Table(data, colWidths=widths, rowHeights=row_heights, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('BACKGROUND', (0,0), (-1,0), BLUE),
        ('ROWBACKGROUNDS', (0,1), (-1,-1), [white, HexColor('#F7F9FC')]),
        ('VALIGN', (0,0), (-1,-1), 'MIDDLE'),
        ('LEFTPADDING', (0,0), (-1,-1), 9), ('RIGHTPADDING', (0,0), (-1,-1), 8),
        ('TOPPADDING', (0,0), (-1,-1), 7), ('BOTTOMPADDING', (0,0), (-1,-1), 7),
        ('LINEBELOW', (0,0), (-1,0), 0.7, LINE),
        ('LINEBELOW', (0,1), (-1,-1), 0.4, LINE),
    ]))
    tw, th = t.wrap(sum(widths), 1000)
    if y+th > 439:
        raise ValueError(f'Table overflow page {page_no}: {y+th}')
    t.drawOn(c, x, H-y-th)
    boxes.append(dict(page=page_no, x=x, y=y, width=tw, height=th, text='TABLE'))
    return th

# 1. Scope, sample units and actual data flow.
start(1, '首次实验 · 数据与模型', '三个预测任务，先建立可比较的线性起点',
      '廖迪 · 杭州电子科技大学  |  首次线性基线、评价标准与文献启发',
      '依据：第六周工作记录 §6.1-6.2；首次实验各任务配置、预测与独立复核记录。')
para('实际使用的数据', 59, 142, 285, 13, TEAL, True)
para('模型输入 → 预测方式', 363, 142, 300, 13, TEAL, True)
para('模型输出', 709, 142, 190, 13, TEAL, True)
lanes = [
    (167, '任务一：转录组 → 用药后转录组',
     'sci-Plex3：MCF7，1,011孔／127药物标签<br/>Tahoe：HS578T，87条件／27药物标签',
     '128个对照表达特征＋1,024维药物指纹<br/>＋剂量及交互项 → Ridge预测变化量',
     '2,000个基因的变化<br/>加回对照 → 24 h表达谱'),
    (252, '任务二：基础转录组 → 基础蛋白组',
     'ProCan：920个细胞系身份<br/>923个交集，剔除1个异常及2个EBV模型',
     '5,000个基因表达值 → 直接Ridge<br/>基础状态按身份配对；无药物输入',
     '1,002个蛋白定量特征<br/>对应的基础丰度'),
    (337, '任务三：蛋白组 → 用药后蛋白组',
     'PTDS：1,380条条件记录／63药物标签<br/>18个培养标签；3,131个处理测量汇总',
     '128个对照蛋白特征＋881维药物指纹<br/>＋剂量相关项 → Ridge预测变化量',
     '331个蛋白定量条目<br/>加回对照 → 24 h表达谱'),
]
for y, label, data, model, output in lanes:
    rect(48, y, 292, 75, BLUE)
    rect(352, y, 328, 75, HexColor('#F3F7FA'))
    rect(698, y, 214, 75, PALE)
    para(label, 59, y+6, 274, 13.8, NAVY, True, max_h=21)
    para(data, 59, y+29, 274, 13, leading=18, max_h=38)
    para(model, 363, y+17, 309, 13.8, leading=20, max_h=43)
    para(output, 709, y+17, 192, 14, leading=21, max_h=44)
    arrow(341, y+37, 351); arrow(681, y+37, 697)
para('药物指纹＝药物结构的数字编码；三个任务各自训练，已在本地CPU完成，尚未做跨组学联合训练。', 48, 421, 864, 13.5, MUTED)
ribbon('<b>一行是一个表达谱样本，一列是一个基因／蛋白定量特征。</b> 331不是331个细胞或样本；本轮质谱测量来自细胞群体。')
c.showPage()

# 2. Preprocessing and grouped splits.
start(2, '首次实验 · 预处理与划分', '先匹配对照，再把真正未见的对象留作测试',
      '训练集拟合模型，验证集选择参数，测试集最后评分；所有特征筛选与标准化仅用训练集。',
      '依据：第六周工作记录 §6.2.1-6.2.3；固定主划分。α由验证集选择：任务一、三100，任务二10,000。')
para('如何把原始测量变成可学习的数值', 48, 145, 407, 16.5, NAVY, True)
para('<b>转录组：</b>同孔单细胞计数先求和，再按总量缩放至10,000，最后取自然对数：<br/>ln[1＋10,000 × 某基因计数／该孔总计数]。<br/>这叫“库大小归一化＋log1p”：校正测序总量差异，并压缩极大的数值；不是把每孔变成单个细胞。',
     48, 178, 407, 14.2, leading=20, max_h=103)
para('<b>蛋白组：</b>PTDS正强度取log2，再汇总已测重复；排除8行已知牛源条目。ProCan转录组已为log2(TPM＋1)，不再重复取log。蛋白目标缺失值不填0，只在实测位置评分。',
     48, 288, 407, 14.2, leading=20, max_h=84)
para('<b>对照匹配：</b>均匹配细胞与时间；转录组按板／重复，PTDS按仪器及实验分组。三队列分别形成16、14、27个对照池。',
     48, 376, 407, 13.8, leading=19, max_h=60)
line(471, 146, 471, 431)
para('每个数据集内部独立划分', 489, 145, 423, 16.5, NAVY, True)
table(['数据集', '训练', '验证', '测试'], [
    ['sci-Plex3（孔）', '598', '207', '206'],
    ['Tahoe（条件）', '48', '18', '21'],
    ['PTDS（记录）', '818', '288', '274'],
    ['ProCan（细胞系）', '577', '145', '181'],
], 489, 179, [177,82,82,82], 13.2, [30,30,30,30,30])
para('<b>任务一、三：</b>按药物组约60%／20%／20%划分，同药物所有剂量和重复进入同一集合。两套转录组各自划分，无需先取药物交集。',
     489, 339, 423, 13.8, leading=19, max_h=58)
para('<b>任务二：</b>按细胞系及亲缘关联组划分，另留出17个PTDS重叠身份；共577＋145＋181＋17＝920。',
     489, 402, 423, 13.5, leading=18, max_h=37)
ribbon('任务一、三检验“已知细胞背景中的新药物”，允许共用匹配对照池；不是跨批次或新细胞系测试。<br/>对照是24 h未处理／溶剂对照，不是同一份样本实测0 h；ProCan是跨研究的细胞系身份配对。', True)
c.showPage()

# 3. Metric interpretation and baselines.
start(3, '首次实验 · 评价标准', '误差要小，也要比“简单猜测”更好',
      'Ridge＝带权重约束的线性回归：在拟合数据的同时限制过大的系数，以减轻小样本、高维输入下的过拟合。',
      '依据：第六周工作记录 §6.2.2、§6.2.4；指标在变换后的表达尺度计算，不是原始分子计数。')
rect(48, 145, 414, 146, BLUE)
para('MSE和MAE：到底差了多少', 62, 156, 385, 17, NAVY, True)
para('<b>MAE</b>＝绝对误差的平均值，越小越好。<br/><b>MSE</b>＝平方误差的平均值，更重罚大错误。<br/>例如3个预测的绝对误差是1、1、4：<br/>MAE＝(1＋1＋4)／3＝2；MSE＝6。',
     62, 189, 385, 15, leading=22, max_h=94)
para('相关系数：变化模式是否一致', 48, 308, 414, 17, NAVY, True)
para('<b>Pearson</b>看数值变化是否同步；<b>Spearman</b>看高低排序是否一致。相关高仍可能有幅度误差，所以不能替代MSE。<br/><b>R²</b>看相对测试集常数预测解释了多少变异；可为负值，不是准确率。',
     48, 342, 414, 14.5, leading=21, max_h=90)
para('任务一、三：先预测变化量Δ', 491, 145, 421, 17, NAVY, True)
para('Δ＝处理表达－对照表达；预测处理后表达＝对照＋预测Δ。“残差Ridge”这里就是预测这个差值。<br/><b>比较对象：</b>①不变预测（Δ＝0）；②训练药物平均效应。PTDS使用按细胞分别计算的平均效应。',
     491, 179, 421, 14.5, leading=21, max_h=106)
para('怎样汇总成绩，避免重复多的药物占便宜', 491, 295, 421, 16, NAVY, True)
para('<b>任务一、三：</b>每条件跨基因／蛋白算误差 → 同药物内平均 → 每药物等权。ΔPearson先逐条件算，再取药物组均值的中位数。<br/><b>任务二：</b>每个蛋白跨测试细胞系计算，报告MSE均值、相关及R²中位数；比较对象是训练细胞系的蛋白均值。',
     491, 328, 421, 14, leading=20, max_h=106)
ribbon('<b>误差下降＝1－模型MSE／比较对象MSE。</b> 下降20%表示比该基线少了五分之一的均方误差，不是80%准确率。<br/>不同数据集尺度不同，MSE不直接横比；两类任务的相关计算方向也不同。')
c.showPage()

# 4. Original results only.
start(4, '首次实验 · 结果与结论', 'sci-Plex3与PTDS均有改善，Tahoe随划分波动',
      '以下为主划分测试成绩。误差降低尚不能单独归因于药物结构；原PTDS仍需补做仅状态Ridge对照。',
      '依据：perturbation-baselines / procan-task2 的metrics_summary及三种子汇总；均为保存的首次实验结果。')
table(['任务／数据', '不变预测\nΔMSE', '平均效应\nΔMSE', 'Ridge\nΔMSE', '误差下降', 'ΔPearson\n中位数'], [
    ['任务一：sci-Plex3', '0.016941', '0.016377', '<b>0.012813</b>', '<b>21.76%</b>', '0.4246'],
    ['任务一：Tahoe', '0.025596', '<b>0.021262</b>', '0.021958', '<font color="#A8650D">−3.28%</font>', '0.4861'],
    ['任务三：PTDS', '0.277581', '0.113054', '<b>0.089005</b>', '<b>21.27%</b>', '0.6660'],
], 48, 145, [206,132,132,132,132,130], 13.5, [41,30,30,30])
para('三个划分的误差下降：sci-Plex3为16.04%～23.02%，PTDS为21.27%～26.86%；Tahoe为−3.28%～8.63%。<br/>划分共用同一数据池，不是独立生物学重复；PTDS三个目标面板为331／312／313个定量特征。',
     48, 282, 864, 13.2, leading=18, max_h=38)
para('任务二：基础转录组可预测部分跨细胞系的蛋白差异', 48, 326, 864, 16, NAVY, True)
table(['ProCan测试集合', 'Ridge MSE', '均值 MSE', '误差下降', 'Pearson', 'Spearman', 'R²'], [
    ['独立测试：181个', '0.333644', '0.524667', '<b>36.41%</b>', '0.5785', '0.5737', '0.3208'],
    ['PTDS身份留出：17个', '0.353193', '0.431581', '18.16%', '0.4075', '0.3848', '0.0561'],
], 48, 354, [225,112,112,109,103,103,100], 13, [26,27,27])
ribbon('Tahoe虽胜过“不变预测”，却未稳定胜过平均效应；PTDS平均效应的相关已达0.6573，Ridge主要降低了误差。<br/>17个身份留出的真实蛋白值仍来自ProCan，不能称为已在本地PTDS完成跨平台验证。', True)
c.showPage()

# 5. TabPFN mechanism.
start(5, '文献阅读 · TabPFN如何工作', '遇到新表格时，先读例题，再预测答案',
      'Hollmann等，Nature 2025：《Accurate predictions on small data with a tabular foundation model》',
      '来源：本地TabPFN论文，第1-3页、Fig.1-2；微调拓展见第7页Fig.6d及Extended Data Fig.4。点击可打开Nature原文。',
      'https://www.nature.com/articles/s41586-024-08328-6')
rect(48, 147, 257, 164, BLUE)
para('① 作者预训练：做大量练习', 62, 160, 229, 16, NAVY, True)
para('生成许多不同的合成表格；遮住部分答案，让Transformer根据带答案的行预测。<br/>此阶段更新模型参数，提前完成一次。',
     62, 194, 229, 14.5, leading=21, max_h=105)
arrow(310, 230, 331)
rect(338, 147, 327, 164, HexColor('#F3F7FA'))
para('② 新数据集：把已知样本作上下文', 352, 160, 299, 16, NAVY, True)
table(['输入特征X', '目标y'], [
    ['训练行A、B、C的特征', '已知答案'],
    ['待测行D的特征', '隐藏，待预测'],
], 352, 197, [192,107], 13.5, [29,31,31])
arrow(670, 230, 691)
rect(698, 147, 214, 164, PALE)
para('③ 预测：参数通常不变', 711, 160, 188, 16, TEAL, True)
para('读入训练行及待测行，前向计算输出D的预测。<br/>换一批例题，预测可改变；无需重新训练权重。',
     711, 194, 188, 14.5, leading=21, max_h=105)
para('“新数据集”不等于没有任何答案', 48, 332, 414, 17, NAVY, True)
para('表格可以从未参与预训练、列的含义也不同；但通常仍要提供该数据集的部分已标注样本。未见的是待测行的答案，不能把测试标签作为输入。',
     48, 366, 414, 14.5, leading=21, max_h=68)
para('“读例题”与“小样本微调”的区别', 491, 332, 421, 17, NAVY, True)
para('<b>上下文学习：</b>更换输入的例题，模型权重不变。<br/><b>微调：</b>用相关任务的数据继续训练，改变权重。论文确实展示了微调，但它是附加能力，并非主基准的必经步骤。',
     491, 366, 421, 14.5, leading=21, max_h=68)
ribbon('<b>可以概括为“借助少量标注，适应未见数据集”；主要机制是预训练＋上下文学习，通常无需小样本微调。</b><br/>小样本描述数据量，微调描述是否更新参数。新数据集仍需提供带答案的例题，不等于完全无标签预测。')
c.showPage()

# 6. Paper contributions, evidence and a clearly prospective experiment.
start(6, '文献阅读 · 贡献与研究启发', '把“通用预测能力”借过来，但先做公平的小实验',
      '论文展示的是表格预测能力；是否适合我们的高维转录组、多蛋白输出与跨平台数据，需要单独检验。',
      '来源：TabPFN论文第3-7页，Fig.4-6；主基准29个分类、28个回归数据集。右栏为本项目拟议方案，尚未运行。',
      'https://www.nature.com/articles/s41586-024-08328-6')
para('论文的贡献，用更直观的话解释', 48, 145, 414, 17, NAVY, True)
para('<b>1. 不必为每张小表从头学。</b>先从大量合成任务中学会“怎样利用例题”，把经验带到新表格。<br/><br/><b>2. 既横着看，也竖着看。</b>横向看同一样本不同特征的关系，纵向比较不同样本的同一特征；让网络利用表格结构。<br/><br/><b>3. 不只报一个数。</b>还可输出预测的概率分布。它反映不确定性，但在组学上是否可靠仍需检验。',
     48, 180, 414, 14.3, leading=20, max_h=192)
rect(48, 377, 414, 58, BLUE)
para('主基准整体优于比较方法；并非每个数据集都胜出。<br/>范围≤10,000样本、≤500特征。GPU默认分类2.8 s、<br/>回归4.8 s；这些任务耗时不含一次性预训练。',
     59, 384, 392, 13, leading=16, max_h=49)
para('对我们：优先在任务二做小规模验证', 491, 145, 421, 17, NAVY, True)
para('<b>① 保持同一评价问题。</b>沿用细胞系分组划分，测试集固定。先按训练集覆盖率和变异选20个代表性蛋白，每次预测一个蛋白。<br/><br/><b>② 控制输入和样本量。</b>在训练集内降至≤500维表达特征；比较100、200、400及全部训练样本的学习曲线。每个目标只用有实测标签的行。<br/><br/><b>③ 做公平比较。</b>相同输入下比较Ridge、树模型和冻结参数的TabPFN；另保留原5,000基因Ridge。验证集选参，用相同实测位置评估MSE、相关和R²。',
     491, 180, 421, 14.2, leading=20, max_h=233)
para('论文还展示生成相似表格与提取可复用样本表示的能力；本项目先验证预测收益，再考虑这些拓展。',
     491, 398, 421, 13, MUTED, leading=17, max_h=36)
ribbon('<b>微调证据要分清：</b>论文用不同偏移的正弦曲线任务作概念验证，相关任务越相近通常越有帮助；不是组学迁移实证。<br/>先检验冻结模型是否有收益，再考虑相关任务微调；合成数据的“因果结构”也不等于学到了真实细胞机制。', True)
c.showPage()

# 7. Other week-six material and a deliberately brief mention of later stages.
start(7, '其他进展 · 评测与数据储备', '先确认泛化问题，再扩展数据与模型',
      '本周还阅读虚拟细胞挑战赛结果，并整理尚未纳入训练的数据；以下启发与候选不计作已完成实验。',
      '来源：第六周记录 §6.3-6.7；Arc Institute《Virtual Cell Challenge 2026: Winners and Wrap-Up》。',
      'https://arcinstitute.org/news/virtual-cell-challenge-2026-wrap-up')
para('虚拟细胞挑战赛：迁移什么最有用', 48, 145, 414, 17, NAVY, True)
para('比赛给出新细胞背景的对照转录组，要求预测CRISPRi敲低后的转录组。前三名都借助其他细胞中已经测到的扰动效应，说明“找好参考，再适配新细胞”很重要。<br/><br/>冠军综合分数<b>0.4399</b>：0对应平均响应，1对应实验重复参照；不是43.99%准确率。评价还检查变化方向和差异基因集合，整体误差好不代表所有变化都找对。',
     48, 180, 414, 14.2, leading=20, max_h=165)
rect(48, 355, 414, 80, PALE)
para('<b>对我们的启发：</b>在“新细胞、已见药物”实验加入跨细胞平均效应／相似度加权迁移；新药物测试不能偷用其真实响应。质谱另需保留缺失掩码。',
     60, 365, 390, 14, leading=20, max_h=63)
para('尚未入模的数据：先解决可比性', 491, 145, 421, 17, NAVY, True)
table(['任务', '候选与主要障碍'], [
    ['一', 'GSE186341／99116／51952及未映射药物：核对批次、溶剂、结构；已有子集不能重复计数。'],
    ['二', 'HepG2、SK-BR-3、ZR-75-1：候选身份最多920→923，亲缘独立组仅→921。MCF10A仅978个实测基因的表达，需另定协议。'],
    ['三', 'HSP90：6条件仅2药物且结构待核实；Basu 78行缺原始观测掩码；Sun 27条件用t0对照。其他时点／组合用药会改变任务。'],
], 491, 178, [48,373], 13.2)
ribbon('已完成第二次数据扩充与第三次原因诊断，详细结果留待下次汇报；首次结果保留为历史起点。<br/>后续以扩充数据的固定协议作主要基准，状态Ridge作强对照，分组正则化Ridge作为待检验的强线性候选。')
c.showPage()
c.save()

reader = PdfReader(OUT)
assert len(reader.pages) == 7
texts = [p.extract_text() for p in reader.pages]
for term in ['1,011', '0.012813', '0.333644', '0.353193', '0.4399', '上下文学习', '未运行']:
    assert term in '\n'.join(texts), term
(QA / 'report_extracted.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(texts)), encoding='utf-8')
(QA / 'layout_boxes.json').write_text(json.dumps(boxes, ensure_ascii=False, indent=2), encoding='utf-8')
(QA / 'verification.json').write_text(json.dumps({
    'pdf': str(OUT), 'pages': len(reader.pages), 'page_size_points': [W,H],
    'fonts': ['Microsoft YaHei (embedded subset)', 'Microsoft YaHei Bold (embedded subset)'],
    'primary_experiment_date': '2026-11-20', 'later_experiments_date': '2026-11-22',
    'local_paper': str(ROOT / 'pdf/TabPFN.pdf'),
    'worklog': str(ROOT / 'outputs/weekly_report/硕士研究工作记录_第1至4周_截至2026-11-09.md'),
    'content_checks': 'passed: seven pages, key results and literature distinctions',
    'visual_review': 'pending rendered-page inspection',
}, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'pdf': str(OUT), 'pages': len(reader.pages), 'bytes': OUT.stat().st_size}, ensure_ascii=False))
