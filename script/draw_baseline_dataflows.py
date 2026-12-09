"""Deterministic, editable scientific workflow figures for the two baseline rounds."""
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import html,math,json
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/weekly_report/figures';OUT.mkdir(parents=True,exist_ok=True)
W,H=2800,1800
FONT='C:/Windows/Fonts/msyh.ttc';BOLD='C:/Windows/Fonts/msyhbd.ttc'
INK='#17283F';MUTED='#53657B';BLUE='#2463A7';TEAL='#087F81';PURPLE='#7450A7';ORANGE='#B76816';GREEN='#21804B'

class Figure:
    def __init__(self,title,subtitle):
        self.im=Image.new('RGB',(W,H),'#F7F9FC');self.d=ImageDraw.Draw(self.im)
        self.svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}"><rect width="100%" height="100%" fill="#F7F9FC"/>']
        self.txt(80,50,title,56,INK,True)
        self.txt(82,130,subtitle,27,MUTED)
    def txt(self,x,y,t,size=28,color=INK,bold=False):
        font=ImageFont.truetype(BOLD if bold else FONT,size)
        for i,line in enumerate(t.split('\n')):
            yy=y+i*round(size*1.48)
            self.d.text((x,yy),line,font=font,fill=color,anchor='lt')
            self.svg.append(f'<text x="{x}" y="{yy+size*.87}" font-family="Microsoft YaHei, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{html.escape(line)}</text>')
    def box(self,x,y,w,h,title,body='',color=BLUE,fill='#FFFFFF',size=28):
        self.d.rounded_rectangle((x,y,x+w,y+h),radius=18,fill=fill,outline=color,width=2)
        self.svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="18" fill="{fill}" stroke="{color}" stroke-width="2"/>')
        title_size=30 if w>=450 else 28
        while self.d.textlength(title,font=ImageFont.truetype(BOLD,title_size))>w-36:title_size-=1
        assert title_size>=23,(title,w,title_size)
        assert self.d.textlength(title,font=ImageFont.truetype(BOLD,title_size))<=w-36,(title,w)
        self.txt(x+20,y+18,title,title_size,color,True)
        if body:
            while max(self.d.textlength(t,font=ImageFont.truetype(FONT,size)) for t in body.split('\n'))>w-40:size-=1
            assert size>=22,(title,body,size)
            assert 63+len(body.split('\n'))*round(size*1.48)<=h+12,(title,body,h)
            self.txt(x+20,y+66,body,size,INK)
    def arrow(self,points,color=BLUE,dashed=False,width=4):
        for a,b in zip(points[:-1],points[1:]):
            if dashed:
                dist=math.dist(a,b);u=((b[0]-a[0])/dist,(b[1]-a[1])/dist)
                for k in range(0,int(dist),18):
                    end=min(k+10,dist);self.d.line((a[0]+k*u[0],a[1]+k*u[1],a[0]+end*u[0],a[1]+end*u[1]),fill=color,width=width)
            else:self.d.line([a,b],fill=color,width=width)
        a,b=points[-2:];angle=math.atan2(b[1]-a[1],b[0]-a[0]);tip=[b,(b[0]-15*math.cos(angle-.45),b[1]-15*math.sin(angle-.45)),(b[0]-15*math.cos(angle+.45),b[1]-15*math.sin(angle+.45))]
        self.d.polygon(tip,fill=color)
        coords=' '.join(f'{x},{y}' for x,y in points);dash='stroke-dasharray="10 8"' if dashed else ''
        self.svg.append(f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" {dash}/>')
        self.svg.append(f'<polygon points="'+ ' '.join(f'{x},{y}' for x,y in tip)+f'" fill="{color}"/>')
    def legend(self,y):
        self.arrow([(88,y+14),(155,y+14)],BLUE);self.txt(174,y,'实际输入数据',25,MUTED)
        self.arrow([(460,y+14),(527,y+14)],ORANGE,True);self.txt(546,y,'实测目标：训练监督／测试比较',25,MUTED)
        self.arrow([(1100,y+14),(1167,y+14)],GREEN);self.txt(1186,y,'预测结果',25,MUTED)
    def control_bypass(self,y,color):
        self.arrow([(835,y),(835,y-15),(2470,y-15),(2470,y)],color,False,3)
        x=1750;yy=y-29;w=395;h=27
        self.d.rectangle((x,yy,x+w,yy+h),fill='#F7F9FC')
        self.svg.append(f'<rect x="{x}" y="{yy}" width="{w}" height="{h}" fill="#F7F9FC"/>')
        self.txt(x+10,yy+2,'目标面板的对照 C：直接加回',22,color)
    def save(self,stem):
        self.im.save(OUT/f'{stem}.png',dpi=(220,220))
        (OUT/f'{stem}.svg').write_text('\n'.join(self.svg+['</svg>']),encoding='utf-8')
        small=self.im.resize((1400,900));small.save(OUT/f'{stem}_preview.png')

def first():
    f=Figure('第一次基线｜三个预测任务的数据流','最初实验：sci-Plex3、Tahoe-HS578T、ProCan 与 PTDS；不同来源分别建模')
    f.legend(191)
    for x,t in [(80,'01  数据集'),(620,'02  匹配与质控'),(1110,'03  输入 X 与实测目标 y'),(1730,'04  训练模型'),(2220,'05  预测与评价')]:f.txt(x,253,t,27,MUTED,True)
    rows=[
        dict(y=310,col=BLUE,title='任务一｜转录组 → 扰动后转录组',source='sci-Plex3：1,011个孔级样本\nMCF7｜127个药物标签\nTahoe-HS578T：87个条件\nHS578T｜27个药物标签',qc='配对24 h溶剂对照\n同细胞／同板／同实验条件\n单细胞计数按孔汇总\n库大小归一化＋log1p',xt='X：对照转录组＋药物信息',xb='128维状态＋1,024维指纹\n＋log剂量及指纹×剂量',yt='y：处理表达 − 对照表达',yb='训练监督：2,000个基因的变化量',mt='残差 Ridge',mb='学习 X → 基因表达变化Δ',ot='预测扰动后转录组',ob='预测基因表达变化Δ ＋ 目标基因对照值\n输出：2,000个基因',split='按药物组约60/20/20\n3个固定种子；验证集选α',eval='独立测试：ΔMSE／MAE／相关\n比较不变预测、训练平均效应'),
        dict(y=690,col=TEAL,title='任务二｜基础转录组 → 基础蛋白组',source='ProCan配对细胞系数据\n920个细胞系身份\n转录组＋质谱蛋白组\n不涉及药物扰动',qc='按稳定model_id连接\n去异常／明确不合适模型\n同细胞系身份的跨研究配对\n并非同一份细胞严格分样',xt='X：基础状态转录组',xb='训练集选出5,000个基因\n不输入药物信息',yt='y：实测基础质谱蛋白组',yb='训练监督：1,002个蛋白定量特征',mt='直接多输出 Ridge',mb='学习 转录组 → 蛋白丰度',ot='预测基础状态蛋白组',ob='直接输出丰度向量\n1,002个蛋白定量特征',split='训练577／验证145／测试181\n另留出17个PTDS重叠身份',eval='独立测试：MSE／MAE／相关\n比较训练集蛋白均值'),
        dict(y=1070,col=PURPLE,title='任务三｜蛋白组 → 扰动后蛋白组',source='PTDS：1,380条条件记录\n63个药物标签\n18个细胞培养标签\n24 h单药质谱蛋白组',qc='匹配细胞／时间／仪器\n及实验分组的溶剂对照\n正强度log2；重复汇总\n保留缺失掩码；排已知牛源条目',xt='X：对照蛋白组＋药物信息',xb='128维状态＋881维药物指纹\n＋剂量相关项',yt='y：实测处理蛋白组 − 对照蛋白组',yb='训练监督：331个蛋白定量条目',mt='残差 Ridge',mb='学习 X → Δ蛋白丰度',ot='预测扰动后蛋白组',ob='预测Δ丰度 ＋ 目标条目对照值\n输出：331个蛋白定量条目',split='按药物组约60/20/20\n3个固定种子；验证集选α',eval='独立测试：掩码内Δ误差／相关\n比较不变预测、训练平均效应')]
    for r in rows:
        y=r['y']+30;c=r['col']
        f.box(80,y,480,320,r['title'],r['source'],c,size=27)
        f.box(620,y,430,320,'处理与对照／组学配对',r['qc'],c,size=26)
        f.box(1110,y,560,142,r['xt'],r['xb'],c,size=27)
        f.box(1110,y+193,560,130,r['yt'],r['yb'],ORANGE,'#FFF8ED',size=25)
        f.box(1730,y,430,142,r['mt'],r['mb'],c,'#EDF3FA',size=29)
        f.box(1730,y+193,430,130,'训练／验证划分',r['split'],MUTED,'#F0F3F7',size=23)
        f.box(2220,y,500,142,r['ot'],r['ob'],GREEN,'#EEFAF2',size=25)
        f.box(2220,y+193,500,130,'测试集评价',r['eval'],GREEN,size=24)
        f.arrow([(560,y+80),(620,y+80)],c)
        f.arrow([(1050,y+80),(1110,y+80)],c)
        f.arrow([(1050,y+245),(1110,y+245)],ORANGE,True)
        f.arrow([(1670,y+70),(1730,y+70)],c)
        f.arrow([(1670,y+245),(1698,y+245),(1698,y+120),(1730,y+120)],ORANGE,True,3)
        f.arrow([(2160,y+70),(2220,y+70)],GREEN)
        f.arrow([(2470,y+142),(2470,y+193)],GREEN)
        f.arrow([(1390,y+323),(1390,y+340),(2490,y+340),(2490,y+323)],ORANGE,True,3)
        f.arrow([(1945,y+193),(1945,y+142)],MUTED,True,3)
        if r['y']!=690:f.control_bypass(y,c)
    f.box(80,1490,2640,228,'读图要点','① 实测处理表达只用于监督和评价，不作为预测输入；特征筛选、填补和标准化只由训练集确定。\n② 任务一、三的输入是24 h溶剂对照参照，并非同一样本实测0 h；预测变化量后再加回对照。\n③ 图中蛋白数量是每条表达谱的输出特征数，不是单细胞数；面板数量按主划分展示。',MUTED,'#EEF2F7',size=28)
    f.save('baseline_01_initial_dataflow')

def expanded():
    f=Figure('扩充数据基线｜新增队列的数据流','第二阶段：扩充任务一与任务三；任务二沿用ProCan结果；各来源分别训练，不含后续诊断实验')
    f.legend(191)
    f.box(80,254,2640,110,'各队列独立执行同一流程','按完整药物指纹分组约60/20/20 → 训练集选特征与标准化 → 验证集选α → 测试集评价；3个固定种子',MUTED,'#EEF2F7',size=28)
    for x,t in [(80,'新增数据集'),(620,'对照匹配与变换'),(1110,'输入 X ／监督 y'),(1730,'模型'),(2220,'预测与评价')]:f.txt(x,392,t,27,MUTED,True)
    rows=[
        (450,'任务一｜Tahoe-C3A','1,288个条件｜377个药物标签\n353个指纹组｜HepG2/C3A','14个对照池／28个对照孔\n同细胞、同板、24 h\n计数汇总 → log1p归一化','转录组','2,000个基因',BLUE),
        (695,'任务一｜LINCS-I','60,482个板内条件\n6,744个指纹组｜7个细胞背景','214个池／3,057个对照实例\n匹配细胞、转录组检测板、24 h\n保留原Level 3表达尺度','转录组','978个landmark基因',BLUE),
        (940,'任务一｜LINCS-II','49,104个板内条件\n1,723个指纹组｜7个细胞背景','146个池／3,198个对照实例\n匹配细胞、检测板、24 h\n检测板匹配≠培养批次已匹配','转录组','978个landmark基因',BLUE),
        (1185,'任务三｜HepG2质谱蛋白组','957条批次记录／160个药物条件\n155个指纹组｜HepG2','12个池／23个对照测量\n匹配同批次DMSO\n正值log2；缺失不作目标插补','蛋白组','2,000个蛋白定量条目',PURPLE)]
    for y,title,source,qc,omic,target,c in rows:
        f.box(80,y,480,210,title,source,c,size=26)
        f.box(620,y,430,210,'对照 C ＋ 处理 T',qc,c,size=25)
        f.box(1110,y,560,105,'X：对照状态＋药物信息','128维状态＋1,024维指纹＋剂量/交互',c,size=25)
        f.box(1110,y+130,560,80,'y：实测 T − C','',ORANGE,'#FFF8ED')
        f.txt(1360,y+153,target,25,ORANGE)
        f.box(1730,y,430,105,'普通残差Ridge／状态消融','完整输入／仅对照状态 → 预测Δ',c,'#EDF3FA',size=24)
        f.box(2220,y,500,105,'加回对照 → 处理后'+omic,target,GREEN,'#EEFAF2',size=26)
        f.box(1730,y+130,990,80,'测试：ΔMSE／MAE／相关；按药物组汇总','',GREEN)
        f.arrow([(560,y+60),(620,y+60)],c)
        f.arrow([(1050,y+60),(1110,y+60)],c)
        f.arrow([(1050,y+170),(1110,y+170)],ORANGE,True)
        f.arrow([(1670,y+55),(1730,y+55)],c)
        f.arrow([(1670,y+170),(1698,y+170),(1698,y+88),(1730,y+88)],ORANGE,True,3)
        f.arrow([(1670,y+170),(1730,y+170)],ORANGE,True,3)
        f.arrow([(2160,y+55),(2220,y+55)],GREEN)
        f.arrow([(2470,y+105),(2470,y+130)],GREEN)
        f.control_bypass(y,c)
    f.box(80,1450,860,126,'原任务一结果保留','sci-Plex3：1,011行 ＋ Tahoe-HS578T：87行',BLUE,'#EEF4FC',size=26)
    f.box(970,1450,860,126,'任务二本轮未扩充','ProCan：920个细胞系身份；原Ridge结果保留',TEAL,'#EDFAF8',size=26)
    f.box(1860,1450,860,126,'原任务三结果保留','PTDS：1,380条条件级蛋白组记录',PURPLE,'#F5F0FC',size=26)
    f.box(80,1605,2640,150,'扩充后的资源规模 ≠ 合并模型的训练规模','任务一：111,972行／8个细胞背景；任务三：2,337行／19个培养标签。各来源分别训练，重复测量不等于独立扰动。\n新增4队列 × 3划分＝12轮基线；比较不变预测、训练均值和仅状态Ridge。HSP90的6个条件完成准备但未入模。',MUTED,'#EEF2F7',size=27)
    f.save('baseline_02_expanded_dataflow')

if __name__=='__main__':
    first();expanded()
    print(json.dumps({'figures':[str(OUT/f'{s}.png') for s in ['baseline_01_initial_dataflow','baseline_02_expanded_dataflow']]},ensure_ascii=True))
