from pathlib import Path
import re,json
from xml.sax.saxutils import escape
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,KeepTogether
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
folder=ROOT/'outputs/weekly_report'
raw=(folder/'近期工作汇报_逐页讲稿_20261127.txt').read_text(encoding='utf-8')
out=folder/'近期工作汇报_逐页讲稿_20261127.pdf'
for name,file in [('YaHei','msyh.ttc'),('YaHei-Bold','msyhbd.ttc')]:
    pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file,subfontIndex=0))
pdfmetrics.registerFontFamily('YaHei',normal='YaHei',bold='YaHei-Bold')
body=ParagraphStyle('body',fontName='YaHei',fontSize=10.5,leading=17,spaceAfter=8,wordWrap='CJK',textColor=HexColor('#24344A'))
heading=ParagraphStyle('heading',parent=body,fontName='YaHei-Bold',fontSize=17,leading=24,spaceAfter=15,textColor=HexColor('#17366F'),keepWithNext=True)
sub=ParagraphStyle('sub',parent=body,fontName='YaHei-Bold',fontSize=11.5,leading=19,spaceBefore=5,spaceAfter=7,textColor=HexColor('#00878B'),keepWithNext=True)
story=[];started=False
for line in raw.splitlines():
    if not line.strip():continue
    if line.startswith('近期工作汇报逐页讲稿'):continue
    if line.startswith('使用方式：'):
        intro=line;continue
    if line.startswith('【第') or line.startswith('【会前'):
        if started:story.append(PageBreak())
        started=True;story.append(Paragraph(escape(line.strip('【】')),heading))
        if line.startswith('【第1页'):
            story.append(Paragraph(escape(intro),body))
        continue
    if line in ['现场讲法','问题与回答','内部事实依据']:
        story.append(Paragraph(line,sub));continue
    text=escape(line)
    if line.startswith('问：') and '答：' in line:
        q,a=line.split('答：',1);text='<b>'+escape(q)+'</b><br/>答：'+escape(a)
    story.append(Paragraph(text,body))
def footer(c,d):
    c.setFont('YaHei',8);c.setFillColor(HexColor('#647994'))
    c.drawString(42,25,'近期工作汇报讲稿 · 对应 11 页修订版 · 2026.11.27')
    c.drawRightString(A4[0]-42,25,str(d.page))
doc=SimpleDocTemplate(str(out),pagesize=A4,leftMargin=44,rightMargin=44,topMargin=40,bottomMargin=44,title='近期工作汇报逐页讲稿',author='廖迪')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
r=PdfReader(out);text='\n'.join(p.extract_text() for p in r.pages)
for term in ['岭回归','池均值','0.0631','0.0548','chemCPA','MSE','训练药物平均响应','每蛋白训练均值']:
    assert term in text,term
qa=ROOT/'tmp/pdfs/speaker_notes_20261127';qa.mkdir(parents=True,exist_ok=True)
(qa/'extracted.txt').write_text(text,encoding='utf-8')
print(json.dumps({'pdf':str(out),'pages':len(r.pages),'characters':len(raw)},ensure_ascii=False))
