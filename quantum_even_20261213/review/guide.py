"""Create a Chinese reader's guide and attach the typeset proof. Windows fonts."""
from pathlib import Path
from math import comb
import sys
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from pypdf import PdfReader,PdfWriter
from io import BytesIO
here=Path(__file__).resolve().parent
proof,out=map(Path,sys.argv[1:3])
for font,face in [('CN','msyh.ttc'),('B','msyhbd.ttc'),('M','cambria.ttc')]:
    pdfmetrics.registerFont(TTFont(font,'C:/Windows/Fonts/'+face,subfontIndex=0))
W,H=A4
buff=BytesIO()
c=Canvas(buff,pagesize=A4)
ink='#0B2538'
gray='#425961'
teal='#00695C'
copper='#BC501D'
blue='#355BA4'
rule='#CDDDDF'
def line(x,y,xx,yy,col=rule,size=.65):
    c.setStrokeColor(HexColor(col));c.setLineWidth(size)
    c.line(x,H-y,xx,H-yy)
def write(x,y,s,sz=10,f='CN',col=ink,align='l'):
    spans=[]
    for ch in s:
        ff=f if pdfmetrics.getFont(f).face.charToGlyph.get(ord(ch)) else 'M'
        assert pdfmetrics.getFont(ff).face.charToGlyph.get(ord(ch)) or ch==' ',ch
        if not spans or spans[-1][0]!=ff:
            spans.append([ff,''])
        spans[-1][1]+=ch
    width=sum(pdfmetrics.stringWidth(t,ff,sz) for ff,t in spans)
    if align=='c': x-=width/2
    if align=='r': x-=width
    assert x>=25 and x+width<=W-25,(s,x,width)
    for ff,t in spans:
        c.setFillColor(HexColor(col));c.setFont(ff,sz);c.drawString(x,H-y,t)
        x+=pdfmetrics.stringWidth(t,ff,sz)

write(46,50,'量子查询复杂度    /    研究导读',10,'B',teal)
write(W-46,50,'2026.12.13',10,'CN',gray,'r')
line(46,65,W-46,65)
write(46,111,'恰好只需一半查询的计数问题',24,'B')
write(46,142,'输入长 2T 位，答案只取决于 1 的个数。要求每个输入都答对，排除答案恒定的情况。',11,'CN',gray)
write(46,184,'12 位输入中有 12 个这样的函数',13,'B')
write(46,206,'下图是一例。恰有 3、5、7 或 9 个 1 时接受，精确量子算法恰需 6 次查询。',11)
def dot(x,y,r,col):
    c.setFillColor(HexColor(col))
    c.circle(x,H-y,r,stroke=0,fill=1)
base=344
line(52,base,W-52,base,rule)
for i in range(13):
    x=68+i*(W-136)/12
    accepted=i in (3,5,7,9)
    color=teal if accepted else '#CBDADC'
    height=max(2,100*comb(12,i)/924)
    c.setFillColor(HexColor(color))
    c.rect(x-10,H-base,20,height,stroke=0,fill=1)
    write(x,base+19,str(i),10,'B' if accepted else 'CN',teal if accepted else gray,'c')
    if 3<=i<=9:
        write(x,base-height-7,str(comb(12,i)),8,'CN',teal if accepted else gray,'c')
dot(53,390,4,teal)
write(64,393,'接受',9,'CN',gray)
dot(113,390,4,'#CBDADC')
write(124,393,'拒绝',9,'CN',gray)
write(W-46,393,'横轴为 1 的个数，柱高为相应的输入数。',9,'CN',gray,'r')
line(46,415,W-46,415)
write(46,450,'01    全部解的形式',13,'B',teal)
write(46,476,'把覆盖较少重量层的答案记为接受。选一个整数 v，满足 1 ≤ v ≤ T。',11)
write(46,496,'只在 T − v + 1、T − v + 3、…、T + v − 1 这些重量上接受。允许互换两个答案。',11)
write(46,520,'第 2 至 6 节给出通用算法。对任意长度 2T，上述 T 种选择各自对应一对互补函数。',10,'CN',gray)
write(46,558,'02    其他非恒定排列至少需要 T + 1 次',13,'B',teal)
write(46,584,'从中央向两侧看，两边的答案必须同步交替。一旦答案开始重复，此后就不能',11)
write(46,604,'再变。否则同一层上的部分概率既不能超过 1，又必须大于 43/40。',11)
write(46,628,'第 7、8 节给出解析证明，无需枚举。另附有限规模的精确算术检验，供查错。',10,'CN',gray)
write(46,668,'03    结论的边界',13,'B',copper)
write(46,694,'本稿覆盖所有偶数长度、对每个输入都要求正确的对称布尔函数。',10.5)
write(46,715,'部分重量未指定时仍有未决情形。查询次数不能直接换算成硬件运行时间。',10.5)
line(46,757,W-46,757)
write(46,779,'AI 辅助研究稿，未经外部同行评审。英文证明从下一页开始，页码自 1 起。',9,'CN',gray)
write(46,799,'本地复算包保留了证明、源代码、精确结果和前期错误记录。',9,'CN',gray)
c.showPage()
c.save()
buff.seek(0)
doc=PdfWriter()
doc.append(PdfReader(buff))
doc.append(PdfReader(proof))
doc.add_metadata({'/Title':'对称布尔函数的精确量子查询分类 / Exact quantum queries at half the input length for symmetric Boolean functions','/Author':'Research draft'})
doc.write(out)
print(len(doc.pages),out)
