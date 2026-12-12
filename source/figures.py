"""Draw the two proof illustrations. Requires Python 3 and reportlab."""
from math import sqrt, pi, sin, cos, tan, atan2, hypot
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pathlib import Path

from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

# Embed the labels when the corresponding fonts are available.
fontdir = Path('/System/Library/Fonts/Supplemental')
aliases = {}
for name, filename in [('Times-Italic','Times New Roman Italic.ttf'),
                       ('Times-Roman','Times New Roman.ttf'),
                       ('Helvetica','Arial.ttf')]:
    if (fontdir / filename).exists():
        aliases[name] = 'diagram-' + name
        pdfmetrics.registerFont(TTFont(aliases[name], str(fontdir / filename)))

root = Path(__file__).resolve().parent
ink, muted, line = '#172F43', '#445D70', '#9AAEBC'
sea, teal, sand, warm = '#D6F0EB', '#006B67', '#FAEBD8', '#9A4B1F'
blue, pale = '#21577C', '#DCEAF7'
theta = pi/12
c, a = 1/sqrt(2), sin(theta)
k = sqrt(1+pi/3-sqrt(3))
r = 1/k
d = r*a
u = r*(1-c)
def start(name, size):
    g = canvas.Canvas(str(root/(name+'.pdf')), pagesize=size, invariant=1, initialFontName=aliases.get("Helvetica","Helvetica"))
    g.setTitle(name.replace('-', ' ').title())
    g.setAuthor('Geometric proof diagrams')
    g.setLineJoin(1)
    g.setLineCap(1)
    return g
def text(g, x,y,t,size=10,color=ink,font='Times-Italic',align='center'):
    g.setFont(aliases.get(font,font),size)
    g.setFillColor(HexColor(color))
    fn={'center':g.drawCentredString,'left':g.drawString,'right':g.drawRightString}[align]
    fn(x,y,t)
def stroke(g,col=ink,width=1.15,dash=None):
    g.setStrokeColor(HexColor(col)); g.setLineWidth(width)
    g.setDash(dash or [])
def dot(g,x,y,col=ink,radius=1.8):
    g.setFillColor(HexColor(col)); g.circle(x,y,radius,stroke=0,fill=1)
def arrow(g,base,end,col=teal,width=1.2,head=5):
    x0,y0=base; x1,y1=end
    ang=atan2(y1-y0,x1-x0)
    stroke(g,col,width); g.line(x0,y0,x1,y1)
    for t in (ang+.54,ang-.54):
        g.line(x1,y1,x1-head*cos(t),y1-head*sin(t))
def curveto_arc(path,x,y,R,t0,t1):
    # Cubic approximation to only 15 degrees of a circle.
    L=4*R*tan((t1-t0)/4)/3
    path.curveTo(x+R*cos(t0)-L*sin(t0),y+R*sin(t0)+L*cos(t0),
                 x+R*cos(t1)+L*sin(t1),y+R*sin(t1)-L*cos(t1),
                 x+R*cos(t1),y+R*sin(t1))
def corner(path,R):
    curveto_arc(path,-c*R,0,R,0,theta)
    curveto_arc(path,0,-c*R,R,pi/2-theta,pi/2)
def partition(g,x0,y0,s,letters=True):
    g.saveState();g.translate(x0,y0)
    g.setFillColor(HexColor(sand));g.rect(0,0,s,s,stroke=0,fill=1)
    for rot in [0,180]:
        g.saveState()
        if rot:g.translate(s,s);g.rotate(rot)
        g.setFillColor(HexColor(sea))
        p=g.beginPath();p.moveTo(0,0);p.lineTo(s*u,0);corner(p,s*r);p.close()
        g.drawPath(p,stroke=0,fill=1)
        stroke(g,teal,1.5)
        p=g.beginPath();p.moveTo(s*u,0);corner(p,s*r);g.drawPath(p)
        g.restoreState()
    stroke(g,ink,1.5);g.line(s*d,s*d,s*(1-d),s*(1-d))
    stroke(g,ink,1.15);g.rect(0,0,s,s,stroke=1,fill=0)
    for m in (d,1-d):dot(g,s*m,s*m,ink,1.9)
    if letters:
        for X,Y,t,color in [(.247,.247,'A',teal),(.75,.25,'B',warm),(.753,.753,'C',teal),(.25,.75,'D',warm)]:
            text(g,s*X,s*Y-4,t,14,color)
    g.restoreState()
def wulff(g,x,y,radius):
    g.saveState();g.translate(x,y)
    R=radius/(1-c)
    for j in range(4):
        g.saveState();g.rotate(90*j)
        p=g.beginPath();p.moveTo(0,0);p.lineTo(radius,0);corner(p,R);p.close()
        g.setFillColor(HexColor(sea));g.drawPath(p,stroke=0,fill=1)
        p=g.beginPath();p.moveTo(radius,0);corner(p,R)
        stroke(g,teal,1.35);g.drawPath(p);g.restoreState()
    stroke(g,muted,.54);g.line(-radius-7,0,radius+7,0);g.line(0,-radius-7,0,radius+7)
    stroke(g,teal,.65,[2.5,2.3]);g.line(0,0,R*a,R*a);g.setDash([])
    text(g,-radius*.47,-radius*.49,'W',13,teal)
    dot(g,R*a,R*a,teal,1.8)
    text(g,R*a-23,R*a-13,'(a, a)',9,ink,'Times-Italic','right')
    g.restoreState()
def fig1():
    g=start('construction',(420,158))
    wulff(g,95,85,60)
    partition(g,254,19,132)
    text(g,95,2.7,'The intersection of four disks',9,muted,'Helvetica')
    text(g,320,2.7,'Two scaled quarters and a straight cut',9,muted,'Helvetica')
    g.showPage();g.save()
def fig2():
    g=start('flux',(427,121))
    # A corner assignment and the vectors used in the proof.
    s=104;X=22;Y=9
    partition(g,X,Y,s,False)
    for sx,sy,label in [(-1,-1,'A'),(1,-1,'B'),(1,1,'C'),(-1,1,'D')]:
        x=X+s/2+sx*18;y=Y+s/2+sy*18
        col=teal if sx==sy else warm
        arrow(g,(x,y),(x+sx*16,y+sy*16),col,1.5,5.1)
        text(g,x+sx*2,y+sy*16-3,label,11,col)
    # Diagram of tilted shared edge, its normal and short jump in vector space.
    x=232;y=52
    stroke(g,ink,1.5);g.line(x-10,y-35,x+14,y+49)
    l=hypot(1,3.5)
    arrow(g,(x,y),(x+3.5*40/l,y-40/l),blue,1.3,4.8)
    arrow(g,(x,y),(x+30,y),warm,1.3,4.5)
    text(g,x+42,y-20,'n',11,blue)
    text(g,x+27,y+5,'z',11,warm)
    text(g,x-21,y+9,'A',12,teal)
    text(g,x+24,y+29,'B',12,warm)
    dot(g,x,y,ink,1.5)
    # Translating W by a short jump puts it inside the unit disk.
    X=366;Y=60;R=49
    stroke(g,muted,.7)
    g.setFillColor(HexColor('#F6F8FA'));g.circle(X,Y,R,stroke=1,fill=1)
    for j in range(4):
        g.saveState();g.translate(X+c*R,Y);g.rotate(90*j)
        p=g.beginPath();p.moveTo(0,0);p.lineTo(R*(1-c),0);corner(p,R);p.close()
        g.setFillColor(HexColor(sea));g.drawPath(p,stroke=0,fill=1)
        p=g.beginPath();p.moveTo(R*(1-c),0);corner(p,R)
        stroke(g,teal,.95);g.drawPath(p)
        g.restoreState()
    arrow(g,(X,Y),(X+c*R,Y),warm,1.15,4.4)
    dot(g,X,Y,ink,1.35)
    text(g,X+c*R*.35,Y+4,'z',10,warm)
    text(g,X-11,Y-3,'0',9,ink,'Times-Roman')
    text(g,X-1,Y+23,'W + z',10,teal)
    stroke(g,teal,.6);g.line(X+15,Y+23,X+c*R-4,Y+9)
    g.showPage();g.save()
if __name__=='__main__':fig1();fig2()
