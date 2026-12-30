"""US Letter report and true-scale paper integration template."""
import os, sys
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.units import mm
from analyze import read,summary
from compact_bound import bounds
from frozen_control import strips,rates
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path("Wilson-Strips.pdf")
# Point STRIP_FONTS to a directory with Lato-Regular.ttf and Lato-Bold.ttf.
font_dir=Path(os.environ.get("STRIP_FONTS", "."))
for key,name in [('L','Regular'),('B','Bold')]:
    file=font_dir/('Lato-'+name+'.ttf')
    if not file.exists():
        from matplotlib.font_manager import FontProperties, findfont
        file=Path(findfont(FontProperties(family='DejaVu Sans',weight=name.lower())))
    pdfmetrics.registerFont(TTFont(key,str(file)))
p=canvas.Canvas(str(out),pagesize=(612,792))
p.setTitle('Weighing Wilson loop correlations')
ink='#17323B';teal='#166A70';muted='#475D63';plum='#7967AA';gold='#986525';gray='#CEDBD9'
def line(x,y,X,Y,col=gray,width=.7):
    p.setStrokeColor(HexColor(col));p.setLineWidth(width);p.line(x,792-y,X,792-Y)
def t(x,y,txt,size=11,color=ink,font='L',align='left',maxw=None):
    width=pdfmetrics.stringWidth(txt,font,size)
    if maxw and width>maxw: size*=maxw/width
    p.setFont(font,size);p.setFillColor(HexColor(color))
    {'left':p.drawString,'right':p.drawRightString,'center':p.drawCentredString}[align](x,792-y,txt)
def para(x,y,txt,width=523,size=11.7,leading=16):
    row=''
    for word in txt.split():
        s=(row+' '+word).strip()
        if pdfmetrics.stringWidth(s,'L',size)>width:
            t(x,y,row,size);row=word;y+=leading
        else:row=s
    if row:t(x,y,row,size)
    return y
def heading(n,tag,title):
    t(39,38,'2D  YANG–MILLS     /     '+tag,10,teal,'B')
    t(573,38,'30 DEC 2026',10,muted,'B','right')
    line(39,49,573,49,teal,1)
    t(39,85,title,26,ink,'B',maxw=533)
    line(39,746,573,746)
    t(39,764,'Yang-Mills-Limits    /    Fixed-speed stochastic dynamics    /    Heat area 8',9,muted)
    t(573,764,str(n)+'    /    3',9,muted,'B','right')
def sub(y,label):
    t(39,y,label,14,teal,'B')
key='8-2048-fine'
x,hz=read(key)
c=x[:,3:].mean(axis=0)
w,sd,r,lo,hi,valid=summary(key)
_,_,r2,l2,h2,_=summary('8-4096-refine')
heading(1,'SU(2)   /   SIMULATION','Weighing Wilson loop correlations')
para(39,110,'On an 8 × 8 torus, the estimated decay rate fell as we moved along the correlation curve. Later strips were too light to locate a stable limiting rate. The experiment resolves early decay and leaves the spectral gap open.',size=12.5,leading=17)
sub(180,'Effective decay rate by strip pair')
for x0,co,txt in [(43,teal,'72 chains, step 1/2048'),(229,plum,'36 chains, step 1/4096')]:
    p.setFillColor(HexColor(co));p.circle(x0,197*-1+792,3.4,stroke=0,fill=1)
    t(x0+11,200,txt,10,muted,'B')
t(573,200,'95% bootstrap intervals',10,muted,'L','right')
Y=lambda v:401-18*v
X=lambda j:102+72*j
for i in range(0,11,2):
    line(69,Y(i),568,Y(i))
    t(60,Y(i)+3,str(i),10,muted,align='right')
for j in range(7):
    t(X(j),417,f'{j} / {j+1}',10,muted,'B','center')
for dx,v,a,b,co in [(-4,r,lo,hi,teal),(4,r2,l2,h2,plum)]:
    for j in range(7):
        xx=X(j)+dx
        if j:line(X(j-1)+dx,Y(v[j-1]),xx,Y(v[j]),co,1.1)
        line(xx,Y(a[j]),xx,Y(b[j]),co,1.2)
        for y in (Y(a[j]),Y(b[j])):line(xx-3,y,xx+3,y,co,1.2)
        p.setFillColor(HexColor(co));p.circle(xx,792-Y(v[j]),3.1,stroke=0,fill=1)
para(39,441,'Each point is 8 ln(w[k] / w[k+1]), where each weight is the area under one strip of width 1/8 in stochastic time. Bars measure sampling uncertainty across chains. Time-step and warm-up errors are separate.',size=10.9,leading=14)
sub(488,'What the measurements show')
for i,(lbl,val) in enumerate([('First pair',0),('Third pair',2),('Fifth pair',4)]):
    xx=39+183*i
    t(xx,512,lbl,11,muted,'B')
    t(xx,537,f'{r[val]:.2f}',21,teal,'B')
    t(xx+53,535,f'[{lo[val]:.2f}, {hi[val]:.2f}]',11,muted,'L')
para(39,564,f'The observable is half the trace around a quarter-area square, centered at the exact Gibbs mean. The main run gave a mean of {x[:,1].mean():.5f}, against 0.48551 from the character sum. Halving the integration step gave {read("8-4096-refine")[0][:,1].mean():.5f}. Both runs show the same early decline.',leading=16)
para(39,630,'Equal-width strip ratios reveal a single exponential exactly. A mixture of relaxation modes gives a rate that decreases toward the slowest one visible to this loop. Once noise dominates the strip weights, a late rate can be unstable or even negative.',leading=16)
t(39,716,'The measured rates describe Langevin time. A physical mass gap requires a different operator.',11,teal,'B',maxw=530)
p.showPage()
heading(2,'PAPER INTEGRATION   /   TEMPLATE','Cut and weigh the first six strips')
t(39,108,'Print single-sided at 100% on uniform paper. Cut along the six outlines and keep the pieces in order.',11.5,ink,maxw=534)
t(39,126,'Each contour uses the same scales and 17 measured points. Ideal masses assume 80 g/m² paper.',11.5,muted,maxw=534)
left=136;wide=150*mm;high=102*mm;top=148
for j in range(6):
    heights=high*c[16*j:16*j+17]/c[0]
    baseline=top+heights[0]
    path=p.beginPath()
    path.moveTo(left,792-baseline)
    for i,yy in enumerate(heights):path.lineTo(left+wide*i/16,792-baseline+yy)
    path.lineTo(left+wide,792-baseline);path.close()
    p.setLineWidth(.4);p.setStrokeColor(HexColor('#202020'));p.drawPath(path,stroke=1,fill=0)
    mass=80*.15*.102*1000*w[j]*8/c[0]
    t(39,top+4,'STRIP '+str(j),10,teal,'B')
    t(39,top+18,f'{mass:.1f} mg',10,muted)
    top=baseline+19
assert top<706,top
t(39,688,'Rate for two neighboring pieces  =  8 × ln(earlier mass / later mass)',13,teal,'B')
t(39,711,'Use the same units for both. The ratio cancels the paper density.',10.7,muted)
t(39,728,'Ink, cut width and scale resolution affect the lightest pieces most.',10.7,muted)
line(568-50*mm,721,568,721,ink,.8)
for xx in (568-50*mm,568):line(xx,716,xx,726,ink,.8)
t(568-25*mm,712,'50 mm check',10,ink,'B','center')
p.showPage()
heading(3,'CONTROLS   /   INTERPRETATION','What a slow mode looks like')
sub(120,'A case with known answers')
para(39,144,'As a control, keep the integer flux of an unwrapped Gaussian U(1) field fixed along each trajectory. The quarter-square sine observable sees different rates depending on which fluxes are included and how the mean is subtracted.')
_,rr=strips(8)
for i,(lbl,vals) in enumerate([('Gaussian control',['First pair','Pair 16 / 17','Exact limit']),('Charge 0, centered', [rr[0,0],rr[0,16],rates(8)]),('Charge 1, centered',[rr[1,0],rr[1,16],2*rates(8)]),('Frozen mixture, global mean',[rr[2,0],rr[2,16],0])]):
    y=217+26*i
    line(39,y+8,573,y+8)
    t(39,y,lbl,11,ink,'B' if i==0 else 'L')
    for xx,v in zip([337,455,570],vals):
        t(xx,y,v if i==0 else f'{v:.5f}',11,teal if i==0 else ink,'B' if i==0 else 'L','right')
para(39,330,'The frozen mixture retains a constant contribution from the different sector means. Centering within each sector removes that contribution. This control omits transitions between sectors by construction.')
sub(403,'An analytic check for compact U(N)')
para(39,428,'For the actual compact link diffusion, a Lipschitz approximation to the determinant flux changes only when a face angle approaches the branch cut. A variational estimate bounds the spectral gap from above and the area under the equilibrium autocovariance from below.')
t(39,499,'Grid',11,muted,'B')
t(326,499,'Gap upper bound',11,muted,'B','right')
t(570,499,'Integrated covariance lower bound',11,muted,'B','right')
line(39,509,573,509)
for j,(m,u,v) in enumerate([(4,'0.530','0.0218'),(6,'1.71 × 10^−5','800'),(8,'2.27 × 10^−12','6.03 × 10^9')]):
    y=529+25*j
    assert bounds(m)['gap_upper']<[.530,1.71e-5,2.27e-12][j]
    assert bounds(m)['integral_lower']>[.0218,800,6.03e9][j]
    t(39,y,f'{m} × {m}',11,ink,'B')
    for xx,val,co in [(326,u,teal),(570,v,ink)]:
        base,_,sup=val.partition('^')
        if sup:
            t(xx,y-5,sup,8.7,co,'B','right')
            xx-=pdfmetrics.stringWidth(sup,'B',8.7)+1
        t(xx,y,base,12,co,'B','right')
    line(39,y+8,573,y+8)
para(39,613,'The observable here is the imaginary part of the determinant of the quarter-square holonomy. The bounds use the fixed-speed generator, apply to every rank at heat area 8, and concern the unnormalized autocovariance. The accompanying notes give the derivation.')
para(39,689,'Every SU(N) determinant equals one. This mechanism gives no bound for the normalized SU(2) trace on page 1. The five unresolved orders in the research ledger remain open.',size=11.8)
p.showPage()
p.save()
