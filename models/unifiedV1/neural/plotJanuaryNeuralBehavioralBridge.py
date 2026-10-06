"""Data-only SVG figure for the empirical bridge; no fitted/interpolated curves."""
import csv,html,math
from pathlib import Path
import numpy as np
from januaryNeuralBehavioralBridge import OUT,PAIRS

def read(name):
    with (OUT/name).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
rows=read('januaryNeuralBehavioralBridge.csv');inter=read('januaryBridgeInteraction.csv')
beh=read('januaryBridgeBehavior.csv');trials=read('januaryBridgeTrialProvenance.csv')
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="1080" viewBox="0 0 1500 1080">','<rect width="1500" height="1080" fill="#ffffff"/>']

def text(x,y,s,size=13,color='#243641',anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" fill="{color}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x1,y1,x2,y2,color='#dce3e7',width=1):
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')
def marker(x,y,color,open=False,diamond=False):
    fill='white' if open else color
    if diamond:svg.append(f'<path d="M{x},{y-5} L{x+5},{y} L{x},{y+5} L{x-5},{y} Z" fill="{fill}" stroke="{color}" stroke-width="1.8"/>')
    else:svg.append(f'<circle cx="{x}" cy="{y}" r="4.4" fill="{fill}" stroke="{color}" stroke-width="1.8"/>')
def panel(col,row,title,subtitle,xmin,xmax,ymin,ymax,xticks,yticks,xlabel,ylabel):
    left=72+495*col;top=155+450*row;w=390;h=238
    text(left,top-65,title,18);text(left,top-42,subtitle,12)
    px=lambda v:left+(v-xmin)/(xmax-xmin)*w
    py=lambda v:top+h-(v-ymin)/(ymax-ymin)*h
    for v,label in yticks:
        line(left,py(v),left+w,py(v));text(left-9,py(v)+4,label,11,anchor='end')
    for v,label in xticks:
        line(px(v),top+h,px(v),top+h+5,'#86959e');text(px(v),top+h+21,label,11,anchor='middle')
    line(left,top,left,top+h,'#86959e');line(left,top+h,left+w,top+h,'#86959e')
    if ymin<0<ymax:line(left,py(0),left+w,py(0),'#96a3ac',1.3)
    text(left+w/2,top+h+44,xlabel,12,anchor='middle')
    text(left,top-17,ylabel,12)
    def point(x,y,c,low=None,high=None,open=False,diamond=False):
        if low is not None:
            line(px(x),py(low),px(x),py(high),c,1.3)
            line(px(x)-3,py(low),px(x)+3,py(low),c,1.3)
            line(px(x)-3,py(high),px(x)+3,py(high),c,1.3)
        marker(px(x),py(y),c,open,diamond)
    return point,left,top

text(45,38,'January empirical neural–behavioral contrast bridge',25)
text(45,65,'Same-day R2 baseline and R4 patterned opto. Fixed delivered settings within each pattern; measured data only.',15)
blue='#23648e';orange='#bb6636';green='#429783';purple='#8658a5'
p1,l,t=panel(0,0,'A  Visual-only net response','Native SNR mean; error bars = 1 trial SE',0,42,-2,35,[(0,'0'),(10,'10'),(20,'20'),(40,'40')],[(0,'0'),(10,'10'),(20,'20'),(30,'30')],'Visual contrast (%)','dF/F × 1,000')
for r in rows:
    if r['OptoRun']:continue
    c=float(r['ContrastPercent']);v=float(r['VisualOrientation']);m=1000*float(r['VisualOnlyNet']);se=1000*float(r['VisualOnlyNetTrialSE'])
    p1(c,m,'#495762' if c==0 else (blue if v==0 else orange),m-se,m+se)
text(l+245,t+16,'V0',12,blue);text(l+310,t+16,'V90',12,orange)
p2,l,t=panel(1,0,'B  Visual-only columnar response','Iso minus ortho; error bars = 1 trial SE',0,42,-2.5,11,[(0,'0'),(10,'10'),(20,'20'),(40,'40')],[(-2,'−2'),(0,'0'),(5,'5'),(10,'10')],'Visual contrast (%)','dF/F × 1,000')
for r in rows:
    if r['OptoRun'] or r['ContrastPercent']=='0':continue
    c=float(r['ContrastPercent']);v=int(float(r['VisualOrientation']));conditions=r['BaselineConditions'].split(';')
    vals=[(float(q['SNRColumn0'])-float(q['SNRColumn90']))*(1 if v==0 else -1) for q in trials if q['Run']=='2' and q['Condition'] in conditions]
    m=1000*float(r['VisualOnlyIsoMinusOrtho']);se=1000*np.std(vals,ddof=1)/math.sqrt(len(vals))
    p2(c,m,blue if v==0 else orange,m-se,m+se)
text(l+15,t+17,'C0 has no iso/ortho axis',11);text(l+245,t+17,'V0',12,blue);text(l+310,t+17,'V90',12,orange)
p3,l,t=panel(2,0,'C  Effective opto net response','R4 − R2; 95% saved-bootstrap intervals',-3,44,-15,9,[(0,'0 pooled'),(40,'40')],[(-15,'−15'),(-10,'−10'),(-5,'−5'),(0,'0'),(5,'5')],'','dF/F × 1,000')
colors=[blue,green,orange,purple]
for i,(v,o) in enumerate(PAIRS):
    for c in (0,40):
        r=next(r for r in rows if r['OptoRun'] and float(r['OptoOrientation'])==o and float(r['ContrastPercent'])==c and (c==0 or float(r['VisualOrientation'])==v))
        x=c+(i-1.5)*.65
        p3(x,1000*float(r['EffectiveOptoNet']),colors[i],1000*float(r['EffectiveOptoNetCI95Low']),1000*float(r['EffectiveOptoNetCI95High']),open=c==0,diamond=v!=o)
for i,(v,o) in enumerate(PAIRS):text(l+18+(i%2)*192,t+278+(i//2)*18,f'V{v}/O{o} '+('C' if v==o else 'I'),11,colors[i])
text(l+195,t+325,'Visual contrast (%)',12,anchor='middle')
# Components are changes of effective opto response, not raw activity.
p4,l,t=panel(0,1,'D  Columnar interaction components','C40 minus pooled C0; 95% bootstrap intervals',-.6,3.6,-19,5,[(i,f'V{v}/O{o}') for i,(v,o) in enumerate(PAIRS)],[(-15,'−15'),(-10,'−10'),(-5,'−5'),(0,'0')],'','dF/F × 1,000')
for i,(v,o) in enumerate(PAIRS):
    r=next(r for r in inter if r['ROI']=='SNR' and r['Condition']==f'V{v}/O{o}')
    for name,offset,color in [('Iso',-.12,blue),('Ortho',.12,orange)]:
        p4(i+offset,1000*float(r[name+'Estimate']),color,1000*float(r[name+'CI95Low']),1000*float(r[name+'CI95High']),diamond=v!=o)
    text(l+(i+.6)/4.2*390,t+273,'C' if v==o else 'I',11,anchor='middle')
text(l+195,t+315,'C = congruent; I = incongruent',12,anchor='middle')
text(l+15,t+17,'Iso-tuned',12,blue);text(l+115,t+17,'Ortho-tuned',12,orange)
p5,l,t=panel(1,1,'E  Actual measured choices','Observed proportions; 95% Wilson intervals',-43,43,-5,105,[(-40,'−40'),(-20,'−20'),(0,'0'),(20,'20'),(40,'40')],[(0,'0'),(25,'25'),(50,'50'),(75,'75'),(100,'100')],'Signed visual contrast (V0 − / V90 +)','Choose 90° (%)')
for r in beh:
    c=float(r['ContrastPercent']);v=float(r['VisualOrientation']);o=float(r['OptoOrientation'])
    x=c*(-1 if v==0 else 1) if c else 0
    color='#495762' if r['Run']=='2' else (blue if o==0 else orange)
    p5(x,float(r['Choice90Percent']),color,float(r['Choice90CI95LowPercent']),float(r['Choice90CI95HighPercent']),open=r['Run']=='2',diamond=r['Run']=='4' and o==90)
text(l+18,t+315,'Baseline',11,'#495762');text(l+135,t+315,'O0',11,blue);text(l+220,t+315,'O90',11,orange)
p6,l,t=panel(2,1,'F  Within-block behavioral biasing','Congruent minus incongruent accuracy at C > 0',-2,42,-70,70,[(0,'0'),(10,'10'),(20,'20'),(40,'40')],[(-60,'−60'),(-30,'−30'),(0,'0'),(30,'30'),(60,'60')],'Visual contrast (%)','O90 − O0 choice-90 difference (pp)')
for r in read('januaryBridgePatternBias.csv'):
    c=float(r['ContrastPercent']);v=float(r['VisualOrientation'])
    color='#495762' if c==0 else (blue if v==0 else orange)
    p6(c+(-.3 if v==0 else .3) if c else 0,float(r['PatternChoiceDifferencePP']),color,float(r['CI95LowPP']),float(r['CI95HighPP']))
text(l+15,t+17,'C0: physical pattern difference',11)
text(l+245,t+17,'V0',11,blue);text(l+310,t+17,'V90',11,orange)
text(45,952,'C0 has no visual orientation or congruency. In D, the same pooled C0 effect is expressed on each C40 visual axis.',13)
text(45,976,'Only 0 and 40% have exact R2/R4 matches. Intermediate raw points are retained; no baseline interpolation or fitted curves.',13)
text(45,1000,'Repeated C0 markers share trials. Behavior uses all saved completed choices; imaging uses its independently saved-valid trial lists.',13)
text(45,1024,'Both patterns favor 0° choices at C0 in this block; all groups are at the behavioral ceiling at C40. Same-day block drift remains possible.',13)
text(45,1051,'Neural panels use dF/F; behavioral panels use choice probabilities or percentage points. No model calibration or architecture change.',13)
svg.append('</svg>')
(OUT/'januaryNeuralBehavioralBridge.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
print(OUT/'januaryNeuralBehavioralBridge.svg')
