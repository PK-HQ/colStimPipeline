"""Measured established behavioral targets by fixed power bands; data-only SVG."""
import csv,html
from pathlib import Path
from januaryNeuralBehavioralBridge import ROOT
OUT=ROOT/'l-chamber-behavior-targets'
def read(n):
    with (OUT/n).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
curves=read('lFullUsableCurves.csv');effects=read('lFullUsableEffects.csv');summ=read('lFullUsableSummary.csv')
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="940"><rect width="1440" height="940" fill="white"/>']
def text(x,y,s,size=13,c='#243641',anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" fill="{c}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x,y,xx,yy,c='#dce3e7'):
    svg.append(f'<line x1="{x}" y1="{y}" x2="{xx}" y2="{yy}" stroke="{c}"/>')
def panel(col,row,title,ylimits,ticks,ylabel):
    l=75+465*col;t=145+350*row;w=375;h=220
    text(l,t-52,title,18);text(l,t-25,ylabel,12)
    px=lambda x:l+w*x/100;py=lambda y:t+h-h*(y-ylimits[0])/(ylimits[1]-ylimits[0])
    for y in ticks:line(l,py(y),l+w,py(y));text(l-8,py(y)+4,y,11,anchor='end')
    for x in (0,20,40,60,80,100):text(px(x),t+h+22,x,11,anchor='middle')
    line(l,t,l,t+h,'#7e8d98');line(l,t+h,l+w,t+h,'#7e8d98');text(l+w/2,t+h+43,'Visual contrast (%), established5% bins',12,anchor='middle')
    def point(x,y,c,open=False):
        svg.append(f'<circle cx="{px(x)}" cy="{py(y)}" r="4" fill="{"white" if open else c}" stroke="{c}" stroke-width="1.5"/>')
    return point,l,t
text(35,38,'Full usable L-chamber behavioral targets',25)
text(35,66,'42 blocks; existing exclusion retained; saved power-band boundaries reused. Cluster2 is the primary R3-matched power band.',14)
colors={'baseline':'#55636e','con':'#24788b','incon':'#b05a31'}
for c in (1,2,3):
    s=next(r for r in summ if r['PowerCluster']==str(c));n=s['Blocks']
    pt,l,t=panel(c-1,0,f'Power Cluster{c} | {n} blocks',(0,105),(0,25,50,75,100),'Observed percent correct')
    for r in curves:
        if r['PowerCluster']==str(c):pt(float(r['ContrastBinPercent']),float(r['ObservedPercentCorrect']),colors[r['Condition']],r['Condition']=='baseline')
    for j,(k,label) in enumerate([('baseline','Baseline'),('con','Congruent'),('incon','Incongruent')]):text(l+j*128,t+284,label,12,colors[k])
    pt,l,t=panel(c-1,1,f'Mean block bias {float(s["MeanBlockBiasingPP"]):.2f} ± {float(s["SDBlockBiasingPP"]):.2f} pp',(-40,80),(-40,0,40,80),'Contrast-dependent biasing / masking (pp)')
    for r in effects:
        if r['PowerCluster']==str(c):
            pt(float(r['ContrastBinPercent']),float(r['BiasingPP']),'#8658a5')
            if r['MaskingBaselineMinusOptoPP']!='nan':pt(float(r['ContrastBinPercent']),float(r['MaskingBaselineMinusOptoPP']),'#55636e',True)
    text(l,t+284,'Biasing = con − incon',12,'#8658a5');text(l+180,t+284,'Masking = baseline − opto mean',11,'#55636e')
text(35,856,'All usable blocks include differing column counts. The established16–24-column subset remains a separate model-comparison target.',13)
text(35,880,'Points reproduce the historical measured-percentage / nominal-count aggregation; these totals are not recovered raw trial counts.',13)
text(35,904,'C0 uses historical folded labels; physical visual congruency is undefined. ± is across-block SD; no new psychometric or decoder fit.',13)
svg.append('</svg>');(OUT/'lBehaviorPowerTargets.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
print(OUT/'lBehaviorPowerTargets.svg')
