"""Data-only frozen transport figure;all axes/labels keep measurement units separate."""
import html,math
from januaryHeldOutTransport import OUT,read_csv
rows=[q for q in read_csv(OUT/'neuralHeldOutTransport.csv') if q['Run']=='3' and q['Primary']=='True' and q['Observable']=='opto-aligned']
mods=[q for q in read_csv(OUT/'neuralHeldOutModulation.csv') if q['Run']=='3' and q['Primary']=='True']
base=read_csv(OUT/'baselineFrozenTransport.csv');combined=read_csv(OUT/'neuralHeldOutCombined.csv')
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1300" height="950" viewBox="0 0 1300 950">','<rect width="1300" height="950" fill="white"/>']
blue='#226389';orange='#bb5b35';green='#278370';gray='#a8b3ba'
def text(x,y,s,size=13,color='#233844',anchor='start'):
 svg.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" fill="{color}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x,y,xx,yy,c='#dde4e9',w=1):svg.append(f'<line x1="{x}" y1="{y}" x2="{xx}" y2="{yy}" stroke="{c}" stroke-width="{w}"/>')
def dot(x,y,c,open=False):svg.append(f'<circle cx="{x}" cy="{y}" r="4.4" fill="{("white" if open else c)}" stroke="{c}" stroke-width="1.8"/>')
def axis(x,y,w,h,title,subtitle,labels,lo,hi,nticks=5):
 if not math.isfinite(lo+hi) or hi<=lo:raise ValueError('Nondegenerate finite axis required')
 text(x,y-49,title,18);text(x,y-26,subtitle,12)
 px=lambda i:x+(i+.5)/len(labels)*w;py=lambda z:y+h-(z-lo)/(hi-lo)*h
 for k in range(nticks):
  z=lo+k*(hi-lo)/(nticks-1);line(x,py(z),x+w,py(z));text(x-9,py(z)+4,f'{z:.2f}',11,anchor='end')
 if lo<0<hi:line(x,py(0),x+w,py(0),'#8f9ea7',1.3)
 line(x,y,x,y+h,gray);line(x,y+h,x+w,y+h,gray)
 for i,label in enumerate(labels):text(px(i),y+h+24,label,11,anchor='middle')
 def point(i,z,c,low=None,high=None,shift=0,open=False):
  xx=px(i)+shift
  if low is not None:
   line(xx,py(low),xx,py(high),c,1.3);line(xx-3,py(low),xx+3,py(low),c,1.3);line(xx-3,py(high),xx+3,py(high),c,1.3)
  dot(xx,py(z),c,open)
 return point
text(35,35,'Held-out January neural transport: frozen encoder and R2-only calibration',24)
text(35,62,'R3 canonical / Cluster2 reference; no neural, upstream, decoder or calibration refit.',14)
p=axis(75,145,540,230,'A  R3 effective opto signed effects','Opto-aligned projection x1,000; empirical percentile95% CI',[q['Condition'] for q in rows],0,2.2)
for i,q in enumerate(rows):
 p(i,1000*float(q['Empirical']),blue,1000*float(q['CI95Low']),1000*float(q['CI95High']),shift=-6)
 p(i,1000*float(q['CalibratedFrozenPrediction']),orange,shift=6,open=True)
text(80,423,'Empirical',12,blue);text(195,423,'Frozen calibrated prediction',12,orange)
p=axis(725,145,535,230,'B  Signed contrast modulation','C40 minus physical pooled C0; opto-aligned projection x1,000',[q['Condition'] for q in mods],-1.1,.7)
for i,q in enumerate(mods):
 p(i,1000*float(q['SignedEstimate']),blue,1000*float(q['SignedCI95Low']),1000*float(q['SignedCI95High']),shift=-6)
 p(i,1000*float(q['SignedCalibratedPrediction']),orange,shift=6,open=True)
text(725,423,'Congruent predictions decrease; incongruent predictions are nearly flat.',12)
# Same physical R2 visual baseline;compare Cluster1 calibration donor and Cluster2 transport.
b=[q for q in base if q['Contrast']=='40'];labels=['V0/C40','V90/C40']
p=axis(75,540,540,230,'C  Independent visual-only transport check','R2 signed projection x1,000; affine a+bP, no opto input',labels,-5.5,5.5)
for i,v in enumerate(['0','90']):
 q=next(q for q in b if q['VisualOrientation']==v and q['ModelPowerCluster']=='1');z=next(q for q in b if q['VisualOrientation']==v and q['ModelPowerCluster']=='2')
 p(i,1000*float(q['Empirical']),blue,shift=-14);p(i,1000*float(q['CalibratedFrozenPrediction']),green,shift=0,open=True);p(i,1000*float(z['CalibratedFrozenPrediction']),orange,shift=14,open=True)
text(75,815,'R2 data',12,blue);text(165,815,'Reference Cluster1',12,green);text(345,815,'Reference Cluster2',12,orange)
p=axis(725,540,535,230,'D  Supported same-day net response','Empirical combined net modulation dF/F x1,000;95% trial CI',['R3/C2','R4/C1','R11/C1'],-18,0)
for i,q in enumerate(combined):p(i,1000*float(q['NetEstimate']),blue,1000*float(q['NetCI95Low']),1000*float(q['NetCI95High']))
text(725,815,'Frozen net modulation is negative in all12 V/O points; model units uncalibrated.',12)
text(35,870,'C0 has no visual orientation or congruency. Calibration: a=0.000212446, b=0.02815133; intercept cancels in matched effects.',13)
text(35,897,'CI inclusion is descriptive. R3/R11 six-effect disagreement is conditional on fixed calibration; power and observation transport remain unresolved.',13)
text(35,924,'Other neural files were inventoried but excluded from signed comparison when their reference/session coordinate chain was not validated.',13)
svg.append('</svg>');(OUT/'januaryHeldOutTransport.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
print(OUT/'januaryHeldOutTransport.svg')