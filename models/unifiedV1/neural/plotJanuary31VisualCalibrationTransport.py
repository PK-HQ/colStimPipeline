"""Compact accepted-original versus provenance-blocked Jan31 review figure."""
import html
from january31VisualCalibrationTransport import OUT,read_csv
rows=read_csv(OUT/'visualCalibrationConditionResiduals.csv')
metrics=read_csv(OUT/'visualCalibrationTransport.csv')
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="560" viewBox="0 0 1100 560">',
     '<rect width="1100" height="560" fill="white"/>']
blue='#23678c';green='#29836d';orange='#b65e36';ink='#233844'
def text(x,y,s,size=13,color=ink,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" fill="{color}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x,y,xx,yy,c='#dce4e8',width=1):
    svg.append(f'<line x1="{x}" y1="{y}" x2="{xx}" y2="{yy}" stroke="{c}" stroke-width="{width}"/>')
def dot(x,y,c):svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{c}"/>')
text(30,35,'January 31 visual-only calibration transport: provenance gate',23)
text(30,63,'Frozen a=0.000212445635; b=0.0281513315124. No fitting, registration estimation or opto input.',14)
text(60,107,'A  Accepted January 26 R2 comparison',17)
text(60,129,'Saved empirical versus frozen calibrated predictions (dF/F ×1,000)',12)
x0,y0,w,h=65,150,440,265
lo,hi=-5.8,5.8
px=lambda z:x0+(z-lo)/(hi-lo)*w
py=lambda z:y0+h-(z-lo)/(hi-lo)*h
for z in (-5,-2.5,0,2.5,5):
    line(px(z),y0,px(z),y0+h);line(x0,py(z),x0+w,py(z))
    text(px(z),y0+h+21,f'{z:g}',11,anchor='middle');text(x0-9,py(z)+4,f'{z:g}',11,anchor='end')
line(x0,y0+h,x0+w,y0+h,ink);line(x0,y0,x0,y0+h,ink);line(px(lo),py(lo),px(hi),py(hi),'#9cabb4',1.3)
for cluster,color in [('1',green),('2',orange)]:
    for q in rows:
        if q['RunID']=='20240126R2' and q['ModelPowerCluster']==cluster:
            dot(px(1000*float(q['Empirical'])),py(1000*float(q['CalibratedFrozenPrediction'])),color)
svg.append('<text x="19" y="285" transform="rotate(-90 19 285)" text-anchor="middle" font-family="Arial,sans-serif" font-size="12" fill="#233844">Frozen calibrated prediction</text>')
text(x0+w/2,459,'Empirical signed projection',12,anchor='middle')
text(60,481,'Cluster1 original RMSE=0.000271775',12,green)
text(60,504,'Cluster2 donor on same R2: RMSE=0.001480355',12,orange)
text(555,107,'B  Independent January 31 R2',17)
svg.append('<rect x="550" y="145" width="515" height="295" rx="10" fill="#f2f5f7" stroke="#d3dde3"/>')
text(575,181,'C. PROVENANCE INSUFFICIENT',20,orange)
text(575,216,'Native trial/window checks pass:',15)
text(575,242,'512×512×110; 10 saved-valid trials per condition.',13)
text(575,269,'Exact contrasts: 0 / 8 / 11 / 15 / 40%.',13)
text(575,303,'R2 session green / native-grid binding unresolved.',14)
text(575,330,'Jan31 saved affine is identity; source/target unnamed.',13)
text(575,357,'VDaq Jan26 green reference is display-only.',13)
text(575,400,'No Jan31 signed projection, prediction or residual computed.',13)
text(555,481,'Jan31 evaluated N=0 (11 conditions available); not a transport failure.',12)
text(30,542,'Equal geometry and image correlation cannot establish the missing coordinate link. No architecture conclusion follows.',13)
svg.append('</svg>')
(OUT/'january31VisualCalibrationTransport.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
print(OUT/'january31VisualCalibrationTransport.svg')