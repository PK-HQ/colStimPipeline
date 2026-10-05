"""Compact scientific decomposition plot from saved mechanism arrays and CSVs."""
import base64, html, io
from pathlib import Path
import numpy as np
from PIL import Image
from januaryNativeOptoDecomposition import load_v5
from januaryMechanismLocalization import REPO,read_csv
OUT=REPO/"outputs/unifiedV1Phase/mechanism-localization"
rows=read_csv(OUT/"januaryMechanismSummary.csv")
sf=read_csv(OUT/"januaryMechanismSF.csv")
a=load_v5(OUT/"januaryMechanismLocalization.mat",["LocalSignedModulation"])["LocalSignedModulation"]
maps=[a[:,:,:,i].mean(axis=2) for i in (0,1)]
limit=max(abs(m).max() for m in maps)
parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="820" viewBox="0 0 1320 820">',
       '<rect width="1320" height="820" fill="white"/>',
       '<defs><linearGradient id="signed" x1="0" y1="1" x2="0" y2="0"><stop offset="0" stop-color="#184d7a"/><stop offset=".5" stop-color="#ffffff"/><stop offset="1" stop-color="#c94943"/></linearGradient></defs>']
def text(x,y,s,size=14,anchor="start",color="#20303c"):
    parts.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" fill="{color}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x1,y1,x2,y2,color="#b5bfc5",width=1):
    parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')
def rect(x,y,w,h,color):
    parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')
def dot(x,y):
    parts.append(f'<circle cx="{x}" cy="{y}" r="4" fill="#17232b"/>')
text(45,37,"Why congruent signed modulation falls",23)
text(45,64,"C40 minus pooled C0 matched opto-effect modulation. All plotted values are model units x 10^3.",15)
colors=["#286f9b","#d58335","#419273"]
for x,c,label in zip([45,350,670],colors,["Direct opto-increment loss","Target visual suppression","Opponent suppression: signed rescue"]):
    rect(x,85,13,13,c); text(x+21,97,label,13)
text(1120,97,"Black dot: signed total",13)
for row,t in enumerate((0,90)):
    top=170+345*row
    label=f"V{t}/T{t}"
    text(90,top-36,label+": signed loss terms",16)
    text(460,top-36,"SF contributions to signed modulation",16)
    text(870,top-36,"N0 local signed modulation",16)
    y0,y1=-1.5,.15
    yy=lambda v:top+190*(y1-v)/(y1-y0)
    for tick in (-1.5,-1,-.5,0):
        y=yy(tick); line(90,y,390,y,"#e3e8eb");text(80,y+4,f"{tick:g}",12,"end")
    line(90,top,90,top+190);line(90,yy(0),390,yy(0),"#7c8d96")
    for model,x in (("N0",165),("N3",295)):
        r=next(r for r in rows if r["Model"]==model and int(r["VisualOrientation"])==t and int(r["TargetOrientation"])==t)
        direct=-float(r["DirectTargetLoss"])*1000
        target=-float(r["TargetVisualSuppressionLoss"])*1000
        opponent=float(r["OpponentVisualSuppressionLoss"])*1000
        bottom=0
        for value,c in ((direct,colors[0]),(target,colors[1])):
            rect(x-24,yy(bottom),48,yy(bottom+value)-yy(bottom),c);bottom+=value
        if opponent: rect(x-24,yy(opponent),48,yy(0)-yy(opponent),colors[2])
        total=float(r["SignedRaw"])*1000;dot(x,yy(total))
        text(x,yy(total)+22,f"{total:.3f}",12,"middle")
        text(x,top+215,model,14,"middle")
    sy=lambda v:top+190*(.04-v)/.66
    for tick in (-.6,-.4,-.2,0):
        y=sy(tick);line(465,y,775,y,"#e3e8eb");text(455,y+4,f"{tick:g}",12,"end")
    line(465,top,465,top+190);line(465,sy(0),775,sy(0),"#7c8d96")
    for f,frequency in enumerate((1,2,4,8)):
        x=500+75*f
        for model,offset,c in (("N0",-12,"#1d567d"),("N3",12,"#97aecb")):
            r=next(r for r in sf if r["Model"]==model and int(r["VisualOrientation"])==t and int(r["TargetOrientation"])==t and int(r["SF"])==frequency)
            value=float(r["ContributionToSignedMean"])*1000
            rect(x+offset-10,sy(0),20,sy(value)-sy(0),c)
        text(x,top+215,str(frequency),13,"middle")
    text(620,top+239,"Spatial frequency (cpd)",13,"middle")
    rect(640,top-19,11,11,"#1d567d");text(656,top-9,"N0",12)
    rect(705,top-19,11,11,"#97aecb");text(721,top-9,"N3",12)
    m=np.flipud(maps[row]); z=np.clip(m/limit,-1,1)
    negative=np.array([24,77,122]);positive=np.array([201,73,67]);white=np.ones(3)*255
    weight=np.abs(z)[:,:,None]; color=np.where((z<0)[:,:,None],negative,positive)
    rgb=np.round(white*(1-weight)+color*weight).astype("uint8")
    buf=io.BytesIO();Image.fromarray(rgb).save(buf,format="PNG")
    encoded=base64.b64encode(buf.getvalue()).decode("ascii")
    mx,my,size=895,top-7,220
    parts.append(f'<image x="{mx}" y="{my}" width="{size}" height="{size}" href="data:image/png;base64,{encoded}" style="image-rendering:pixelated"/>')
    for tick in (-4,0,4):
        x=mx+(tick+4)/8*size;y=my+(4-tick)/8*size
        text(x,my+size+20,str(tick),12,"middle");text(mx-8,y+4,str(tick),12,"end")
    text(mx+size/2,my+size+43,"Model x (mm)",13,"middle")
    text(mx-18,my-12,"y (mm)",12)
    parts.append(f'<rect x="{mx+size+20}" y="{my}" width="14" height="{size}" fill="url(#signed)"/>')
    for y,label in ((my,f"{limit*1000:.1f}"),(my+size/2,"0"),(my+size,f"{-limit*1000:.1f}")):
        text(mx+size+40,y+4,label,12)
text(45,786,"No encoder rebuild, fitting, new mechanism, masks or calibration. Spatial maps retain the existing model grid; no camera-space mapping.",13)
parts.append('</svg>')
(OUT/"januaryMechanismDecomposition.svg").write_text("\n".join(parts)+"\n",encoding="utf-8")
print(OUT/"januaryMechanismDecomposition.svg")
