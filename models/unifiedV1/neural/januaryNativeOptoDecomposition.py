"""January native matched-baseline empirical decomposition: no model calls or filters."""
import argparse, csv, ctypes as ct, gc, hashlib, json, math, struct, zlib
from pathlib import Path
import numpy as np
from januaryContrastModulation import SavedMat
ROIS=("SNR","LocalContour","SensitivityOuterContour1")
POPS=("Net","Ort0","Ort90","Target","Opponent")
LINKS=((3,2,0,0,0),(4,2,0,0,90),(11,6,0,40,0),(12,6,0,40,90),
       (13,7,90,0,0),(14,7,90,0,90),(21,11,90,40,0),(22,11,90,40,90))
PAIRS=((0,0),(0,90),(90,0),(90,90))
VISUAL_FIELDS=("TypeCond","GaborOrt","StimCon","GaborSize","GaborSF","GaborPhase","IncorTarCon",
               "StimPosCond","DurationPreTOn","DurationTOn","DurationSearchMin","DurationSearchMax","DurationPostTon")
DT={1:"i1",2:"u1",3:"<i2",4:"<u2",5:"<i4",6:"<u4",7:"<f4",9:"<f8",12:"<i8",13:"<u8",16:"u1",17:"<u2",18:"<u4"}

def element(b,p):
    tag,n=struct.unpack_from("<II",b,p)
    if tag>>16: return tag&65535,b[p+4:p+4+(tag>>16)],p+8
    end=p+8+n
    return tag,b[p+8:end],end if tag==15 else end+(-n)%8

def matrix(b):
    if not b: return "",np.empty((0,0))
    p=0
    _,v,p=element(b,p); flags=struct.unpack_from("<II",v); cls=flags[0]&255
    _,v,p=element(b,p); shape=tuple(np.frombuffer(v,dtype="<i4"))
    _,v,p=element(b,p); name=bytes(v).decode("utf-8",errors="replace"); count=int(np.prod(shape))
    if cls==2:
        _,v,p=element(b,p); width=struct.unpack("<i",v)[0]
        _,v,p=element(b,p)
        fields=[bytes(v[i:i+width]).split(b"\x00")[0].decode("utf-8") for i in range(0,len(v),width)]
        items=[]
        for _ in range(count):
            row={}
            for f in fields:
                kind,v,p=element(b,p)
                if kind!=14: raise ValueError("Invalid struct element")
                row[f]=matrix(v)[1]
            items.append(row)
        return name,items[0] if count==1 else {"StructShape":shape,"Items":items}
    if cls==1:
        items=[]
        for _ in range(count):
            kind,v,p=element(b,p)
            if kind!=14: raise ValueError("Invalid cell element")
            items.append(matrix(v)[1])
        return name,items
    if cls not in range(4,16) or cls==5: return name,{"UnsupportedClass":cls}
    if p>=len(b): return name,np.empty(shape)
    kind,v,p=element(b,p)
    if cls==4:
        if kind not in DT: raise ValueError("Unsupported character storage")
        return name,"".join(chr(int(c)) for c in np.frombuffer(v,dtype=DT[kind]))
    if kind not in DT or flags[0]&2048: raise ValueError("Unsupported/complex numeric matrix")
    a=np.frombuffer(v,dtype=DT[kind]).reshape(shape,order="F")
    return name,a.astype(bool) if flags[0]&512 else a.copy()

def load_v5(path,names=None):
    """Read source files without conversion; unused opaque objects are not interpreted."""
    data=Path(path).read_bytes()
    if data[126:128]!=b"IM" or b"MATLAB 5.0" not in data[:100]: raise ValueError("Expected little-endian Level-5")
    result={}; p=128
    while p<len(data):
        kind,v,p=element(data,p)
        if kind==15:
            expanded=zlib.decompress(v); kind,v,_=element(expanded,0)
        if kind!=14: raise ValueError("Unexpected top-level element")
        q=0
        for _ in range(3): _,name,q=element(v,q)
        if names is None or bytes(name).decode("utf-8") in names:
            key,value=matrix(v); result[key]=value
    if names is not None and set(result)!=set(names): raise ValueError("Missing requested variables")
    return result

class NativeMat(SavedMat):
    def _read(self,d):
        space=self.h.H5Dget_space(d); typ=self.h.H5Dget_type(d)
        try:
            rank=self.h.H5Sget_simple_extent_ndims(space)
            dims=(ct.c_ulonglong*rank)(); self.h.H5Sget_simple_extent_dims(space,dims,None)
            kind=self.h.H5Tget_class(typ); width=self.h.H5Tget_size(typ)
            if kind==7: return super()._read(d)
            if kind not in (0,1): raise ValueError("Unsupported HDF5 class")
            self.h.H5Tget_sign.restype=ct.c_int; self.h.H5Tget_sign.argtypes=[ct.c_longlong]
            code=("f" if kind==1 else ("i" if self.h.H5Tget_sign(typ)==1 else "u"))+str(width)
            buf=ct.create_string_buffer(math.prod(dims)*width)
            if self.h.H5Dread(d,typ,0,0,0,buf)<0: raise OSError("HDF5 read failed")
            return np.frombuffer(buf.raw,dtype="<"+code).reshape(tuple(dims)).T.copy()
        finally: self.h.H5Tclose(typ); self.h.H5Sclose(space)
    def reference(self,name,index):
        d=self.h.H5Dopen2(self.file,name.encode(),0)
        if d<0: raise ValueError("Missing reference dataset")
        typ=self.h.H5Dget_type(d); space=self.h.H5Dget_space(d)
        try:
            dims=(ct.c_ulonglong*self.h.H5Sget_simple_extent_ndims(space))()
            self.h.H5Sget_simple_extent_dims(space,dims,None)
            width=self.h.H5Tget_size(typ); buf=ct.create_string_buffer(math.prod(dims)*width)
            if self.h.H5Tget_class(typ)!=7 or not 0<=index<math.prod(dims): raise ValueError("Bad reference")
            if self.h.H5Dread(d,typ,0,0,0,buf)<0: raise OSError("Reference read failed")
            target=self.h.H5Rdereference2(self.file,0,0,ct.byref(buf,index*width))
            if target<0: raise OSError("Cannot dereference numeric array")
            try: return self._read(target)
            finally: self.h.H5Dclose(target)
        finally: self.h.H5Dclose(d); self.h.H5Tclose(typ); self.h.H5Sclose(space)

def vector(a):
    a=np.asarray(a)
    if a.dtype.kind not in "biuf" or not np.all(np.isfinite(a)): raise ValueError("Non-numeric/nonfinite metadata")
    return a.ravel(order="F")
def integer_vector(a):
    a=vector(a)
    if not np.all(a==np.floor(a)): raise ValueError("Noninteger indices")
    return a.astype(np.int64)
def trial_lists(ts,n_slices):
    """Accepted saved-list validity rules; outcomes never select validity."""
    idx=ts["Header"]["Index"]; physical=integer_vector(idx["iBLKTrial"]); trials=ts["Trial"]["Items"]
    if len(physical)!=n_slices or np.any(np.diff(physical)<=0) or np.any(physical<1) or np.any(physical>len(trials)):
        raise ValueError("Invalid physical map")
    used=set(); slices={}; original={}
    if len(idx["iValidBLKCond"])!=len(idx["iValidBLKTrialCond"]): raise ValueError("Unequal condition lists")
    for c,(saved,ts_saved) in enumerate(zip(idx["iValidBLKCond"],idx["iValidBLKTrialCond"]),1):
        s=integer_vector(saved); t=integer_vector(ts_saved)
        if np.any(s<1) or np.any(s>n_slices) or len(set(s.tolist()))!=len(s) or used.intersection(s.tolist()):
            raise ValueError("Invalid/duplicate saved slices")
        if not np.array_equal(physical[s-1],t): raise ValueError("Slice/TS identity mismatch")
        for trial in t:
            row=trials[trial-1]
            if vector(row["CurrCond"]).size!=1 or vector(row["CurrCond"])[0]!=c: raise ValueError("CurrCond mismatch")
            for f in ("Outcome","FlagOIBLK"):
                if vector(row[f]).size!=1: raise ValueError("Invalid trial metadata")
        used.update(s.tolist()); slices[c]=s; original[c]=t
    return slices,original
def check_links(baseline,opto,rows):
    if len(rows)!=8: raise ValueError("Require exact eight comparisons")
    for point,(row,link) in enumerate(zip(rows,LINKS),1):
        oc,bc,v,c,target=link
        if tuple((int(row["R4Condition"]),int(row["R2Condition"]),int(row["VisualOrientation"]),
                  int(row["Contrast"]),int(row["Target"][1:])))!=link or int(row["PointID"])!=point:
            raise ValueError("Exact January linkage changed")
        for f in VISUAL_FIELDS:
            x=np.asarray(baseline[f])[:,bc-1]; y=np.asarray(opto[f])[:,oc-1]
            if not np.all(np.isfinite(x)) or not np.array_equal(x,y): raise ValueError("Visual mismatch: "+f)
        if np.asarray(opto["GaborOrt"])[0,oc-1]!=v or np.asarray(opto["StimCon"])[0,oc-1]!=c: raise ValueError("Visual identity")
        pattern=opto["ProjImg"][oc-1].replace("\\","/")
        expected="O00000HE0016G075S00100C74.bmp" if target==0 else "O09000HE0016G080S00100C64.bmp"
        if "/20240126/" not in pattern or not pattern.endswith(expected): raise ValueError("Acquisition pattern differs")
        if np.asarray(opto["ProjImgGain"])[0,oc-1]<=0: raise ValueError("Inactive pattern")
def build_masks(snr,outer,local0,local90,columns):
    if any(a.dtype!=bool or a.shape!=snr.shape or not a.any() for a in (snr,outer,local0,local90)): raise ValueError("Invalid saved ROI")
    if columns.dtype!=bool or columns.shape!=snr.shape+(2,): raise ValueError("Invalid saved columns")
    if np.any(columns[:,:,0]&columns[:,:,1]): raise ValueError("Column overlap")
    if np.any(outer&~snr) or np.any(local0&~outer) or np.any(local90&~outer): raise ValueError("Nesting failed")
    rois=np.stack([np.stack([snr,snr]),np.stack([local0,local90]),np.stack([outer,outer])])
    support=np.empty((3,2,5)+snr.shape,dtype=bool)
    for r in range(3):
        for t in range(2):
            m=rois[r,t]
            support[r,t,0]=m; support[r,t,1]=m&columns[:,:,0]; support[r,t,2]=m&columns[:,:,1]
            support[r,t,3]=support[r,t,1+t]; support[r,t,4]=support[r,t,2-t]
    if np.any(support.sum(axis=(-2,-1))==0): raise ValueError("Empty column submask")
    return rois,support
def means_from_native(maps,slices,support):
    result={}
    for c,s in slices.items():
        values=np.asarray(maps[:,:,s-1],dtype=np.float64)
        out=np.empty((len(s),)+support.shape[:3])
        for r in range(3):
            for t in range(2):
                for p in range(5):
                    selected=values[support[r,t,p],:]
                    if not np.all(np.isfinite(selected)): raise ValueError("Nonfinite ROI pixels")
                    out[:,r,t,p]=selected.mean(axis=0)
        result[c]=out
    return result
def reconstruct_plan(base_values,opto_values,seed,count,saved_deltas):
    rng=np.random.RandomState(seed); plan2={}; plan4={}; base={}; reproduced=np.empty((count,8))
    for c in sorted(base_values):
        v=vector(base_values[c]); n=len(v)
        ix=np.floor(rng.random_sample(n*count)*n).astype(np.int64).reshape((n,count),order="F")
        plan2[c]=ix; base[c]=v[ix].mean(axis=0)
    for j,(oc,bc,*_) in enumerate(LINKS):
        v=vector(opto_values[oc]); n=len(v)
        ix=np.floor(rng.random_sample(n*count)*n).astype(np.int64).reshape((n,count),order="F")
        plan4[oc]=ix; reproduced[:,j]=v[ix].mean(axis=0)-base[bc]
    discrepancy=float(np.max(np.abs(reproduced-saved_deltas)))
    if discrepancy>1e-14: raise ValueError("Cannot reproduce original MATLAB bootstrap plan")
    return plan2,plan4,discrepancy
def sample_means(trials,indices): return trials[indices].mean(axis=0)
def effects_from_trials(base,opto,plan2,plan4):
    count=next(iter(plan2.values())).shape[1]; point=np.empty((8,3,5)); draws=np.empty((count,8,3,5))
    b={c:sample_means(a,plan2[c]) for c,a in base.items()}; o={c:sample_means(a,plan4[c]) for c,a in opto.items()}
    for j,(oc,bc,v,c,target) in enumerate(LINKS):
        t=target//90
        point[j]=opto[oc][:,:,t,:].mean(axis=0)-base[bc][:,:,t,:].mean(axis=0)
        draws[:,j]=o[oc][:,:,t,:]-b[bc][:,:,t,:]
    mod=np.empty((4,3,5)); md=np.empty((count,4,3,5)); visual=np.empty_like(mod); vd=np.empty_like(md)
    for i,(v,target) in enumerate(PAIRS):
        low=next(j for j,x in enumerate(LINKS) if x[2:]==(v,0,target))
        high=next(j for j,x in enumerate(LINKS) if x[2:]==(v,40,target)); t=target//90
        mod[i]=point[high]-point[low]; md[:,i]=draws[:,high]-draws[:,low]
        b0=LINKS[low][1]; b40=LINKS[high][1]
        visual[i]=base[b40][:,:,t,:].mean(axis=0)-base[b0][:,:,t,:].mean(axis=0)
        vd[:,i]=b[b40][:,:,t,:]-b[b0][:,:,t,:]
    return point,draws,mod,md,visual,vd
def statistics(point,draws):
    ci=np.quantile(draws,[.025,.975],axis=0,method="linear")
    return dict(Estimate=point,SE=draws.std(axis=0,ddof=1),CI95Low=ci[0],CI95High=ci[1],
                FractionAboveZero=(draws>0).mean(axis=0),FractionBelowZero=(draws<0).mean(axis=0))
def csv_summary(output,name,point,draws,is_effect=False):
    stats=statistics(point,draws); rows=[]
    for i,item in enumerate(LINKS if is_effect else PAIRS):
        if is_effect: oc,bc,v,c,target=item
        else: v,target=item; c="40-0"; oc=bc=""
        for r,roi in enumerate(ROIS):
            for p,pop in enumerate(POPS):
                rows.append(dict(PointID=i+1,ROI=roi,VisualOrientation=v,Contrast=c,Target="T%d"%target,
                    Congruency="congruent" if v==target else "incongruent",Population=pop,R4Condition=oc,R2Condition=bc,
                    **{k:float(a[i,r,p]) for k,a in stats.items()}))
    with (output/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return stats
def redistribution_summary(output,mod,draws):
    stats=statistics(mod[:,:,3]-mod[:,:,4],draws[:,:,:,3]-draws[:,:,:,4])
    rows=[dict(VisualOrientation=v,Target="T%d"%t,ROI=roi,**{k:float(a[i,r]) for k,a in stats.items()})
          for i,(v,t) in enumerate(PAIRS) for r,roi in enumerate(ROIS)]
    with (Path(output)/"januaryNativeTargetMinusOpponentModulation.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    return stats
def hash_file(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b""): h.update(chunk)
    return h.hexdigest()

def write_native_mat(path,arrays):
    """MATLAB Level-5 doubles with original N-D scientific array dimensions."""
    def tag(kind,payload):
        return struct.pack("<II",kind,len(payload))+payload+b"\x00"*((-len(payload))%8)
    header=b"MATLAB 5.0 MAT-file, January native empirical decomposition"
    with Path(path).open("wb") as f:
        f.write(header.ljust(116,b" ")+b"\x00"*8+b"\x00\x01IM")
        for name,value in arrays.items():
            a=np.asarray(value,dtype="<f8")
            if a.ndim==0:a=a.reshape((1,1))
            elif a.ndim==1:a=a[:,None]
            if a.dtype.kind!="f" or not a.size:raise ValueError("Require nonempty numeric arrays")
            payload=tag(6,struct.pack("<II",6,0))+tag(5,np.array(a.shape,dtype="<i4").tobytes())
            payload+=tag(1,name.encode("ascii"))+tag(9,a.tobytes(order="F"))
            encoded=zlib.compress(tag(14,payload),6)
            f.write(struct.pack("<II",15,len(encoded))+encoded)
def make_plots(output,point,draws,mod,md,visual,vd):
    from reportlab.graphics.shapes import Drawing,Line,Rect,String,Circle
    from reportlab.graphics import renderSVG
    from reportlab.lib.colors import HexColor
    colors=[HexColor(x) for x in ("#1b728a","#ca6349","#78833c")]; black=HexColor("#20303c")
    def panel(d,box,title,values,uncertainty,labels,legends):
        x,y,w,h=box; values=np.asarray(values)*1e4
        bounds=np.quantile(uncertainty,[.025,.975],axis=0,method="linear")*1e4
        lo=min(0,float(bounds.min()),float(values.min())); hi=max(0,float(bounds.max()),float(values.max()))
        span=max(hi-lo,1e-6); lo-=.15*span; hi+=.15*span
        left=x+48; bottom=y+47; width=w-70; height=h-90
        def yy(a): return bottom+height*(a-lo)/(hi-lo)
        d.add(String(x+8,y+h-17,title,fontName="Helvetica-Bold",fontSize=11,fillColor=black))
        for a in np.linspace(lo,hi,5):
            py=yy(a); d.add(Line(left,py,left+width,py,strokeColor=HexColor("#e1e6e9"),strokeWidth=.5))
            d.add(String(left-7,py-3,"%g"%float("%.2g"%a),textAnchor="end",fontSize=8,fillColor=black))
        d.add(Line(left,yy(0),left+width,yy(0),strokeColor=HexColor("#87949c"),strokeWidth=.8))
        d.add(Line(left,bottom,left,bottom+height,strokeColor=black,strokeWidth=.6))
        n,k=values.shape
        for i,label in enumerate(labels):
            cx=left+(i+.5)*width/n
            d.add(String(cx,bottom-16,label,textAnchor="middle",fontSize=8,fillColor=black))
            for j in range(k):
                px=cx+(j-(k-1)/2)*min(15,width/n/(k+1)); color=colors[j%len(colors)]
                yl,yh=yy(bounds[0,i,j]),yy(bounds[1,i,j])
                d.add(Line(px,yl,px,yh,strokeColor=color,strokeWidth=1.1))
                for py in (yl,yh): d.add(Line(px-3,py,px+3,py,strokeColor=color,strokeWidth=1.1))
                d.add(Circle(px,yy(values[i,j]),3,fillColor=color,strokeColor=color))
        for j,label in enumerate(legends):
            lx=left+j*width/max(1,len(legends))
            d.add(Circle(lx,y+12,3,fillColor=colors[j%len(colors)],strokeColor=None))
            d.add(String(lx+7,y+9,label,fontSize=8,fillColor=black))
    def figure(name,title,subtitle,panels):
        d=Drawing(1100,700); d.add(Rect(0,0,1100,700,fillColor=HexColor("#ffffff"),strokeColor=None))
        d.add(String(25,675,title,fontName="Helvetica-Bold",fontSize=16,fillColor=black))
        d.add(String(25,655,subtitle,fontSize=10,fillColor=black))
        for box,args in zip([(10,342,540,295),(550,342,540,295),(10,40,540,295),(550,40,540,295)],panels):
            panel(d,box,*args)
        d.add(String(25,16,"Mean dF/F in 10^-4 units; dots=point estimates, whiskers=paired-trial percentile 95% CIs.",fontSize=9,fillColor=black))
        renderSVG.drawToFile(d,str(output/name))
    labels=["V0 T0","V0 T90","V90 T0","V90 T90"]
    panels=[(roi+" matched baseline visual drive",visual[:,r,0,None],vd[:,:,r,0,None],labels,["R2 40%-0%"])
            for r,roi in enumerate(ROIS)]
    panels.append(("Primary SNR baseline column visual drive",visual[:,0,1:3],vd[:,:,0,1:3],labels,["0-degree columns","90-degree columns"]))
    figure("januaryBaselineVisualDrive.svg","Matched-baseline visual response","Native R2 40%-0%; local contours differ by optostim target.",panels)
    panels=[]
    for v,t in PAIRS:
        js=[next(j for j,x in enumerate(LINKS) if x[2:]==(v,c,t)) for c in (0,40)]
        panels.append(("V%d + T%d (%s)"%(v,t,"congruent" if v==t else "incongruent"),
                       point[js,:,0],draws[:,js,:,0],["0%","40%"],list(ROIS)))
    figure("januaryNetMatchedEffects.svg","Net matched-baseline patterned-opto effects","DeltaNet=mean_ROI(R4)-mean_ROI(R2); no target sign flip.",panels)
    panels=[(roi+" net contrast modulation",mod[:,r,0,None],md[:,:,r,0,None],labels,["DeltaNet 40%-0%"]) for r,roi in enumerate(ROIS)]
    panels.append(("Mean of four net modulations",mod[:,:,0].mean(axis=0)[None,:],md[:,:,:,0].mean(axis=1)[:,None,:],
                   ["Unweighted mean"],list(ROIS)))
    figure("januaryNetContrastModulation.svg","Contrast modulation of the net opto increment","Negative values mean a smaller matched-baseline opto increment at 40%.",panels)
    for r,roi in enumerate(ROIS):
        panels=[]
        for v,t in PAIRS:
            js=[next(j for j,x in enumerate(LINKS) if x[2:]==(v,c,t)) for c in (0,40)]
            panels.append(("V%d + T%d (%s)"%(v,t,"congruent" if v==t else "incongruent"),
                           point[js,r,1:3],draws[:,js,r,1:3],["0%","40%"],["0-degree columns","90-degree columns"]))
        figure("januaryColumnEffects_"+roi+".svg",roi+": column-resolved native opto effects",
               "R4 minus exact matched R2; independent saved orientation-column masks.",panels)
    panels=[(roi+": target/opponent modulation",mod[:,r,3:5],md[:,:,r,3:5],labels,["Target columns","Opponent columns"])
            for r,roi in enumerate(ROIS)]
    selected=[1,2]
    panels.append(("SNR incongruent redistribution",np.stack([mod[selected,0,3],-mod[selected,0,4]],axis=1),
                   np.stack([md[:,selected,0,3],-md[:,selected,0,4]],axis=2),["V0 T90","V90 T0"],
                   ["Target change","Minus opponent change"]))
    figure("januaryTargetOpponentModulation.svg","Target versus opponent contrast modulation",
           "Congruent: V0/T0, V90/T90; incongruent: V0/T90, V90/T0. Pairs remain separate.",panels)

def run(output,library,bootstrap_dir,linkage_file,summary_file,data_root):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    bootstrap_dir=Path(bootstrap_dir); data_root=Path(data_root); bootfile=bootstrap_dir/"januaryNeuralBootstrap.mat"
    with (bootstrap_dir/"januaryNeuralUncertainty.csv").open(newline="",encoding="utf-8-sig") as f: rows=list(csv.DictReader(f))
    paths={"Summary":Path(summary_file),"Bootstrap":bootfile,"Linkage":Path(linkage_file),
           "GaussianFit":data_root/"gaussianFit.mat","SavedColumns":data_root/"M28S20240126P2.mat"}
    hashes={k:hash_file(p) for k,p in paths.items()}
    with NativeMat(summary_file,library) as s:
        ids=s.get("/analysisBlockID").ravel(); b=int(np.flatnonzero(ids==113)[0])
        if b!=35: raise ValueError("R4 block identity changed")
        for field,value in [("date","20240126"),("run","4"),("monkey","Chip")]:
            a=s.reference("/datastruct/"+field,112)
            if "".join(chr(int(c)) for c in a.ravel(order="F"))!=value: raise ValueError("Summary identity differs")
        if not np.array_equal(s.get("/bitmapData/gaussianContourLevel")[0,:,b],[74,64]): raise ValueError("Contours changed")
        if not np.array_equal(s.get("/bitmapData/orts")[0,:,b],[0,90]): raise ValueError("Column order changed")
        snr=s.get("/imagingData/mask")[:,:,b].astype(bool)
        outer=s.reference("/imagingData/gaussfit/area",b*200).astype(bool)
        local=[s.reference("/imagingData/gaussfit/area",b*200+k-1).astype(bool) for k in (74,64)]
        refcols=s.get("/bitmapData/columnarbitmap")[:,:,:,b]; coreg=s.get("/bitmapData/columnarbitmapCoreg")[:,:,:,b]
    fit=load_v5(paths["GaussianFit"],{"ROIMaskgaussian"})["ROIMaskgaussian"]["Items"]
    for k,m in [(1,outer),(74,local[0]),(64,local[1])]:
        if not np.array_equal(m,fit[k-1]["area"]): raise ValueError("Saved Gaussian reuse failed")
    if not all(np.all(~fit[k+1]["area"]|fit[k]["area"]) for k in range(199)): raise ValueError("Contour ordering changed")
    saved=load_v5(paths["SavedColumns"],{"columnarBitmap"})["columnarBitmap"]
    independent=np.stack([saved[:,:,0]>saved[:,:,1],saved[:,:,1]>saved[:,:,0]],axis=2)
    if not np.array_equal(refcols,independent): raise ValueError("Independent columns changed")
    # Fixed historical camera-column threshold, no new threshold or transform.
    columns=coreg>.5; roimasks,support=build_masks(snr,outer,*local,columns)
    with NativeMat(bootfile,library) as s:
        seed=int(s.get("/boot/Seed").item()); count=int(s.get("/boot/Replicates").item())
        if count!=5000 or seed!=4172603: raise ValueError("Bootstrap identity changed")
        d=s.get("/boot/Deltas"); bs=s.get("/boot/BaselineTrialProjections"); os=s.get("/boot/OptoTrialProjections")
        slice2=s.get("/boot/BaselineSlices"); slice4=s.get("/boot/OptoSlices")
        trials2=s.get("/boot/BaselineTSTrials"); trials4=s.get("/boot/OptoTSTrials")
    cs2=sorted({x[1] for x in LINKS}); cs4=sorted({x[0] for x in LINKS})
    plan2,plan4,plan_error=reconstruct_plan({c:bs[c-1] for c in cs2},{c:os[c-1] for c in cs4},seed,count,d)
    with NativeMat(linkage_file,library) as s:
        W2=s.get("/result/Baseline/ReferenceMap"); m2=s.get("/result/Baseline/ReferenceMask").astype(bool)
        W4=s.get("/result/R4Observation/SessionReferenceMap"); m4=s.get("/result/R4Observation/SessionMask").astype(bool)
        saved2=s.get("/result/Baseline/Behavior/Maps"); saved4=s.get("/result/R4Observation/Behavior/Maps")
    ts={}; values={}; native={}; provenance={}; projerr=[]; maperr=[]; manual=[]; trialhash={}
    for run,conditions,saved_slices,saved_trials,saved_proj,W,wm,savedmaps in [
        (2,cs2,slice2,trials2,bs,W2,m2,saved2),(4,cs4,slice4,trials4,os,W4,m4,saved4)]:
        source=data_root/("run%d"%run)/("M28D20240126R%dStabIntgS004E010.mat"%run)
        tsfile=data_root/("run%d"%run)/("M28D20240126R%dTS.mat"%run)
        trialhash["R%dDataTrial"%run]=hash_file(source); trialhash["R%dTS"%run]=hash_file(tsfile)
        print("Read original native R%d trials"%run,flush=True)
        ts[run]=load_v5(tsfile,{"TS"})["TS"]; data=load_v5(source,{"DataTrial"})["DataTrial"]
        if data.shape[:2]!=(512,512): raise ValueError("Native grid changed")
        all_slices,all_trials=trial_lists(ts[run],data.shape[2]); selected={c:all_slices[c] for c in conditions}
        for c in conditions:
            if not np.array_equal(selected[c],integer_vector(saved_slices[c-1])) or not np.array_equal(all_trials[c],integer_vector(saved_trials[c-1])):
                raise ValueError("Original saved-valid order changed")
        values[run]=means_from_native(data,selected,support); native[run]={}; provenance[run]={}
        for c in conditions:
            maps=data[:,:,selected[c]-1].astype(np.float64); meanmap=maps.mean(axis=2); native[run][c]=meanmap
            e=float(np.max(np.abs(meanmap-savedmaps[:,:,c-1])))
            if e>1e-12: raise ValueError("Native mean differs from saved condition map")
            maperr.append(e)
            projection=(maps[wm,:]*W[wm,None]).sum(axis=0)/np.abs(W[wm]).sum()
            e=float(np.max(np.abs(projection-vector(saved_proj[c-1]))))
            if e>1e-12: raise ValueError("Original trial projections differ")
            projerr.append(e)
            for r in range(3):
                for t in range(2):
                    for p in range(5): manual.append(abs(meanmap[support[r,t,p]].mean()-values[run][c][:,r,t,p].mean()))
            provenance[run][c]={"Slices":selected[c].tolist(),"TSTrials":all_trials[c].tolist(),"TrialCount":len(selected[c])}
        del data,maps; gc.collect()
    check_links(ts[2]["Header"]["Conditions"],ts[4]["Header"]["Conditions"],rows)
    for j,(oc,bc,*_) in enumerate(LINKS):
        if len(values[2][bc])!=int(rows[j]["BaselineTrialCount"]) or len(values[4][oc])!=int(rows[j]["OptoTrialCount"]): raise ValueError("Trial counts differ")
    point,draws,mod,md,visual,vd=effects_from_trials(values[2],values[4],plan2,plan4)
    delta=np.stack([native[4][oc]-native[2][bc] for oc,bc,*_ in LINKS],axis=2)
    for j,(_,_,_,_,target) in enumerate(LINKS):
        for r in range(3):
            for p in range(5): manual.append(abs(delta[:,:,j][support[r,target//90,p]].mean()-point[j,r,p]))
    if max(manual)>1e-12: raise ValueError("Manual native-map mean reproduction failed")
    es=csv_summary(output,"januaryNativeEffects.csv",point,draws,True)
    ms=csv_summary(output,"januaryNativeContrastModulation.csv",mod,md)
    vs=csv_summary(output,"januaryNativeBaselineVisualDrive.csv",visual,vd)
    redistribution_summary(output,mod,md)
    avg=statistics(mod.mean(axis=0),md.mean(axis=1))
    with (output/"januaryNativeMeanModulation.csv").open("w",newline="",encoding="utf-8") as f:
        records=[dict(ROI=roi,Population=pop,**{k:float(a[r,p]) for k,a in avg.items()}) for r,roi in enumerate(ROIS) for p,pop in enumerate(POPS)]
        writer=csv.DictWriter(f,fieldnames=list(records[0])); writer.writeheader(); writer.writerows(records)
    packed={"NativeDeltaMaps":delta,"ROIMasks":roimasks.astype(float),"ColumnMasks":columns.astype(float),
        "SupportMasks":support.astype(float),"Effects":point,"EffectDraws":draws,"ContrastModulation":mod,"ContrastModulationDraws":md,
        "BaselineVisualDrive":visual,"BaselineVisualDriveDraws":vd,"Links":np.array(LINKS),"Pairs":np.array(PAIRS),
        "Seed":seed,"Replicates":count,"ROIPixelCounts":support.sum(axis=(-2,-1)),"SummaryBlock":36,"DatastructEntry":113,
        "CentralContourIndices":np.array([74,64])}
    for name,stats in [("Effect",es),("Modulation",ms),("VisualDrive",vs),("MeanModulation",avg)]:
        for key,a in stats.items(): packed[name+key]=a
    for run,plan in [(2,plan2),(4,plan4)]:
        for c,ix in plan.items():
            packed["R%dCondition%dResamplingPositions"%(run,c)]=ix+1
            packed["R%dCondition%dSlices"%(run,c)]=provenance[run][c]["Slices"]
            packed["R%dCondition%dTSTrials"%(run,c)]=provenance[run][c]["TSTrials"]
            packed["R%dCondition%dTrialMeans"%(run,c)]=values[run][c]
    write_native_mat(output/"januaryNativeOptoDecomposition.mat",packed)
    make_plots(output,point,draws,mod,md,visual,vd)
    if hashes!={k:hash_file(p) for k,p in paths.items()}: raise ValueError("Original input modified")
    manifest={"SourcePaths":{k:str(p) for k,p in paths.items()},"SourceSHA256":hashes,"NativeTrialSHA256":trialhash,
        "Seed":seed,"Replicates":count,"PriorSignedBootstrapReproductionMaxAbsError":plan_error,
        "OriginalTrialProjectionMaxAbsError":max(projerr),"SavedConditionMapMaxAbsError":max(maperr),"NativeManualMeanMaxAbsError":float(max(manual)),
        "ROIOrder":list(ROIS),"PopulationOrder":list(POPS),"ROIPrimary":"Unmodified imagingData.mask(:,:,36); arithmetic mean",
        "LocalROI":"Exact saved target-specific contours74(T0)/64(T90); means, not sums",
        "SensitivityROI":"Saved contour1, broadest generated positive-threshold mask; not a biological full-support boundary",
        "ColumnDefinition":"Saved columnarbitmapCoreg(:,:,:,36)>0.5: fixed historical rule, no new threshold/transform",
        "CoordinateConvention":"Unfiltered unwarped native same-index DeltaMap=R4-R2; identical saved supports used for both runs",
        "CoordinateLimitation":"R2 reference green versus R4 green3 small registration difference retained; no new map registration/drift correction",
        "Sampling":"Original mt19937ar seed plan reproduced; baseline conditions then opto conditions; same positions reused for all observables/targets",
        "Uncertainty":"Saved-valid condition trials conditional on fixed maps/masks; excludes drift and calibration/mask uncertainty",
        "Fractions":"Strict above/below zero descriptive bootstrap frequencies, not posterior probabilities or calibrated p-values",
        "Congruency":"Orientation equals target; zero-contrast labels nominal",
        "NetDefinition":"mean_ROI(R4)-mean_ROI(R2), no sign flip; modulation=Delta40-Delta0",
        "ApertureCaution":"Local supports differ by target; between-target comparisons include aperture differences",
        "ModelChanged":False,"FilteringIntroduced":False,"OriginalInputsUnchanged":True,"TrialProvenance":provenance}
    (output/"januaryNativeProvenance.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    print(json.dumps({"MeanNet":{roi:{k:float(a[r,0]) for k,a in avg.items()} for r,roi in enumerate(ROIS)},
                     "PrimaryNetModulation":{k:a[:,0,0].tolist() for k,a in ms.items()}},indent=2),flush=True)
    return point,draws,mod,md,visual,vd

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir"); parser.add_argument("--hdf5-library",required=True)
    parser.add_argument("--bootstrap-dir",required=True); parser.add_argument("--linkage-file",required=True)
    parser.add_argument("--summary-file",required=True); parser.add_argument("--data-root",required=True)
    a=parser.parse_args(); run(a.output_dir,a.hdf5_library,a.bootstrap_dir,a.linkage_file,a.summary_file,a.data_root)
