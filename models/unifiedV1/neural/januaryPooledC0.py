"""January empirical pooled-C0 diagnostic; no fitting, calibration or map changes."""
import argparse,csv,gc,json,sys
from pathlib import Path
import numpy as np
from januaryNativeOptoDecomposition import (
    NativeMat,load_v5,trial_lists,integer_vector,vector,means_from_native,
    statistics,sample_means,hash_file,write_native_mat,ROIS,POPS,PAIRS)

GROUPS=((2,(2,7),"R2C0"),(2,(6,),"R2C40V0"),(2,(11,),"R2C40V90"),
        (4,(3,13),"R4C0T0"),(4,(4,14),"R4C0T90"),
        (4,(11,),"R4C40V0T0"),(4,(12,),"R4C40V0T90"),
        (4,(21,),"R4C40V90T0"),(4,(22,),"R4C40V90T90"))
SEED=4172603
REPLICATES=5000

def pool_trials(values,conditions):
    """Concatenate actual valid trial rows: each trial has equal weight."""
    selected=[np.asarray(values[c]) for c in conditions]
    if any(a.ndim!=2 or not len(a) or not np.isfinite(a).all() for a in selected):
        raise ValueError("Invalid/nonfinite per-trial measurements")
    if len({a.shape[1] for a in selected})!=1:raise ValueError("Observable shape mismatch")
    return np.concatenate(selected,axis=0)

def resampling_plan(groups,seed=SEED,count=REPLICATES):
    """Fresh pooled-trial plan; old nominal-condition bootstrap outputs are not averaged."""
    if count<2:raise ValueError("Require at least two replicates")
    rng=np.random.RandomState(seed); plan={}
    for name,trials in groups.items():
        n=len(trials)
        if not n:raise ValueError("Empty physical group")
        plan[name]=np.floor(rng.random_sample(n*count)*n).astype(np.int64).reshape((n,count),order="F")
    return plan

def native_part(a,target):
    return np.asarray(a)[...,:30].reshape(np.asarray(a).shape[:-1]+(3,2,5))[...,target//90,:]

def observables(means):
    """The same C0 effect per target is reused for both actual C40 visual orientations."""
    low=[]; high=[]; visual=[]; signed_low=[]; signed_high=[]
    for target in (0,90):
        b=means["R2C0"];o=means["R4C0T%d"%target]
        low.append(native_part(o,target)-native_part(b,target))
        signed_low.append(o[...,-1]-b[...,-1])
    # For bootstrap arrays leading dimension is replicate. Pair/target axes follow it.
    axis=0 if means["R2C0"].ndim==1 else 1
    low=np.stack(low,axis=axis); signed_low=np.stack(signed_low,axis=axis)
    for v,target in PAIRS:
        b=means["R2C40V%d"%v];o=means["R4C40V%dT%d"%(v,target)]
        high.append(native_part(o,target)-native_part(b,target))
        visual.append(native_part(b,target)-native_part(means["R2C0"],target))
        signed_high.append(o[...,-1]-b[...,-1])
    high=np.stack(high,axis=axis);visual=np.stack(visual,axis=axis)
    signed_high=np.stack(signed_high,axis=axis)
    ti=[t//90 for v,t in PAIRS]
    mod=high-np.take(low,ti,axis=axis)
    smod=signed_high-np.take(signed_low,ti,axis=axis)
    signs=np.array([-1 if t==0 else 1 for v,t in PAIRS])
    return dict(PooledC0Effect=low,C40Effect=high,ContrastModulation=mod,
                BaselineVisualDrive=visual,SignedPooledC0Effect=signed_low,
                SignedC40Effect=signed_high,SignedContrastModulation=smod,
                TargetAlignedSignedContrastModulation=smod*signs)

def run_analysis(groups,plan):
    point=observables({name:a.mean(axis=0) for name,a in groups.items()})
    draws=observables({name:sample_means(a,plan[name]) for name,a in groups.items()})
    return point,draws

def row_identity(index,pooled=False):
    if pooled:
        return dict(VisualOrientation="undefined",Contrast="0 pooled",Target="T%d"%(90*index),
                    Congruency="undefined")
    v,t=PAIRS[index]
    return dict(VisualOrientation=v,Contrast="40 minus pooled 0",Target="T%d"%t,
                Congruency="congruent" if v==t else "incongruent")

def write_csv(path,rows):
    with Path(path).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def summary_rows(point,draws,pooled=False,contrast=None):
    stats=statistics(point,draws); rows=[]
    for i in range(len(point)):
        label=row_identity(i,pooled)
        if contrast is not None:label["Contrast"]=contrast
        for r,roi in enumerate(ROIS):
            for p,pop in enumerate(POPS):
                rows.append(dict(**label,ROI=roi,Population=pop,
                                 **{k:float(a[i,r,p]) for k,a in stats.items()}))
    return rows

def signed_rows(point,draws,pooled=False,contrast=None):
    stats=statistics(point,draws); rows=[]
    for i in range(len(point)):
        label=row_identity(i,pooled)
        if contrast is not None:label["Contrast"]=contrast
        rows.append(dict(**label,Observable="ExistingSignedOrientationProjection",
                         **{k:float(a[i]) for k,a in stats.items()}))
    return rows

def negative_controls(out,cache,projection):
    """Original nominal-label control only; retained old positions never enter pooled inference."""
    rows=[]
    for run,pairs in [(2,[(2,7,"baseline")]),(4,[(3,13,"T0"),(4,14,"T90")])]:
        for c0,c90,target in pairs:
            prefix=lambda c:"R%dCondition%d"%(run,c)
            x=cache[prefix(c0)+"TrialMeans"];y=cache[prefix(c90)+"TrialMeans"]
            ix=integer_vector(cache[prefix(c0)+"Slices"])
            iy=integer_vector(cache[prefix(c90)+"Slices"])
            if len(ix)!=len(x) or len(iy)!=len(y):raise ValueError("Negative-control trial mismatch")
            px=cache[prefix(c0)+"ResamplingPositions"].astype(np.int64)-1
            py=cache[prefix(c90)+"ResamplingPositions"].astype(np.int64)-1
            dx=sample_means(x,px);dy=sample_means(y,py)
            targets=(0,90) if run==2 else (int(target[1:]),)
            for t in targets:
                stats=statistics(y[:,:,t//90,:].mean(axis=0)-x[:,:,t//90,:].mean(axis=0),
                                 dy[:,:,t//90,:]-dx[:,:,t//90,:])
                for r,roi in enumerate(ROIS):
                    for p,pop in enumerate(POPS):
                        rows.append(dict(Run=run,Target=target,ApertureTarget="T%d"%t,ROI=roi,
                            Population=pop,V0Condition=c0,V90Condition=c90,V0N=len(x),V90N=len(y),
                            V0Mean=float(x[:,r,t//90,p].mean()),V90Mean=float(y[:,r,t//90,p].mean()),
                            DifferenceDefinition="nominal V90 minus V0 at C0",Congruency="undefined",
                            **{k:float(a[r,p]) for k,a in stats.items()}))
            x=vector(projection[run][c0-1]);y=vector(projection[run][c90-1])
            stats=statistics(y.mean()-x.mean(),sample_means(y,py)-sample_means(x,px))
            rows.append(dict(Run=run,Target=target,ApertureTarget="existing projection",ROI="ExistingProjection",
                Population="SignedProjection",V0Condition=c0,V90Condition=c90,V0N=len(x),V90N=len(y),
                V0Mean=float(x.mean()),V90Mean=float(y.mean()),
                DifferenceDefinition="nominal V90 minus V0 at C0",Congruency="undefined",
                **{k:float(a) for k,a in stats.items()}))
    write_csv(out/"januaryC0NominalLabelNegativeControl.csv",rows)

def run(output,native_dir,bootstrap_dir,library,data_root):
    out=Path(output);out.mkdir(parents=True,exist_ok=True)
    native_dir=Path(native_dir);bootstrap_dir=Path(bootstrap_dir);data_root=Path(data_root)
    cachefile=native_dir/"januaryNativeOptoDecomposition.mat"
    manifestfile=native_dir/"januaryNativeProvenance.json"
    old=json.loads(manifestfile.read_text())
    bootfile=bootstrap_dir/"januaryNeuralBootstrap.mat"
    inputs={"NativeTrialCache":cachefile,"NativeManifest":manifestfile,"SignedTrialProjections":bootfile}
    hashes={k:hash_file(p) for k,p in inputs.items()}
    if hashes["SignedTrialProjections"]!=old["SourceSHA256"]["Bootstrap"]:raise ValueError("Signed input changed")
    cache=load_v5(cachefile)
    if tuple(cache["SupportMasks"].shape)!=(3,2,5,512,512):raise ValueError("Support definition changed")
    support=cache["SupportMasks"].astype(bool)
    with NativeMat(bootfile,library) as f:
        projection={2:f.get("/boot/BaselineTrialProjections"),4:f.get("/boot/OptoTrialProjections")}
        saved_slices={2:f.get("/boot/BaselineSlices"),4:f.get("/boot/OptoSlices")}
        saved_trials={2:f.get("/boot/BaselineTSTrials"),4:f.get("/boot/OptoTSTrials")}
    values={};provenance={};maps={};validation=[]
    for run in (2,4):
        cs=sorted({c for r,conditions,name in GROUPS if r==run for c in conditions})
        prefix=data_root/("run%d"%run)/("M28D20240126R%d"%run)
        source=Path(str(prefix)+"StabIntgS004E010.mat");tsfile=Path(str(prefix)+"TS.mat")
        inputs["R%dDataTrial"%run]=source;inputs["R%dTS"%run]=tsfile
        for key,path in [("R%dDataTrial"%run,source),("R%dTS"%run,tsfile)]:
            hashes[key]=hash_file(path)
            if hashes[key]!=old["NativeTrialSHA256"][key]:raise ValueError("Accepted source changed")
        ts=load_v5(tsfile,{"TS"})["TS"]
        print("Read unchanged native R%d trials for pooling/manual check"%run,flush=True)
        raw=load_v5(source,{"DataTrial","iFramesIntg","iFramesNmlTrial","iFramesAnch"})
        if not np.array_equal(integer_vector(raw["iFramesIntg"]),np.arange(4,11)):raise ValueError("Authoritative window changed")
        if not np.array_equal(integer_vector(raw["iFramesNmlTrial"]),[1,2,3]):raise ValueError("Normalization changed")
        if not np.array_equal(integer_vector(raw["iFramesAnch"]),[1,2,3]):raise ValueError("Anchor changed")
        data=raw.pop("DataTrial");slices,original=trial_lists(ts,data.shape[2])
        fresh=means_from_native(data,{c:slices[c] for c in cs},support)
        values[run]={};provenance[run]={};maps[run]={}
        for c in cs:
            key="R%dCondition%d"%(run,c)
            if not np.array_equal(slices[c],integer_vector(cache[key+"Slices"])):raise ValueError("Native valid order differs")
            if not np.array_equal(original[c],integer_vector(cache[key+"TSTrials"])):raise ValueError("TS order differs")
            if not np.array_equal(slices[c],integer_vector(saved_slices[run][c-1])):raise ValueError("Projection slice differs")
            if not np.array_equal(original[c],integer_vector(saved_trials[run][c-1])):raise ValueError("Projection TS differs")
            error=float(np.max(np.abs(fresh[c]-cache[key+"TrialMeans"])))
            if error>1e-12:raise ValueError("Unchanged native trial means differ")
            validation.append(error)
            values[run][c]=np.column_stack([fresh[c].reshape(len(fresh[c]),30),vector(projection[run][c-1])])
            provenance[run][c]=np.column_stack([np.full(len(slices[c]),c),slices[c],original[c]])
            maps[run][c]=data[:,:,slices[c]-1].astype(np.float64).mean(axis=2)
        # Independently form pooled maps from actual concatenated DataTrial slices, not condition means.
        for r,conditions,name in GROUPS:
            if r!=run:continue
            selected=np.concatenate([slices[c] for c in conditions])
            maps[run][name]=data[:,:,selected-1].astype(np.float64).mean(axis=2)
        del data,fresh;gc.collect()
    groups={name:pool_trials(values[r],conditions) for r,conditions,name in GROUPS}
    identities={name:np.concatenate([provenance[r][c] for c in conditions]) for r,conditions,name in GROUPS}
    if len(groups["R2C0"])!=24 or len(groups["R4C0T0"])!=19 or len(groups["R4C0T90"])!=20:raise ValueError("Saved-valid counts changed")
    plan=resampling_plan(groups);point,draws=run_analysis(groups,plan)
    delta0=np.stack([maps[4]["R4C0T%d"%t]-maps[2]["R2C0"] for t in (0,90)],axis=2)
    delta40=np.stack([maps[4]["R4C40V%dT%d"%(v,t)]-maps[2]["R2C40V%d"%v] for v,t in PAIRS],axis=2)
    modulation=delta40-delta0[:,:,[0,1,0,1]]
    for i,(v,t) in enumerate(PAIRS):
        for r in range(3):
            for p in range(5):
                validation.append(abs(modulation[:,:,i][support[r,t//90,p]].mean()-point["ContrastModulation"][i,r,p]))
    if max(validation)>1e-12:raise ValueError("Pooled native-map means differ from pooled trial means")
    packed={**point,**{name+"Draws":a for name,a in draws.items()},
            "NativePooledC0DeltaMaps":delta0,"NativeC40DeltaMaps":delta40,"NativeContrastModulationMaps":modulation,
            "Pairs":np.array(PAIRS),"Seed":SEED,"Replicates":REPLICATES,
            "SupportMasks":support.astype(float),"ROIPixelCounts":support.sum(axis=(-2,-1))}
    for name in groups:
        packed[name+"TrialObservables"]=groups[name];packed[name+"TrialIdentity"]=identities[name]
        packed[name+"ResamplingPositions"]=plan[name]+1
    for name in point:
        for key,a in statistics(point[name],draws[name]).items():packed[name+key]=a
    average=statistics(point["ContrastModulation"].mean(axis=0),draws["ContrastModulation"].mean(axis=1))
    combined=[dict(ROI=roi,Population=pop,**{k:float(a[r,p]) for k,a in average.items()})
              for r,roi in enumerate(ROIS) for p,pop in enumerate(POPS)]
    aligned=statistics(point["TargetAlignedSignedContrastModulation"].mean(),draws["TargetAlignedSignedContrastModulation"].mean(axis=1))
    combined.append(dict(ROI="ExistingProjection",Population="TargetAlignedSignedProjection",**{k:float(a) for k,a in aligned.items()}))
    write_csv(out/"januaryPooledCombinedModulation.csv",combined)
    for key,file,pooled,contrast in [
            ("PooledC0Effect","januaryPooledC0Effects.csv",True,"0 pooled"),
            ("C40Effect","januaryPooledC40Effects.csv",False,40),
            ("ContrastModulation","januaryPooledContrastModulation.csv",False,None),
            ("BaselineVisualDrive","januaryPooledBaselineVisualDrive.csv",False,"R2 40 minus pooled 0")]:
        write_csv(out/file,summary_rows(point[key],draws[key],pooled,contrast))
    for key in ("SignedPooledC0Effect","SignedC40Effect","SignedContrastModulation","TargetAlignedSignedContrastModulation"):
        write_csv(out/("januaryPooled"+key+".csv"),signed_rows(point[key],draws[key],"C0" in key,40 if "C40" in key else None))
    redistribution=statistics(point["ContrastModulation"][:,:,3]-point["ContrastModulation"][:,:,4],
                              draws["ContrastModulation"][:,:,:,3]-draws["ContrastModulation"][:,:,:,4])
    write_csv(out/"januaryPooledTargetMinusOpponentModulation.csv",
              [dict(**row_identity(i),ROI=roi,**{k:float(a[i,r]) for k,a in redistribution.items()})
               for i in range(4) for r,roi in enumerate(ROIS)])
    negative_controls(out,cache,projection)
    for key,a in average.items():packed["CombinedModulation"+key]=a
    for key,a in aligned.items():packed["CombinedTargetAlignedSignedModulation"+key]=a
    write_native_mat(out/"januaryPooledC0.mat",packed)
    roundtrip=load_v5(out/"januaryPooledC0.mat")
    if any(not np.array_equal(np.asarray(a).reshape(roundtrip[name].shape),roundtrip[name]) for name,a in packed.items()):
        raise ValueError("N-D MAT roundtrip changed values")
    make_plots(out,point,draws)
    if any(hash_file(p)!=hashes[k] for k,p in inputs.items()):raise ValueError("Input modified")
    report={"SourcePaths":{k:str(p) for k,p in inputs.items()},"SourceSHA256":hashes,"Seed":SEED,"Replicates":REPLICATES,
        "Groups":[dict(Run=r,Conditions=list(cs),Name=name,Count=len(groups[name]),TrialIdentityColumns=["Condition","DataTrialSlice","OriginalTSTrial"],
                       TrialIdentity=identities[name].tolist()) for r,cs,name in GROUPS],
        "Sampling":"Fresh unstratified empirical bootstrap of each underlying physical pool; group order as listed; MT19937 random_sample, floor(n*u), MATLAB column-major positions. Same positions for all observables. R2C0 shared all four pairs, R2C40 shared both targets per visual orientation, R4C0 shared both visual orientations per target. No artificial cross-run trial pairing.",
        "C0Congruency":"undefined; visual orientation metadata discarded at C0",
        "Normalization":"Each trial equal weight. Unequal target Ns retained. No fixation-marker or outcome selection.",
        "AnalysisDefinition":"Unchanged gaStabIntegrate response frames4:10; anchor/normalization1:3; nominal200-500ms, approximately20Hz.",
        "TaskInterpretation":"User-authoritative visual onset150ms after behavioral fixation/trial-start; intended window starts approximately50ms after onset.",
        "NonblockingClockNote":"Imaging-trigger versus behavioral-reference offset unresolved; observed120ms after imaging trigger is not the behavioral onset origin. Legacy20ms display shift not applied.",
        "ObservableDefinition":"Native ROI/column arithmetic mean R4-R2; target sign is applied ONLY to existing signed orientation projection.",
        "ApertureCaution":old["ApertureCaution"],"CoordinateLimitation":old["CoordinateLimitation"],
        "Uncertainty":old["Uncertainty"],"Fractions":old["Fractions"],"ROIOrder":list(ROIS),"PopulationOrder":list(POPS),
        "PriorSignedProjectionUnchanged":True,"PriorNativeTrialMeansMaxAbsError":float(max(validation)),
        "NativePooledMapManualCheck":"PASS all metrics/ROIs","MATRoundtrip":"PASS numeric N-D arrays",
        "ModelChanged":False,"InputsUnchanged":True,"PooledBootstrapFromOldDrawAverages":False}
    (out/"januaryPooledProvenance.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    brief={"Counts":{name:len(a) for name,a in groups.items()},
           "SNRNetModulation":{k:a[:,0,0].tolist() for k,a in statistics(point["ContrastModulation"],draws["ContrastModulation"]).items()},
           "SNRCombined":{k:float(a[0,0]) for k,a in average.items()},
           "TargetAlignedSignedModulation":{k:a.tolist() for k,a in statistics(point["TargetAlignedSignedContrastModulation"],draws["TargetAlignedSignedContrastModulation"]).items()},
           "TargetAlignedSignedCombined":{k:float(a) for k,a in aligned.items()},
           "ManualMaxAbsError":float(max(validation))}
    (out/"januaryPooledBrief.json").write_text(json.dumps(brief,indent=2),encoding="utf-8")
    print(json.dumps(brief,indent=2),flush=True)
    return point,draws

def make_plots(out,point,draws):
    from reportlab.graphics.shapes import Drawing,String,Line,Circle,Rect
    from reportlab.graphics import renderSVG
    from reportlab.lib.colors import HexColor,black
    colors=[HexColor("#187a9f"),HexColor("#d37330"),HexColor("#7865ad")]
    labels=["V0 T0","V0 T90","V90 T0","V90 T90","Mean"]
    def panel(d,box,title,values,replicas,legend,scale):
        x,y,w,h=box;values=np.asarray(values)*scale
        bounds=np.quantile(replicas,[.025,.975],axis=0,method="linear")*scale
        lo=min(0,float(bounds.min()),float(values.min()));hi=max(0,float(bounds.max()),float(values.max()))
        span=max(hi-lo,1e-6);lo-=.13*span;hi+=.13*span
        left=x+65;bottom=y+60;width=w-90;height=h-106
        yy=lambda a:bottom+height*(a-lo)/(hi-lo)
        d.add(String(x+8,y+h-22,title,fontName="Helvetica-Bold",fontSize=12,fillColor=black))
        for a in np.linspace(lo,hi,5):
            py=yy(a);d.add(Line(left,py,left+width,py,strokeColor=HexColor("#dce3e8"),strokeWidth=.5))
            d.add(String(left-8,py-3,"%.2g"%a,textAnchor="end",fontSize=9,fillColor=black))
        d.add(Line(left,yy(0),left+width,yy(0),strokeColor=HexColor("#818b93"),strokeWidth=1))
        n,k=values.shape
        for i in range(n):
            cx=left+(i+.5)*width/n
            d.add(String(cx,bottom-18,labels[i],textAnchor="middle",fontSize=9,fillColor=black))
            for j in range(k):
                px=cx+(j-(k-1)/2)*13;color=colors[j]
                yl,yh=yy(bounds[0,i,j]),yy(bounds[1,i,j])
                d.add(Line(px,yl,px,yh,strokeColor=color,strokeWidth=1.2))
                d.add(Line(px-3,yl,px+3,yl,strokeColor=color));d.add(Line(px-3,yh,px+3,yh,strokeColor=color))
                d.add(Circle(px,yy(values[i,j]),3,fillColor=color,strokeColor=color))
        for j,name in enumerate(legend):
            lx=left+j*width/max(1,len(legend))
            d.add(Circle(lx,y+17,3,fillColor=colors[j],strokeColor=None))
            d.add(String(lx+8,y+14,name,fontSize=9,fillColor=black))
    def figure(filename,title,subtitle,panels,footer):
        d=Drawing(1200,780);d.add(Rect(0,0,1200,780,fillColor=HexColor("#ffffff"),strokeColor=None))
        d.add(String(25,754,title,fontSize=18,fontName="Helvetica-Bold",fillColor=black))
        d.add(String(25,733,subtitle,fontSize=10,fillColor=black))
        for box,args in zip([(8,390,585,325),(605,390,585,325),(8,50,585,325),(605,50,585,325)],panels):
            panel(d,box,*args)
        d.add(String(25,20,footer,fontSize=9,fillColor=black))
        renderSVG.drawToFile(d,str(out/filename))
    def add_mean(a,b):
        return np.concatenate([a,a.mean(axis=0,keepdims=True)]),np.concatenate([b,b.mean(axis=1,keepdims=True)],axis=1)
    mod=point["ContrastModulation"];md=draws["ContrastModulation"]
    panels=[]
    for r,roi in enumerate(ROIS):
        a,b=add_mean(mod[:,r,0,None],md[:,:,r,0,None])
        panels.append((roi+" net modulation (dF/F x 10^3)",a,b,["40% minus pooled C0"],1e3))
    a,b=add_mean(point["TargetAlignedSignedContrastModulation"][:,None],draws["TargetAlignedSignedContrastModulation"][:,:,None])
    panels.append(("Signed orientation-selective modulation (x 10^4)",a,b,["Target-aligned signed projection"],1e4))
    figure("januaryPooledNetAndSignedModulation.svg","Pooled-zero contrast modulation",
           "All saved-valid C0 trials pooled within baseline / target; C0 congruency undefined. No rebalancing.",
           panels,"Dots=point estimates; whiskers=joint trial-bootstrap percentile95% CI (5000 draws, seed4172603). Local apertures differ by target.")
    panels=[]
    for r,roi in enumerate(ROIS):
        a,b=add_mean(mod[:,r,3:5],md[:,:,r,3:5])
        panels.append((roi+" target/opponent (dF/F x 10^3)",a,b,["Target columns","Opponent columns"],1e3))
    a,b=add_mean((mod[:,0,3]-mod[:,0,4])[:,None],(md[:,:,0,3]-md[:,:,0,4])[:,:,None])
    panels.append(("SNR relative target-minus-opponent (x 10^3)",a,b,["Relative redistribution"],1e3))
    figure("januaryPooledTargetOpponentModulation.svg","Column-resolved modulation against pooled C0",
           "Native arithmetic means, no target sign flip; local supports74(T0)/64(T90), outer1 sensitivity.",
           panels,"Actual C40 congruency: V0/T0 and V90/T90 congruent; other two incongruent. C0 has no congruency.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir");parser.add_argument("--native-dir",required=True)
    parser.add_argument("--bootstrap-dir",required=True);parser.add_argument("--hdf5-library",required=True)
    parser.add_argument("--data-root",required=True)
    a=parser.parse_args()
    run(a.output_dir,a.native_dir,a.bootstrap_dir,a.hdf5_library,a.data_root)
