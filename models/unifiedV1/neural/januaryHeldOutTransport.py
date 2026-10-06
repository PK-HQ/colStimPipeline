"""Frozen held-out neural transport. No optimizer, decoder, calibration fit or architecture change."""
import csv,json,sys,gc,math
from pathlib import Path
import numpy as np
from januaryNeuralBehavioralBridge import REPO,ROOT,POOLED,HDF,PAIRS,write_csv,json_write,pack_stats,condition_records
from januaryNativeOptoDecomposition import load_v5,NativeMat,trial_lists,means_from_native,sample_means,hash_file,write_native_mat,check_links
from januarySavedArchive import Archive,chars
from januaryPooledC0 import resampling_plan,observables
from auditJanuaryR3Canonical import check_window,verify_c0
from compareJanuaryR3FrozenEncoder import normalize
OUT=ROOT/'held-out-calibration-transport'
R3=ROOT/'january-r3-canonical'
CAL=Path('C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-calibrated-opto')
SUMMARY=Path(r'\\172.17.49.6\data\Chip\Meta\summary\statisticsL-full43.mat')
DATA=Path(r'\\172.17.49.6\data\Chip\Chip20240126')

def read_csv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def validate_calibration_rows(rows):
    if len(rows)!=11 or any(q['RunID']!='20240126R2' or int(q['OptoActive'])!=0 or int(q['Eligible'])!=1 for q in rows):
        raise ValueError('Calibration provenance/leakage failure')
    assert [int(q['SavedConditionIndex']) for q in rows]==list(range(1,12))

def calibration_audit():
    rows=read_csv(CAL/'januaryBaselineCalibration.csv');validate_calibration_rows(rows)
    with Archive(CAL/'januaryCalibratedOpto.mat',HDF) as f:
        a=float(f.get('/result/Calibration/Intercept').item());b=float(f.get('/result/Calibration/Slope').item())
    x=np.array([float(q['ModelRaw']) for q in rows]);y=np.array([float(q['Empirical']) for q in rows])
    coef=np.linalg.lstsq(np.column_stack([np.ones(11),x]),y,rcond=None)[0]
    assert np.max(abs(coef-[a,b]))<1e-14,'Reconstruct historical OLS only; never change calibration'
    assert abs(a-.00021244563475114026)<1e-15 and abs(b-.028151331512432903)<1e-14
    audit=dict(Intercept=a,Slope=b,CalibrationRun='20240126R2',OptoObservationsUsed=0,Conditions=11,
        ConditionsDefinition='c1 blank; c2-6 V0 and c7-11 V90 at0/6/9/11/40;12 trials each;unweighted;C0 labels kept separate historically',
        Method='Existing frozen affine OLS; reconstructed only for exact historical verification',
        Units='a:dF/F;b:dF/F per raw model signed unit;P_data=a+b*P_model',
        Observable='Uniform modeled spatial/SF mean preferred90-preferred0 post-normalization;fComplex0.7;equal four-simple-phase mass;before decoder',
        NetCalibration=False,R3OptoHeldOut=True,R4OptoHeldOut=True,
        UpstreamTrainingCaveat='Frozen upstream donor was fitted to established behavioral data including January blocks;neural opto observations held out,not all modalities',
        HistoricalReconstructionError=float(np.max(abs(coef-[a,b]))),SourceSHA256={str(p):hash_file(p) for p in [CAL/'januaryCalibratedOpto.mat',CAL/'januaryBaselineCalibration.csv',REPO/'models/unifiedV1/neural/runJanuaryCalibratedOpto.m',REPO/'models/unifiedV1/neural/calibrateJanuaryObservation.m']})
    json_write(OUT/'calibrationProvenance.json',audit);write_csv(OUT/'calibrationInputAudit.csv',rows)
    return a,b,rows,read_csv(CAL/'januaryBaselineLOCO.csv')

def metadata_value(k,a):
    if k=='baselineTS' and a.dtype.kind in 'iu' and np.all((a>=32)&(a<127)):return chars(a)
    return float(a.item()) if a.size==1 else a.ravel().tolist()

def inventory():
    candidates=[]
    with Archive(SUMMARY,HDF) as f:
        for q in read_csv(ROOT/'l-chamber-behavior-targets/lBehaviorScopeInventory.csv'):
            d,run=q['Session'].split('R');row={k:q[k] for k in ['SummaryBlock','Entry','Session','FixedPowerBand','FullLUsable']}
            if d.startswith('202309'):
                row.update(NeuralProductExists='not inspected',Eligible=False,Reason='September excluded by current authorization');candidates.append(row);continue
            e=int(q['Entry'])-1
            for k in ['greenImgID','referenceBlockNo','alignmentBlockNo','baselineTS']:
                a=f.reference('/datastruct/'+k,e);row[k]=metadata_value(k,a)
            root=Path(r'\\172.17.49.6\data\Chip')/('Chip'+d)/('run'+run)
            row['TSPath']=str(root/('M28D'+q['Session']+'TS.mat'));row['NativePath']=str(root/('M28D'+q['Session']+'StabIntgS004E010.mat'))
            row['TSExists']=Path(row['TSPath']).exists();row['NeuralProductExists']=Path(row['NativePath']).exists()
            same=d=='20240126' and row['greenImgID']==3 and row['referenceBlockNo']==111 and row['alignmentBlockNo']==97 and row['baselineTS']=='2'
            row['Eligible']=bool(same and row['TSExists'] and row['NeuralProductExists'] and q['FullLUsable']=='True')
            row['Reason']='Same validated January coordinate chain;trial/window/bitmap gate required' if row['Eligible'] else ('No native neural product' if not row['NeuralProductExists'] else 'Neural product exists;distinct reference/session coordinate chain not validated here;not pooled')
            candidates.append(row)
    write_csv(OUT/'neuralRunInventory.csv',candidates)
    return candidates

def r11_empirical():
    meta_path=OUT/'r11Provenance.json';cache_path=OUT/'r11TrialObservables.mat'
    ts_path=DATA/'run11/M28D20240126R11TS.mat';native_path=DATA/'run11/M28D20240126R11StabIntgS004E010.mat'
    if meta_path.exists() and cache_path.exists():
        p=load_v5(cache_path);meta=json.loads(meta_path.read_text());assert meta['Sources'][str(ts_path)]==hash_file(ts_path) and meta['Sources'][str(native_path)]==hash_file(native_path);return p,meta
    ts=load_v5(ts_path,{'TS'})['TS'];rec=condition_records(ts,11);verify_c0(ts['Header']['Conditions'],rec)
    r2=load_v5(DATA/'run2/M28D20240126R2TS.mat',{'TS'})['TS']
    links=[(3,2,0,0,0),(4,2,0,0,90),(11,6,0,40,0),(12,6,0,40,90),(13,7,90,0,0),(14,7,90,0,90),(21,11,90,40,0),(22,11,90,40,90)]
    check_links(r2['Header']['Conditions'],ts['Header']['Conditions'],[dict(R4Condition=a,R2Condition=b,VisualOrientation=v,Contrast=c,Target='T%d'%t,PointID=i+1) for i,(a,b,v,c,t) in enumerate(links)])
    with Archive(SUMMARY,HDF) as f:
        for level in (1,64,74):
            assert np.array_equal(f.reference('/imagingData/gaussfit/area',34*200+level-1),f.reference('/imagingData/gaussfit/area',36*200+level-1))
        for group,k in [('imagingData','mask'),('bitmapData','columnarbitmap'),('bitmapData','columnarbitmapCoreg'),('bitmapData','gaussianContourLevel'),('bitmapData','orts')]:
            a=f.get('/'+group+'/'+k);assert np.array_equal(a[...,34],a[...,36]),'R11 spatial support not equivalent'
    c=ts['Header']['Conditions'];settings=[]
    for t in (0,90):
        idx=[q['Condition']-1 for q in rec if q['Opto']==t];z={'OptoOrientation':t}
        for k in ['ProjImgGain','ProjTTLPulseOn','ProjTTLPulseOff','ProjTTLnPulses','ProjTTLDelay']:
            a=np.asarray(c[k])[:,idx];assert np.all(a==a[:,[0]]);z[k]=a[:,0].tolist()
        bmp=DATA/'run11'/('O00000HE0016G075S00100C74.bmp' if t==0 else 'O09000HE0016G080S00100C64.bmp')
        assert hash_file(bmp)==hash_file(DATA/'run3'/bmp.name);z['BitmapSHA256']=hash_file(bmp);settings.append(z)
    p3=load_v5(R3/'r3PooledC0.mat');support=p3['SupportMasks'].astype(bool)
    old=json.loads((POOLED/'januaryPooledProvenance.json').read_text());native_meta=json.loads(Path(old['SourcePaths']['NativeManifest']).read_text())
    with NativeMat(native_meta['SourcePaths']['Linkage'],HDF) as f:
        W=f.get('/result/R4Observation/SessionReferenceMap');mask=f.get('/result/R4Observation/SessionMask').astype(bool)
    print('Read R11 native trial maps once',flush=True)
    raw=load_v5(native_path,{'DataTrial','iFramesIntg','iFramesNmlTrial','iFramesAnch'});check_window(raw)
    slices,original=trial_lists(ts,raw['DataTrial'].shape[2]);endpoint_conditions=[3,13,4,14,11,12,21,22]
    vals=means_from_native(raw['DataTrial'],{c:slices[c] for c in endpoint_conditions},support)
    per={};ids={}
    for c in endpoint_conditions:
        m=raw['DataTrial'][:,:,slices[c]-1].astype(float);proj=(m[mask,:]*W[mask,None]).sum(axis=0)/abs(W[mask]).sum()
        per[c]=np.column_stack([vals[c].reshape(-1,30),proj]);ids[c]=np.column_stack([np.full(len(slices[c]),c),slices[c],original[c]])
    shape=list(raw['DataTrial'].shape);del raw;gc.collect()
    defs=[('R4C0T0',[3,13]),('R4C0T90',[4,14]),('R4C40V0T0',[11]),('R4C40V0T90',[12]),('R4C40V90T0',[21]),('R4C40V90T90',[22])]
    groups={k:p3[k+'TrialObservables'] for k in ['R2C0','R2C40V0','R2C40V90']}
    groups.update({k:np.concatenate([per[c] for c in cc]) for k,cc in defs})
    plan={k:p3[k+'ResamplingPositions'].astype(int)-1 for k in groups if k.startswith('R2')}
    plan.update(resampling_plan({k:v for k,v in groups.items() if k.startswith('R4')},seed=4172605,count=5000))
    point=observables({k:v.mean(axis=0) for k,v in groups.items()});draw=observables({k:sample_means(v,plan[k]) for k,v in groups.items()})
    p={**point,**{k+'Draws':v for k,v in draw.items()}}
    for k,v in groups.items():
        name=k.replace('R4','R11');p[name+'TrialObservables']=v;p[name+'ResamplingPositions']=plan[k]+1
    for k,cc in defs:p[k.replace('R4','R11')+'TrialIdentity']=np.concatenate([ids[c] for c in cc])
    meta=dict(Run='20240126R11',Cluster=1,DeliveredPower_mW=.036032303022975,DutyCycle=.04,DataTrialShape=shape,
        PooledCounts=[len(groups['R2C0']),len(groups['R4C0T0']),len(groups['R4C0T90'])],EndpointCounts={str(c):len(per[c]) for c in per},
        Window='frames4:10;anchor1:3',SameSavedMasksCoregColumns=True,SameBitmapHashes=True,FixedDeliveredSettings=settings,
        Seed=4172605,Replicates=5000,SharedBaselineSeed=4172603,OriginalTSTrialListsPreserved=True,EligibleForFrozenProjection=True,
        Sources={str(z):hash_file(z) for z in [ts_path,native_path]},
        Caveat='Same-day Cluster1 sensitivity,not another Cluster2 replicate;generic existingCluster1 gain shared withR4;no dose interpolation')
    write_native_mat(cache_path,p);json_write(meta_path,meta);return p,meta

def build_models():
    b=load_v5(ROOT/'architecture-feasibility/januaryFeasibilityBasis.mat',{'basis'})['basis']
    frozen=load_v5(ROOT/'frozen-upstream-pooled-c0/januaryFrozenUpstream.mat',{'result'})['result'];q=frozen['FrozenFullParameters'].ravel()
    with NativeMat(ROOT/'mechanism-localization/januaryMechanismClassPhase.mat',HDF) as f:classes=f.get('/result/VisualNumeratorC40')
    pc=[normalize(z[:,:,:,:,0]) for z in classes];ps=[normalize(z[:,:,:,:,1:].mean(axis=4)) for z in classes]
    error=max(float(np.max(abs(.7*pc[v]+.3*ps[v]-b['V'][v]))) for v in (0,1));assert error<1e-12
    models=[]
    for i,label in enumerate(['Reference','Opto-gain fit','Normalization fit','Joint fit']):
        z=frozen['Models'][i]['Parameters'];models.append(dict(Name=label,State='N'+str(i),Cluster=1,visualGain=float(z['visualGain'].item()),g=float(z['gOpto'].item()),eta=float(z['etaNorm'].item()),R4NeuralUsedForParameters=i>0))
    models.append(dict(Name='Reference',State='N0',Cluster=2,visualGain=q[1],g=q[7],eta=q[9],R4NeuralUsedForParameters=False))
    for m in models:
        ratio=m['visualGain']/q[0];m['X']=[.7*z[:,:,:,:,0]*ratio**2+.3*z[:,:,:,:,1:].mean(axis=4)*ratio for z in classes]
        m['V']=[.7*pc[v]*ratio**2+.3*ps[v]*ratio for v in (0,1)]
    return models,b,classes,pc,ps,q,error

def predict(m,b):
    low=[];high=[];baselines=[]
    for t in (0,1):low.append(m['g']*b['D'][t]/(m['g']*m['eta']*b['Q'][t]+float(b['G'].item())))
    for v,t in [(0,0),(0,1),(1,0),(1,1)]:
        denom=m['V'][v]+m['g']*m['eta']*b['Q'][t]+float(b['G'].item());baseline=m['X'][v]/(m['V'][v]+float(b['G'].item()))
        high.append((m['X'][v]+m['g']*b['D'][t])/denom-baseline);baselines.append(baseline)
    def collapse(z):return np.array([z.mean(),z[:,:,:,0].mean(),z[:,:,:,6].mean(),(z[:,:,:,6]-z[:,:,:,0]).mean()])
    lo=np.array([collapse(z) for z in low]);hi=np.array([collapse(z) for z in high]);mod=hi-lo[[0,1,0,1]]
    return lo,hi,mod

def joint_envelope(point,draws,pred):
    point=np.asarray(point).ravel();draws=np.asarray(draws);pred=np.asarray(pred).ravel()
    se=draws.std(axis=0,ddof=1);valid=se>0;center=draws-draws.mean(axis=0)
    bootstrap=np.max(abs(center[:,valid]/se[valid]),axis=1);critical=float(np.percentile(bootstrap,95))
    observed=float(np.max(abs((point-pred)[valid]/se[valid])))
    return dict(Endpoints=len(point),MaxStudentizedResidual=observed,Simultaneous95Critical=critical,OutsideSimultaneous95Envelope=observed>critical,
        CenteredBootstrapTailFraction=float((np.count_nonzero(bootstrap>=observed)+1)/(len(bootstrap)+1)),
        Meaning='Fixed-calibration bootstrap consistency diagnostic across unique endpoints;not model selection;calibration uncertainty excluded')

def compare(run,p,m,b,slope,loco):
    lo,hi,mod=predict(m,b);rows=[];sr=np.r_[lo[:,3],hi[:,3]]
    y=np.r_[np.asarray(p['SignedPooledC0Effect']).ravel(),np.asarray(p['SignedC40Effect']).ravel()]
    yd=np.column_stack([p['SignedPooledC0EffectDraws'],p['SignedC40EffectDraws']]);signs=np.array([-1,1,-1,1,-1,1])
    for i in range(6):
        c=0 if i<2 else 40;v=None if i<2 else PAIRS[i-2][0];t=90*(i%2)
        for aligned,label in [(True,'opto-aligned'),(False,'visual-referenced')]:
            if v is None and not aligned:continue
            sign=(-1 if t==0 else 1) if aligned else (-1 if v==0 else 1)
            point=y[i]*sign;draws=yd[:,i]*sign;raw=sr[i]*sign;cal=raw*slope;l,h=np.percentile(draws,[2.5,97.5])
            rows.append(dict(Run=run,Model=m['Name'],ModelState=m['State'],ModelPowerCluster=m['Cluster'],Primary=m['Name']=='Reference' and m['Cluster']==(2 if run==3 else 1),
                Condition=f'C0/O{t}' if c==0 else f'V{v}/O{t}',Contrast=c,VisualOrientation='undefined' if v is None else v,OptoOrientation=t,
                Congruency='undefined at C0' if v is None else ('congruent' if v==t else 'incongruent'),Observable=label,
                Empirical=point,CI95Low=l,CI95High=h,ModelRaw=raw,CalibratedFrozenPrediction=cal,ResidualEmpiricalMinusPrediction=point-cal,
                PredictionInsideCI=bool(l<=cal<=h),PointSignAgreement=bool(np.sign(point)==np.sign(cal)),
                LOCOPredictionMin=min(float(z['Slope'])*raw for z in loco),LOCOPredictionMax=max(float(z['Slope'])*raw for z in loco),
                R3NeuralUsedForFit=False,R4NeuralUsedForParameters=m['R4NeuralUsedForParameters']))
    modulation=[]
    for i,(v,t) in enumerate(PAIRS):
        sign=-1 if t==0 else 1;y0=float(np.asarray(p['TargetAlignedSignedContrastModulation']).ravel()[i]);draw=p['TargetAlignedSignedContrastModulationDraws'][:,i];cal=mod[i,3]*sign*slope;l,h=np.percentile(draw,[2.5,97.5])
        modulation.append(dict(Run=run,Model=m['Name'],ModelState=m['State'],ModelPowerCluster=m['Cluster'],Primary=m['Name']=='Reference' and m['Cluster']==(2 if run==3 else 1),Condition=f'V{v}/O{t}',Congruency='congruent' if v==t else 'incongruent',
            **pack_stats(y0,draw,'Signed'),SignedModelRaw=mod[i,3]*sign,SignedCalibratedPrediction=cal,SignedResidualEmpiricalMinusPrediction=y0-cal,SignedPredictionInsideCI=bool(l<=cal<=h),SignedSignAgreement=bool(np.sign(y0)==np.sign(cal)),
            SignedVisualReferencedEmpirical=y0*(-1 if v!=t else 1),SignedVisualReferencedPrediction=cal*(-1 if v!=t else 1),
            **pack_stats(float(p['ContrastModulation'][i,0,0]),p['ContrastModulationDraws'][:,i,0,0],'Net'),NetModelRaw=mod[i,0],
            NetC0ModelRaw=lo[t//90,0],NetC40ModelRaw=hi[i,0],NetNormalizedModulationModel=mod[i,0]/lo[t//90,0],
            NetNormalizedModulationEmpirical=float(p['ContrastModulation'][i,0,0]/p['PooledC0Effect'][t//90,0,0]),
            NetSignAgreement=bool(np.sign(mod[i,0])==np.sign(p['ContrastModulation'][i,0,0])),
            **pack_stats(float(p['ContrastModulation'][i,0,1+v//90]),p['ContrastModulationDraws'][:,i,0,1+v//90],'Iso'),
            **pack_stats(float(p['ContrastModulation'][i,0,2-v//90]),p['ContrastModulationDraws'][:,i,0,2-v//90],'Ortho'),
            ModelIsoPreferredChannelModulationRaw=mod[i,1+v//90],ModelOrthoPreferredChannelModulationRaw=mod[i,2-v//90],
            ComponentCalibration='none;model preferred feature channels are analogues,not empirical binary column ROIs'))
    pred=sr*slope;score=joint_envelope(y,yd,pred)
    score.update(Run=run,Model=m['Name'],ModelState=m['State'],ModelPowerCluster=m['Cluster'],SignedRMSE=float(np.sqrt(np.mean((y-pred)**2))),
        PointwiseInsideCI6=sum(q['PredictionInsideCI'] for q in rows if q['Observable']=='opto-aligned'),ModulationInsideCI4=sum(q['SignedPredictionInsideCI'] for q in modulation))
    return rows,modulation,score

def run():
    OUT.mkdir(parents=True,exist_ok=True);a,slope,calrows,loco=calibration_audit();inv=inventory()
    p3=load_v5(R3/'r3PooledC0.mat');p4=load_v5(POOLED/'januaryPooledC0.mat');p11,meta=r11_empirical()
    meta['SameSavedGaussianAreas1_64_74']=True;json_write(OUT/'r11Provenance.json',meta)
    for c,key in [(6,'R2C40V0'),(11,'R2C40V90')]:
        assert abs(p3[key+'TrialObservables'][:,-1].mean()-float(calrows[c-1]['Empirical']))<1e-12
    assert abs(p3['R2C0TrialObservables'][:,-1].mean()-(float(calrows[1]['Empirical'])+float(calrows[6]['Empirical']))/2)<1e-12
    models,b,classes,pc,ps,q,error=build_models();transport=[];mods=[];scores=[];baseline=[]
    for run,p in [(3,p3),(4,p4),(11,p11)]:
        for m in models:
            if m['Cluster']!=(2 if run==3 else 1):continue
            rr,mm,ss=compare(run,p,m,b,slope,loco);transport+=rr;mods+=mm;scores.append(ss)
    for cluster in (1,2):
        gain=q[cluster-1]
        for z in calrows:
            v=int(z['GaborOrt'])//90;contrast=float(z['StimCon']);ratio=gain/q[0]*contrast/40
            X=.7*classes[v][:,:,:,:,0]*ratio**2+.3*classes[v][:,:,:,:,1:].mean(axis=4)*ratio
            V=.7*pc[v]*ratio**2+.3*ps[v]*ratio;pop=X/(V+float(b['G'].item()));raw=float((pop[:,:,:,6]-pop[:,:,:,0]).mean())
            if cluster==1:assert abs(raw-float(z['ModelRaw']))<1e-12
            baseline.append(dict(ModelPowerCluster=cluster,SavedConditionIndex=z['SavedConditionIndex'],VisualOrientation=z['GaborOrt'],Contrast=z['StimCon'],Empirical=float(z['Empirical']),ModelRaw=raw,CalibratedFrozenPrediction=a+slope*raw,ResidualEmpiricalMinusPrediction=float(z['Empirical'])-a-slope*raw,VisualGain=gain,UsedForNewFit=False))
    combined=[]
    for run,p in [(3,p3),(4,p4),(11,p11)]:
        m=next(z for z in models if z['Name']=='Reference' and z['Cluster']==(2 if run==3 else 1));lo,hi,mod=predict(m,b)
        signed=mod[:,3]*np.array([-1,1,-1,1])*slope
        combined.append(dict(Run=run,Model='Reference',ModelPowerCluster=m['Cluster'],
            **pack_stats(float(p['ContrastModulation'][:,0,0].mean()),p['ContrastModulationDraws'][:,:,0,0].mean(axis=1),'Net'),NetModelRaw=float(mod[:,0].mean()),
            **pack_stats(float(p['TargetAlignedSignedContrastModulation'].mean()),p['TargetAlignedSignedContrastModulationDraws'].mean(axis=1),'Signed'),SignedCalibratedPrediction=float(signed.mean()),
            SignedResidualEmpiricalMinusPrediction=float(p['TargetAlignedSignedContrastModulation'].mean()-signed.mean())))
    write_csv(OUT/'neuralHeldOutTransport.csv',transport);write_csv(OUT/'neuralHeldOutModulation.csv',mods);write_csv(OUT/'neuralHeldOutCombined.csv',combined)
    write_csv(OUT/'baselineFrozenTransport.csv',baseline);json_write(OUT/'heldOutConsistency.json',dict(Scores=scores,NormalizationReproductionError=error,CalibrationFixed=True,NewFit=False))
    differences=[]
    for ra,pa,rb,pb in [(3,p3,4,p4),(11,p11,4,p4),(3,p3,11,p11)]:
        for metric,key in [('Net','ContrastModulation'),('Signed','TargetAlignedSignedContrastModulation')]:
            aa=pa[key][:,0,0] if metric=='Net' else pa[key].ravel();bb=pb[key][:,0,0] if metric=='Net' else pb[key].ravel()
            da=pa[key+'Draws'][:,:,0,0] if metric=='Net' else pa[key+'Draws'];db=pb[key+'Draws'][:,:,0,0] if metric=='Net' else pb[key+'Draws']
            differences.append(dict(RunA=ra,RunB=rb,Observable=metric,**pack_stats(float((aa-bb).mean()),(da-db).mean(axis=1),'CombinedDifference'),SharedBaselineDraws=True,Interpretation='Run+power contrast;not independent randomized dose effect'))
    write_csv(OUT/'multiRunModulationDifferences.csv',differences)
    print(json.dumps(scores,indent=2),flush=True);print('combined',json.dumps(combined,indent=2),flush=True)
    print('baselineRMSE',{c:float(np.sqrt(np.mean([z['ResidualEmpiricalMinusPrediction']**2 for z in baseline if z['ModelPowerCluster']==c]))) for c in (1,2)},flush=True)
if __name__=='__main__':run()