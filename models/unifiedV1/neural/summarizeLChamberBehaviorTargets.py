"""Export established full L-chamber targets and saved fits, stratified by power.
Historical nominal-count convention is explicit; no behavioral fitting is run.
"""
import os,json,shutil
from pathlib import Path
import numpy as np
from januarySavedArchive import Archive,chars,scalar
from januaryNeuralBehavioralBridge import REPO,HDF,write_csv,json_write
from januaryNativeOptoDecomposition import hash_file
SOURCE=Path(r"\\172.17.49.6\data\Chip\Meta\summary\statisticsL-final43.mat")
OUT=REPO/'outputs/unifiedV1Phase/l-chamber-behavior-targets'
NAMES=('baseline','con','incon')

def matlab_round_positive(x):
    x=np.asarray(x)
    if np.any(x<0):raise ValueError('Require nonnegative round operands')
    return np.floor(x+.5)

def aggregate_native(x,y,rows):
    result={}
    for cond in range(3):
        store={}
        for row in rows:
            xx=np.asarray(x[cond,:,row]);yy=np.asarray(y[cond,:,row]);use=np.isfinite(xx)&np.isfinite(yy);xx=abs(xx[use]);yy=yy[use]
            n=np.where(xx<=np.sqrt(np.finfo(float).eps)*max(1,float(xx.max())),40,20)
            k=np.clip(matlab_round_positive(yy*n/100),0,n)
            bins=5*matlab_round_positive(xx/5)
            for b,kk,nn in zip(bins,k,n):
                a=store.setdefault(float(b),[0.,0.,set()]);a[0]+=kk;a[1]+=nn;a[2].add(int(row))
        result[NAMES[cond]]=store
    return result

def established_weighted_mean(x,y):
    use=np.isfinite(x)&np.isfinite(y);xx=np.asarray(x)[use];yy=np.asarray(y)[use]
    w=np.where(abs(xx)==0,40.,20.)
    return float(np.sum(w*yy)/np.sum(w))

def merge_archived_choice_curves(xraw,yraw):
    """Existing fitPsyMLE2/processConditionsBlocks arithmetic, with no fitting."""
    x=np.full((3,12,xraw.shape[2]),np.nan);y=x.copy()
    for b in range(xraw.shape[2]):
        parts=[]
        for k in range(3):
            use=np.isfinite(xraw[k,:,b])&np.isfinite(yraw[k,:,b]);xx=xraw[k,use,b];yy=yraw[k,use,b]
            if len(xx)%2 or not len(xx):raise ValueError('Invalid archived nominal visual halves')
            ix=np.argsort(xx,kind='stable');xx=xx[ix];yy=yy[ix];h=len(xx)//2
            yy[:h]=100-yy[:h];parts.append((xx,yy,h))
        bx,by,h=parts[0];xx=(-bx[:h][::-1]+bx[h:])/2;yy=(by[:h][::-1]+by[h:])/2;x[0,:h,b]=xx;y[0,:h,b]=yy
        ox,oy,h=parts[1];vx,vy,hv=parts[2]
        if h!=hv:raise ValueError('Pattern condition counts differ')
        x[1,:h,b]=(-ox[:h][::-1]+vx[h:])/2;y[1,:h,b]=(oy[:h][::-1]+vy[h:])/2
        x[2,:h,b]=(ox[h:]-vx[:h][::-1])/2;y[2,:h,b]=(oy[h:]+vy[:h][::-1])/2
    return x,y

def run():
    OUT.mkdir(parents=True,exist_ok=True)
    local=Path(os.environ['TEMP'])/'codex-r3-statisticsL-final43.mat'
    if not local.exists() or hash_file(local)!=hash_file(SOURCE):shutil.copyfile(SOURCE,local)
    curves=[];effects=[];fits=[];blocks=[];inventory=[];raw=[];means=[];power_rows=[];validation=[]
    base='/mdlStruct/LweibullfreeAllC1';prefix='/mdlStruct/LweibullfreeAllPowerClusterAggregate'
    with Archive(local,HDF) as f:
        ids=f.get('/analysisBlockID').ravel().astype(int);selected=f.get(base+'/clusterBlocksIdx').ravel().astype(int)
        labels=f.get(prefix+'Labels').ravel().astype(int);exp=f.get(prefix+'ExperimentalMask').ravel().astype(bool);ctrl=f.get(prefix+'ControlMask').ravel().astype(bool)
        assert np.all(exp) and not np.any(ctrl)
        assigned=f.get(base+'/powerClusterByBlock').ravel();assert np.array_equal(assigned[selected-1],labels)
        x=f.get(base+'/xBlock');y=f.get(base+'/yBlock');assert x.shape==y.shape and x.shape[-1]==len(selected)
        delta={k:f.get(base+'/'+k).ravel() for k in ('deltaBiasMerged','deltaMaskMerged','deltaBiasHorizontal','deltaBiasVertical','deltaMaskHorizontal','deltaMaskVertical')}
        ncols=f.get('/bitmapData/nColumns').mean(axis=0).ravel();p=f.get('/bitmapData/projectorPowerDensity_mWmm2');area=f.get('/bitmapData/areaPixelsONWithinROI');dc=f.get('/bitmapData/temporalDutyCycle')
        powers=np.mean(np.squeeze(p)*area*np.squeeze(dc),axis=0).ravel()
        for b,entry in enumerate(ids,1):
            chamber=chars(f.ref('/datastruct/chamber',entry-1));date=chars(f.ref('/datastruct/date',entry-1));runlabel=chars(f.ref('/datastruct/run',entry-1))
            inventory.append(dict(SummaryBlock=b,Entry=entry,Session=date+'R'+runlabel,Chamber=chamber,MeanColumns=float(ncols[b-1]),DeliveredPower_mW=float(powers[b-1]),IncludedEstablishedTarget=b in selected,
                ScopeReason='Saved LweibullfreeAllC1 model-row selection; validated power label' if b in selected else 'Outside saved finalized L model rows; existing 16-24-column restriction and upstream cluster exclusions retained; not silently reassigned'))
        for row,b in enumerate(selected):
            a=inventory[b-1];assert a['Chamber']=='L'
            blocks.append(dict(**a,PowerCluster=int(labels[row]),ModelRow=row+1,**{k:float(v[row]) for k,v in delta.items()}))
        for cluster in (1,2,3,'All-L'):
            rows=np.flatnonzero(labels==cluster) if cluster!='All-L' else np.arange(len(selected))
            agg=aggregate_native(x,y,rows)
            for view in ('merged','horizontal','vertical'):
                saved=None
                if cluster!='All-L':
                    ix=cluster-1;path=f.ref_path(prefix+'Fit/'+view,ix)
                    assert scalar(f.ref(prefix+'Fit/clusterID',ix))==cluster
                    assert chars(f.ref(prefix+'Fit/columnTargetGroup',ix))=='experimental'
                    assert np.array_equal(f.ref(prefix+'Fit/sourceBlockIndices',ix).ravel().astype(int),selected[rows])
                    saved={}
                    for name in NAMES:
                        saved[name]={k:f.get(path+'/'+name+'/'+k).ravel() for k in ('x','successes','nTrials','pctCorrect','sessionMean','sessionSEM','nSessions')}
                        if view=='merged':
                            for i,xx in enumerate(saved[name]['x']):
                                kk,nn,ss=agg[name][float(xx)];assert kk==saved[name]['successes'][i] and nn==saved[name]['nTrials'][i]
                                validation.append(abs(100*kk/nn-saved[name]['pctCorrect'][i]))
                        q=f.get(path+'/fit/'+name+'/params').ravel()
                        fits.append(dict(PowerCluster=cluster,View=view,Condition=name,A=float(q[0]),B=float(q[1]),Alpha=float(q[2]),Beta=float(q[3]),
                            StoredModel='Weibull accuracy [A B alpha beta]; alpha is threshold, not signed-choice midpoint',SignedChoiceMidpoint=float('nan'),MidpointStatus='No signed-choice fit in canonical finalized archive; no new fit',
                            FitSuccess=scalar(f.get(path+'/fit/success')),ExitFlag=scalar(f.get(path+'/fit/exitFlag'))))
                    pm=f.ref_path(prefix+'Fit/stimulationStats',ix)
                    power_rows.append(dict(PowerCluster=cluster,Blocks=len(rows),PowerMin_mW=scalar(f.get(pm+'/totalPower/min')),PowerMedian_mW=scalar(f.get(pm+'/totalPower/median')),PowerMax_mW=scalar(f.get(pm+'/totalPower/max'))))
                elif view!='merged':continue
                for name in NAMES:
                    if saved:
                        vv=saved[name];items=[(float(xx),float(kk),float(nn),int(ns),float(sm),float(se)) for xx,kk,nn,ns,sm,se in zip(vv['x'],vv['successes'],vv['nTrials'],vv['nSessions'],vv['sessionMean'],vv['sessionSEM'])]
                    else:items=[(xx,kk,nn,len(ss),float('nan'),float('nan')) for xx,(kk,nn,ss) in sorted(agg[name].items())]
                    for xx,kk,nn,ns,sm,se in items:
                        curves.append(dict(PowerCluster=cluster,View=view,Condition=name,ContrastBinPercent=xx,ObservedPercentCorrect=100*kk/nn,NominalSuccesses=kk,NominalTrials=nn,BlocksInBin=ns,AcrossBlockMeanPC=sm,AcrossBlockSEMPC=se,CountProvenance='Existing historical nominal20;40 at C0; MATLAB positive round; no recovered raw trial totals'))
                lookup={(r['Condition'],r['ContrastBinPercent']):r['ObservedPercentCorrect'] for r in curves if r['PowerCluster']==cluster and r['View']==view}
                bins=sorted({c for name,c in lookup if ('con',c) in lookup and ('incon',c) in lookup})
                for xx in bins:
                    con=lookup['con',xx];inc=lookup['incon',xx];bl=lookup.get(('baseline',xx),float('nan'))
                    effects.append(dict(PowerCluster=cluster,View=view,ContrastBinPercent=xx,C0PhysicalAxisNote='Folded historical aggregate at C0; no physical visual congruency' if xx==0 else '',
                        BaselinePC=bl,CongruentPC=con,IncongruentPC=inc,BiasingPP=con-inc,CongruentEffectPP=con-bl,IncongruentEffectPP=inc-bl,
                        MaskingBaselineMinusOptoPP=bl-(con+inc)/2,PhaseV1MaskingOptoMinusBaselinePP=(con+inc)/2-bl,
                        Match='Same established5% bin; not necessarily identical physical contrasts; no interpolation'))
            means.append(dict(PowerCluster=cluster,Blocks=len(rows),MeanBlockBiasingPP=float(delta['deltaBiasMerged'][rows].mean()),SDBlockBiasingPP=float(delta['deltaBiasMerged'][rows].std(ddof=1)),
                MinBlockBiasingPP=float(delta['deltaBiasMerged'][rows].min()),MaxBlockBiasingPP=float(delta['deltaBiasMerged'][rows].max()),
                MeanStoredBlockMaskingPP=float(delta['deltaMaskMerged'][rows].mean()),SDBlockMaskingPP=float(delta['deltaMaskMerged'][rows].std(ddof=1)),
                MeanO0BiasingPP=float(delta['deltaBiasHorizontal'][rows].mean()),MeanO90BiasingPP=float(delta['deltaBiasVertical'][rows].mean()),
                MeanO0MinusO90BiasingPP=float((delta['deltaBiasHorizontal'][rows]-delta['deltaBiasVertical'][rows]).mean())))
        # Full all-usable L descriptive benchmark includes every column count.
        # Keep the established20-column target as a separately labeled model-matched subset.
        rawx=f.get('/behavioralData/gaborContrasts');rawy=f.get('/behavioralData/percentageCorrect')
        fullx,fully=merge_archived_choice_curves(rawx,rawy)
        merge_error=0.
        for row,b in enumerate(selected):
            for k in range(3):
                olduse=np.isfinite(x[k,:,row])&np.isfinite(y[k,:,row]);newuse=np.isfinite(fullx[k,:,b-1])
                assert olduse.sum()==newuse.sum()
                merge_error=max(merge_error,float(np.max(abs(x[k,olduse,row]-fullx[k,newuse,b-1]))),float(np.max(abs(y[k,olduse,row]-fully[k,newuse,b-1]))))
        assert merge_error<1e-10
        boundaries=f.get(prefix+'Diagnostics/boundaries').ravel();alllabels=1+sum((powers>cut).astype(int) for cut in boundaries)
        assert np.array_equal(alllabels[selected-1],labels)
        usable=np.array([i for i,a in enumerate(inventory) if a['Session']!='20230811R4'])
        full_curves=[];full_effects=[];full_blocks=[];full_means=[]
        for i,a in enumerate(inventory):
            a['FullLUsable']=i in usable;a['FixedPowerBand']=int(alllabels[i]);a['ScopeReason']='Explicit existing psycluster exclusion20230811R4' if i not in usable else ('Included established16-24-column target' if a['IncludedEstablishedTarget'] else 'Usable full-L descriptive data outside established16-24-column target')
        for i in usable:
            pc={name:fully[k,np.isfinite(fully[k,:,i]),i] for k,name in enumerate(NAMES)}
            mu={name:established_weighted_mean(fullx[k,:,i],fully[k,:,i]) for k,name in enumerate(NAMES)}
            side=[]
            for k in (1,2):
                use=np.isfinite(rawx[k,:,i])&np.isfinite(rawy[k,:,i]);xx=rawx[k,use,i];yy=rawy[k,use,i];ix=np.argsort(xx,kind='stable');yy=yy[ix];hh=len(yy)//2
                side.append(float((100-yy[:hh]).mean()-yy[hh:].mean())*(1 if k==1 else -1))
            full_blocks.append(dict(SummaryBlock=i+1,Session=inventory[i]['Session'],PowerCluster=int(alllabels[i]),MeanColumns=float(ncols[i]),MeanBlockBiasingPP=mu['con']-mu['incon'],MeanO0BiasingPP=side[0],MeanO90BiasingPP=side[1],MeanO0MinusO90BiasingPP=side[0]-side[1],MeanBlockMaskingBaselineMinusOptoPP=mu['baseline']-(mu['con']+mu['incon'])/2))
        for cluster in (1,2,3,'All-L'):
            rr=usable[alllabels[usable]==cluster] if cluster!='All-L' else usable
            aa=aggregate_native(fullx,fully,rr)
            lookup={}
            for name,items in aa.items():
                for xx,(kk,nn,ss) in sorted(items.items()):
                    lookup[name,xx]=100*kk/nn
                    full_curves.append(dict(PowerCluster=cluster,View='merged',Condition=name,ContrastBinPercent=xx,ObservedPercentCorrect=100*kk/nn,NominalSuccesses=kk,NominalTrials=nn,BlocksInBin=len(ss),Scope='All42 usable L blocks; varying column counts; fixed saved power-band assignment'))
            for xx in sorted({xx for name,xx in lookup if ('con',xx) in lookup and ('incon',xx) in lookup}):
                cc=lookup['con',xx];ii=lookup['incon',xx];bb=lookup.get(('baseline',xx),float('nan'))
                full_effects.append(dict(PowerCluster=cluster,ContrastBinPercent=xx,BaselinePC=bb,CongruentPC=cc,IncongruentPC=ii,BiasingPP=cc-ii,MaskingBaselineMinusOptoPP=bb-(cc+ii)/2,CongruentEffectPP=cc-bb,IncongruentEffectPP=ii-bb))
            vals=np.array([b['MeanBlockBiasingPP'] for b in full_blocks if b['SummaryBlock']-1 in rr]);masks=np.array([b['MeanBlockMaskingBaselineMinusOptoPP'] for b in full_blocks if b['SummaryBlock']-1 in rr])
            full_means.append(dict(PowerCluster=cluster,Blocks=len(rr),MeanBlockBiasingPP=float(vals.mean()),SDBlockBiasingPP=float(vals.std(ddof=1)),MinBiasingPP=float(vals.min()),MaxBiasingPP=float(vals.max()),MeanBlockMaskingPP=float(masks.mean()),MinColumns=float(ncols[rr].min()),MaxColumns=float(ncols[rr].max())))
        weighted_error=max(abs(full_blocks[[a['SummaryBlock'] for a in full_blocks].index(int(b))]['MeanBlockBiasingPP']-delta['deltaBiasMerged'][row]) for row,b in enumerate(selected))
        assert weighted_error<1e-10
        for name,rr in [('lFullUsableCurves.csv',full_curves),('lFullUsableEffects.csv',full_effects),('lFullUsableBlocks.csv',full_blocks),('lFullUsableSummary.csv',full_means)]:write_csv(OUT/name,rr)
        for stem,label in [('Baseline','baseline'),('HorizontalOpto','O0'),('VerticalOpto','O90')]:
            xx=f.get(base+'/x'+stem+'PreMerge');yy=f.get(base+'/y'+stem+'PreMerge');tag=f.get(base+'/visualTag'+stem+'PreMerge')
            for row,b in enumerate(selected):
                for j in range(xx.shape[1]):
                    if not np.isfinite(xx[row,j]) or not np.isfinite(yy[row,j]):continue
                    v=int(tag[row,j]);pc=float(yy[row,j]);raw.append(dict(SummaryBlock=int(b),PowerCluster=int(labels[row]),Pattern=label,VisualOrientation=v,ContrastPercent=abs(float(xx[row,j])),PercentCorrect=pc,Choice90Percent=pc if v==90 else 100-pc))
    for name,rows in [('lBehaviorCurves.csv',curves),('lBehaviorEffects.csv',effects),('lBehaviorSavedFits.csv',fits),('lBehaviorBlocks.csv',blocks),('lBehaviorScopeInventory.csv',inventory),('lBehaviorNativeChoices.csv',raw),('lBehaviorClusterSummary.csv',means),('lBehaviorPowerBands.csv',power_rows)]:write_csv(OUT/name,rows)
    report=dict(Source=str(SOURCE),SHA256=hash_file(SOURCE),Scope='Full saved finalized LweibullfreeAllC1 established target, preserving its16-24-column selection and exclusions',SelectedBlocks=selected.tolist(),SelectedBlockCount=len(selected),FullUsableBlocks=len(usable),FullUsableClusters=full_means,FullMergeReproductionError=merge_error,EstablishedWeightedMeanReproductionError=weighted_error,SavedFixedPowerBoundaries=boundaries.tolist(),InventoryBlocks=len(inventory),InventoryChambers={k:sum(r['Chamber']==k for r in inventory) for k in set(r['Chamber'] for r in inventory)},
        HistoricalCountConvention='5% MATLAB-round bins; nominal20 per merged nonzero point,40 at zero; measured percentages first, these totals are not recovered raw trial counts',
        SavedAggregateCountReproduction=True,MaxPCReproductionError=max(validation),NoFit=True,PrimaryCluster=2,OverallScope='All42 usable L blocks descriptive benchmark; established20-column target subset20 blocks separately retained; fixed power bands preserved',
        SignedChoiceMidpoints='Unavailable in saved finalized archive; no new fit or substitution of Weibull threshold for midpoint',SelectionCaution='Power bands were established partly using behavioral effect; stratified comparisons are descriptive, not independent causal dose-response proof')
    json_write(OUT/'lBehaviorTargetProvenance.json',report);print(json.dumps(report,indent=2),flush=True);print(json.dumps(means,indent=2),flush=True)
    return report
if __name__=='__main__':run()
