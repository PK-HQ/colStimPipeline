"""Canonical January R2/R3 empirical bridge. Frozen supports; no fitting."""
import argparse,csv,gc,json,math
from pathlib import Path
import numpy as np
from januaryNeuralBehavioralBridge import (REPO,ROOT,POOLED,HDF,PAIRS,ROI_NAMES,NAN,write_csv,json_write,orient_sign,visual_components,wilson,choice_shift,condition_records,pool_behavior,pack_stats)
from januaryNativeOptoDecomposition import load_v5,NativeMat,trial_lists,integer_vector,hash_file,write_native_mat,sample_means
from januaryPooledC0 import observables,resampling_plan
from auditJanuaryR3Canonical import OUT,run as audit

def saved_group(run,visual,contrast,opto):
    if contrast not in (0,40):return None
    if run==2:return 'R2C0' if contrast==0 else f'R2C40V{visual}'
    return f'R3C0T{opto}' if contrast==0 else f'R3C40V{visual}T{opto}'

def prepare():
    r3,report=audit();old=json.loads((POOLED/'januaryPooledProvenance.json').read_text())
    paths={k:Path(v) for k,v in old['SourcePaths'].items() if not k.startswith('R4')}
    paths.update({k:Path(v) for k,v in report['SourcePaths'].items()})
    ts={r:load_v5(paths[f'R{r}TS'],{'TS'})['TS'] for r in (2,3)}
    records=sum([condition_records(ts[r],r) for r in (2,3)],[]);behavior=pool_behavior(records)
    r2cache=load_v5(ROOT/'neural-behavioral-bridge/januaryBridgeNativeTrialMeans.mat')
    cache={k:v for k,v in r2cache.items() if k.startswith('R2')};cache.update({k:v for k,v in r3.items() if k.startswith('R3')})
    projection_cache=OUT/'r2AllContrastProjections.mat'
    if projection_cache.exists():cache.update(load_v5(projection_cache))
    else:
        native=json.loads(paths['NativeManifest'].read_text())
        with NativeMat(native['SourcePaths']['Linkage'],HDF) as f:
            W=f.get('/result/Baseline/ReferenceMap');mask=f.get('/result/Baseline/ReferenceMask').astype(bool)
        print('Read R2 frozen all-contrast projections',flush=True)
        raw=load_v5(paths['R2DataTrial'],{'DataTrial'});slices,original=trial_lists(ts[2],raw['DataTrial'].shape[2]);proj={}
        for rec in [r for r in records if r['Run']==2]:
            c=rec['Condition'];m=raw['DataTrial'][:,:,slices[c]-1].astype(float)
            assert np.array_equal(cache[f'R2Condition{c}TrialIdentity'][:,1],slices[c])
            proj[f'R2Condition{c}Projection']=(m[mask,:]*W[mask,None]).sum(axis=0)/abs(W[mask]).sum()
        write_native_mat(projection_cache,proj);cache.update(proj);del raw;gc.collect()
    groups={};defs=[]
    for run,v,c,o in [(2,None,0,None),(2,0,40,None),(2,90,40,None),(3,None,0,0),(3,None,0,90),(3,0,40,0),(3,0,40,90),(3,90,40,0),(3,90,40,90)]:
        cs=behavior[(run,v,c,o)]['Conditions'];name=saved_group(run,v,c,o)
        groups[name]=np.concatenate([np.column_stack([cache[f'R{run}Condition{x}TrialMeans'].reshape(-1,30),cache[f'R{run}Condition{x}Projection'].ravel()]) for x in cs])
        defs.append(dict(Run=run,Conditions=cs,Name=name,Count=len(groups[name])))
    accepted=load_v5(POOLED/'januaryPooledC0.mat');plan={}
    for name in groups:
        if name.startswith('R2'):plan[name]=accepted[name+'ResamplingPositions'].astype(int)-1
    plan.update(resampling_plan({k:v for k,v in groups.items() if k.startswith('R3')},seed=4172604,count=5000))
    def evaluate(means):
        # Pure legacy observable arithmetic expects R4 keys. Alias only in memory;
        # every physical identity, source and new artifact remains R3.
        return observables({k.replace('R3','R4'):v for k,v in means.items()})
    point=evaluate({k:v.mean(axis=0) for k,v in groups.items()});draws=evaluate({k:sample_means(v,plan[k]) for k,v in groups.items()})
    p={**point,**{k+'Draws':v for k,v in draws.items()},'SupportMasks':r3['SupportMasks'],'Seed':np.array([[4172604]]),'Replicates':np.array([[5000]])}
    for k in ('SignedPooledC0Effect','SignedC40Effect','SignedContrastModulation','TargetAlignedSignedContrastModulation'):
        p[k]=p[k][:,None]
    for k,v in groups.items():p[k+'TrialObservables']=v;p[k+'ResamplingPositions']=plan[k]+1
    for g in defs:
        p[g['Name']+'TrialIdentity']=np.concatenate([cache[f"R{g['Run']}Condition{x}TrialIdentity"] for x in g['Conditions']])
    # Independent endpoint reproduction of prior baseline projections/trial observables.
    error=max(float(np.max(abs(p[k+'TrialObservables']-accepted[k+'TrialObservables']))) for k in ('R2C0','R2C40V0','R2C40V90'))
    assert error<1e-12
    write_native_mat(OUT/'r3PooledC0.mat',p);write_native_mat(OUT/'r3BridgeNativeTrialMeans.mat',cache)
    provenance=dict(Groups=defs,SourcePaths={k:str(v) for k,v in paths.items()},BaselineEndpointReproductionError=error,BaselineSeed=4172603,OptoSeed=4172604)
    json_write(OUT/'r3PooledProvenance.json',provenance)
    return cache,report,paths,ts,records,behavior,p,provenance

def run(output=OUT):
    out=Path(output);out.mkdir(parents=True,exist_ok=True)
    cache,report,paths,ts,records,behavior,p,provenance=prepare()
    delivered=report['DeliveredSettings'];source_summary=Path(json.loads(paths['NativeManifest'].read_text())['SourcePaths']['Summary'])
    summary_error=report['BehaviorSummaryError'];source_hashes=report['SourceSHA256'];extraction_error=provenance['BaselineEndpointReproductionError']
    group_points={g['Name']:p[g['Name']+'TrialObservables'].mean(axis=0) for g in provenance['Groups']}
    def native_state(key,roi=0,aperture=0):
        run,v,c,o=key;cs=behavior[key]['Conditions']
        vals=np.concatenate([cache[f'R{run}Condition{x}TrialMeans'] for x in cs])[:,roi,aperture,:3]
        return vals
    def raw_fields(key,prefix,visual):
        vals=native_state(key);m=vals.mean(axis=0);se=vals.std(axis=0,ddof=1)/math.sqrt(len(vals))
        iso,ortho,col=visual_components(m[1],m[2],visual)
        fields={prefix+'Net':float(m[0]),prefix+'Column0':float(m[1]),prefix+'Column90':float(m[2]),
                prefix+'Iso':float(iso),prefix+'Ortho':float(ortho),prefix+'IsoMinusOrtho':float(col),
                prefix+'NetTrialSE':float(se[0])}
        g=saved_group(*key)
        projection=float(np.concatenate([cache[f'R{key[0]}Condition{x}Projection'].ravel() for x in behavior[key]['Conditions']]).mean())
        fields[prefix+'Projection90Minus0']=projection
        fields[prefix+'SignedVisualReferenced']=projection*orient_sign(visual) if visual is not None else NAN
        return fields
    pattern_bias=[]
    pattern_lookup={}
    for key in behavior:
        run,v,c,o=key
        if run!=3 or o!=90:continue
        d=choice_shift(behavior[key],behavior[(3,v,c,0)],90)
        r=dict(ContrastPercent=c,VisualOrientation=NAN if v is None else v,
            PatternChoiceDifferencePP=d['BehaviorChoiceBiasTowardOptoPP'],
            CI95LowPP=d['BehaviorChoiceBiasCI95LowPP'],CI95HighPP=d['BehaviorChoiceBiasCI95HighPP'],
            O0N=behavior[(3,v,c,0)]['N'],O90N=behavior[key]['N'],
            Definition='P(choose90|O90)-P(choose90|O0); equals established congruent-minus-incongruent accuracy at positive contrast',
            CongruencyDefined=c>0)
        pattern_bias.append(r);pattern_lookup[(v,c)]=r
    summary=[];trials=[]
    for key,b in sorted(behavior.items(),key=lambda item:(item[0][2],item[0][0],-1 if item[0][1] is None else item[0][1],-1 if item[0][3] is None else item[0][3])):
        run,v,c,o=key; baseline_key=(2,v,c,None);have_baseline=baseline_key in behavior
        congruency='undefined at C0' if c==0 else ('baseline only' if run==2 else ('congruent' if v==o else 'incongruent'))
        label='Baseline' if run==2 else f'O{o}'
        r=dict(ContrastPercent=c,VisualOrientation=NAN if v is None else v,OptoOrientation=NAN if o is None else o,
            Condition=(f'C0/{label}' if v is None else f'V{v}/{label}'),Congruency=congruency,ROI='SNR',
            ProvenanceID='Chip20240126-R2-R3-block35-SNR',ProvenanceFile='januaryBridgeProvenance.json',
            TrialProvenanceFile='januaryBridgeTrialProvenance.csv',NativeGrid='512x512',NeuralUnits='dF/F',SignedUnits='Frozen empirical orientation-projection units',
            BaselineRun='20240126R2' if have_baseline else '',OptoRun='20240126R3' if run==3 else '',
            BaselineBlockCount=1 if have_baseline else 0,OptoBlockCount=1 if run==3 else 0,
            BaselineConditions=';'.join(map(str,behavior[baseline_key]['Conditions'])) if have_baseline else '',
            OptoConditions=';'.join(map(str,b['Conditions'])) if run==3 else '',
            BaselineNeuralN=len(native_state(baseline_key)) if have_baseline else 0,
            OptoNeuralN=len(native_state(key)) if run==3 else 0,
            BaselineBehaviorN=behavior[baseline_key]['N'] if have_baseline else 0,OptoBehaviorN=b['N'] if run==3 else 0,
            BaselineChoice90Percent=100*behavior[baseline_key]['Choice90']/behavior[baseline_key]['N'] if have_baseline else NAN,
            OptoChoice90Percent=100*b['Choice90']/b['N'] if run==3 else NAN,
            BehaviorMidpointShift=NAN,MidpointStatus='Not present in canonical saved summary; no curve refit',
            MatchedStatus='exact physical contrast match' if run==3 and have_baseline else ('no exact R2 contrast; no interpolation' if run==3 else 'baseline only'))
        for prefix in ('VisualOnly','VisualPlusOpto','EffectiveOpto'):
            for metric in ('Net','Column0','Column90','Iso','Ortho','IsoMinusOrtho','Projection90Minus0','SignedVisualReferenced'):r[prefix+metric]=NAN
        if have_baseline:r.update(raw_fields(baseline_key,'VisualOnly',v))
        if run==3:
            r.update(raw_fields(key,'VisualPlusOpto',v))
            if have_baseline:
                for metric in ('Net','Column0','Column90','Iso','Ortho','IsoMinusOrtho','Projection90Minus0','SignedVisualReferenced'):
                    r['EffectiveOpto'+metric]=r['VisualPlusOpto'+metric]-r['VisualOnly'+metric]
                r['EffectiveOptoSignedOptoAligned']=r['EffectiveOptoProjection90Minus0']*orient_sign(o)
                r.update(choice_shift(b,behavior[baseline_key],o))
        r.setdefault('EffectiveOptoSignedOptoAligned',NAN)
        for metric in ('BehaviorChoiceBiasTowardOptoPP','BehaviorChoiceBiasCI95LowPP','BehaviorChoiceBiasCI95HighPP'):
            r.setdefault(metric,NAN)
        r.update(dict(InteractionNet=NAN,InteractionIso=NAN,InteractionOrtho=NAN,InteractionIsoMinusOrtho=NAN,
            InteractionSignedVisualReferenced=NAN,InteractionSignedOptoAligned=NAN))
        if run==3 and c==40:
            i=PAIRS.index((v,o));iso=1+v//90;ortho=2-v//90
            mod=p['ContrastModulation'][i,0,:];md=p['ContrastModulationDraws'][:,i,0,:]
            r.update(InteractionNet=float(mod[0]),InteractionIso=float(mod[iso]),InteractionOrtho=float(mod[ortho]),
                InteractionIsoMinusOrtho=float(mod[iso]-mod[ortho]),
                InteractionSignedVisualReferenced=float(p['SignedContrastModulation'][i,0]*orient_sign(v)),
                InteractionSignedOptoAligned=float(p['TargetAlignedSignedContrastModulation'][i,0]))
            for name,j in [('Net',0),('Iso',iso),('Ortho',ortho)]:r.update(pack_stats(mod[j],md[:,j],'Interaction'+name))
            r.update(pack_stats(mod[iso]-mod[ortho],md[:,iso]-md[:,ortho],'InteractionIsoMinusOrtho'))
        if run==3 and have_baseline:
            j=o//90
            effect=p['PooledC0Effect'][j,0,:] if c==0 else p['C40Effect'][PAIRS.index((v,o)),0,:]
            draws=p['PooledC0EffectDraws'][:,j,0,:] if c==0 else p['C40EffectDraws'][:,PAIRS.index((v,o)),0,:]
            for metric,k in [('Net',0),('Column0',1),('Column90',2)]:
                assert abs(r['EffectiveOpto'+metric]-effect[k])<1e-12
                r.update(pack_stats(effect[k],draws[:,k],'EffectiveOpto'+metric))
        pb=pattern_lookup.get((v,c)) if run==3 else None
        r['BehaviorWithinR3PatternChoiceDifferencePP']=pb['PatternChoiceDifferencePP'] if pb else NAN
        r['BehaviorWithinR3PatternChoiceCI95LowPP']=pb['CI95LowPP'] if pb else NAN
        r['BehaviorWithinR3PatternChoiceCI95HighPP']=pb['CI95HighPP'] if pb else NAN
        r['BehaviorEstablishedCongruentMinusIncongruentPP']=pb['PatternChoiceDifferencePP'] if pb and c>0 else NAN
        summary.append(r)
    # Auditable physical trial identities and native mean values at every recorded contrast.
    for rec in records:
        run,c=rec['Run'],rec['Condition'];key=f'R{run}Condition{c}'
        a=cache[key+'TrialMeans'];ids=cache[key+'TrialIdentity'].astype(int)
        for j,identity in enumerate(ids):
            trials.append(dict(Run=run,Condition=c,NominalVisualOrientation=rec['NominalVisual'],ContrastPercent=rec['Contrast'],
                OptoOrientation=NAN if rec['Opto'] is None else rec['Opto'],DataTrialSlice=int(identity[1]),OriginalTSTrial=int(identity[2]),
                SNRNet=float(a[j,0,0,0]),SNRColumn0=float(a[j,0,0,1]),SNRColumn90=float(a[j,0,0,2])))
    endpoint=[];visual_rows=[]
    for i,(v,o) in enumerate(PAIRS):
        iso=1+v//90;ortho=2-v//90;idx=o//90
        for rr,roi in enumerate(ROI_NAMES):
            m=p['ContrastModulation'][i,rr,:];d=p['ContrastModulationDraws'][:,i,rr,:]
            row=dict(Condition=f'V{v}/O{o}',VisualOrientation=v,OptoOrientation=o,Congruency='congruent' if v==o else 'incongruent',ROI=roi,
                LocalContourIndex=(74 if o==0 else 64) if rr==1 else (1 if rr==2 else NAN))
            for name,k in [('Net',0),('Iso',iso),('Ortho',ortho)]:row.update(pack_stats(m[k],d[:,k],name))
            row.update(pack_stats(m[iso]-m[ortho],d[:,iso]-d[:,ortho],'IsoMinusOrtho'))
            if rr==0:
                for name,sign in [('SignedVisualReferenced',orient_sign(v)),('SignedOptoAligned',orient_sign(o))]:
                    row.update(pack_stats(p['SignedContrastModulation'][i,0]*sign,p['SignedContrastModulationDraws'][:,i]*sign,name))
            endpoint.append(row)
        # Primary visual-only contrast changes, one row per visual axis.
        if o==0:
            b=p['BaselineVisualDrive'][i,0,:];bd=p['BaselineVisualDriveDraws'][:,i,0,:]
            vr=dict(VisualOrientation=v,ContrastChange='40 minus pooled 0',ROI='SNR')
            for name,k in [('Net',0),('Iso',iso),('Ortho',ortho)]:vr.update(pack_stats(b[k],bd[:,k],name))
            vr.update(pack_stats(b[iso]-b[ortho],bd[:,iso]-bd[:,ortho],'IsoMinusOrtho'))
            visual_rows.append(vr)
    combined=pack_stats(p['ContrastModulation'][:,0,0].mean(),p['ContrastModulationDraws'][:,:,0,0].mean(axis=1),'Net')
    combined.update(pack_stats(p['TargetAlignedSignedContrastModulation'].mean(),p['TargetAlignedSignedContrastModulationDraws'].mean(axis=1),'SignedOptoAligned'))
    behavior_rows=[]
    for key,b in behavior.items():
        run,v,c,o=key;lo,hi=wilson(b['Choice90'],b['N'])
        behavior_rows.append(dict(Run=run,ContrastPercent=c,VisualOrientation=NAN if v is None else v,
            OptoOrientation=NAN if o is None else o,Choice90=b['Choice90'],N=b['N'],Choice90Percent=100*b['Choice90']/b['N'],
            Choice90CI95LowPercent=100*lo,Choice90CI95HighPercent=100*hi,Conditions=';'.join(map(str,b['Conditions'])),
            Congruency='undefined at C0' if v is None else ('baseline only' if o is None else ('congruent' if v==o else 'incongruent'))))
    write_csv(out/'januaryNeuralBehavioralBridge.csv',summary)
    write_csv(out/'januaryBridgeInteraction.csv',endpoint)
    write_csv(out/'januaryBridgeVisualDrive.csv',visual_rows)
    write_csv(out/'januaryBridgeBehavior.csv',behavior_rows)
    write_csv(out/'januaryBridgePatternBias.csv',pattern_bias)
    write_csv(out/'januaryBridgeTrialProvenance.csv',trials)
    json_write(out/'januaryBridgeCombined.json',combined)
    manifest=dict(Status='Empirical bridge computed; no fit or architecture change',SourcePaths={k:str(v) for k,v in paths.items()},
        BehavioralSummary=str(source_summary),BehavioralSummaryBlock=35,BehavioralSummaryAgreementMaxError=summary_error,
        SourceSHA256=source_hashes,PooledFileSHA256=hash_file(OUT/'r3PooledC0.mat'),
        NativeEndpointAgreementMaxError=extraction_error,DeliveredOptoSettings=delivered,
        NeuralSourceWindow='frames 4:10 inclusive; anchor/normalization 1:3',BaselineBootstrapSeed=4172603,OptoBootstrapSeed=4172604,
        SavedBootstrapReplicates=int(p['Replicates'].item()),NewBootstrap=True,NewFit=False,
        ExactMatchedContrasts=[0,40],BaselineContrasts=[0,6,9,11,40],OptoContrasts=[0,8,12,14,40],
        NeuralValidity='Canonical saved-valid imaging lists; no Outcome reconstruction',
        BehavioralCounts='Saved CountCondTotalValid and CountCondSuccess; choice90=success for V90, total-success for V0; independent of neural slice validity',
        WithinBlockBehavioralMeasure='Established biasing=Pcorrect(congruent)-Pcorrect(incongruent) at positive contrast; equivalent O90-minus-O0 P(choose90); C0 only uses the latter physical-pattern comparison',
        BehavioralMeasure='Observed baseline-relative choice-probability shift toward opto orientation, percentage points; no fitted midpoint',
        BehavioralCI='Wilson individual probabilities; Newcombe independent-group difference interval, 95%; no assumed trial counts',
        C0Convention='Nominal visual groups pooled by underlying counts/trials separately for O0/O90; visual orientation and congruency undefined',
        SignedConvention='Existing 90-minus-0 weighted projection preserved; visual-referenced sign = -1 for V0,+1 for V90; opto-aligned sign defined separately',
        Limitation='Separate same-day R2/R3 blocks allow slow state drift; mismatched intermediate contrasts have no matched effect; one day/one opto block; behavior ceiling at C40')
    json_write(out/'januaryBridgeProvenance.json',manifest)
    return dict(Summary=summary,Interaction=endpoint,Visual=visual_rows,Behavior=behavior_rows,PatternBias=pattern_bias,Combined=combined,Provenance=manifest,Out=out)


if __name__=='__main__':
    r=run();print(json.dumps(r['Combined'],indent=2),flush=True)
