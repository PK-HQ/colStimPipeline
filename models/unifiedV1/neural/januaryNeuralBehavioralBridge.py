"""January empirical neural-behavioral contrast bridge. No fitting or model calls."""
import argparse, csv, gc, json, math
from pathlib import Path
import numpy as np
from januaryNativeOptoDecomposition import (load_v5, NativeMat, trial_lists,
    means_from_native, integer_vector, statistics, hash_file, write_native_mat)

REPO=Path(__file__).resolve().parents[3]
ROOT=REPO/'outputs/unifiedV1Phase'
POOLED=ROOT/'native-pooled-c0/january-pooled-c0'
OUT=ROOT/'neural-behavioral-bridge'
HDF=Path('C:/Program Files/MATLAB/R2023b/bin/win64/hdf5.dll')
PAIRS=((0,0),(0,90),(90,0),(90,90))
ROI_NAMES=('SNR','Historical local aperture','Contour-1 sensitivity')
NAN=float('nan')

def write_csv(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def json_write(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=True)+'\n',encoding='utf-8')

def orient_sign(orientation):
    if orientation not in (0,90): raise ValueError('Orientation axis must be explicit')
    return -1 if orientation==0 else 1

def visual_components(column0,column90,visual):
    if visual is None: return NAN,NAN,NAN
    if visual not in (0,90): raise ValueError('Unsupported visual orientation')
    iso,ortho=(column0,column90) if visual==0 else (column90,column0)
    return iso,ortho,iso-ortho

def wilson(k,n):
    if not 0<=k<=n or n<=0: raise ValueError('Invalid observed binomial counts')
    z=1.959963984540054; p=k/n; d=1+z*z/n
    center=(p+z*z/(2*n))/d
    half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0,center-half),min(1,center+half)

def choice_shift(opto,baseline,orientation):
    """Observed P(choose opto orientation) difference; Newcombe score interval."""
    p=opto['Choice90']/opto['N']; q=baseline['Choice90']/baseline['N']
    lo,hi=wilson(opto['Choice90'],opto['N']); bl,bh=wilson(baseline['Choice90'],baseline['N'])
    d=p-q
    lower=d-math.sqrt((p-lo)**2+(bh-q)**2)
    upper=d+math.sqrt((hi-p)**2+(q-bl)**2)
    s=orient_sign(orientation)
    return dict(BehaviorChoiceBiasTowardOptoPP=100*s*d,
        BehaviorChoiceBiasCI95LowPP=100*(lower if s==1 else -upper),
        BehaviorChoiceBiasCI95HighPP=100*(upper if s==1 else -lower))

def condition_records(ts,run):
    c=ts['Header']['Conditions']; o=ts['Header']['Outcomes']
    success=integer_vector(o['CountCondSuccess']); total=integer_vector(o['CountCondTotalValid'])
    assert np.array_equal(success+integer_vector(o['CountCondFailed']),total)
    records=[]
    for i,typ in enumerate(integer_vector(c['TypeCond'])):
        if typ!=3:continue
        v=int(c['GaborOrt'][0,i]); contrast=int(c['StimCon'][0,i]); image=c['ProjImg'][i]
        if run==2:
            assert 'L000' in image; opto=None
        elif 'O00000HE0016G075S00100C74.bmp' in image:opto=0
        elif 'O09000HE0016G080S00100C64.bmp' in image:opto=90
        else: raise ValueError('Acquisition-era pattern identity changed')
        n=int(total[i]); k=int(success[i]) if v==90 else n-int(success[i])
        records.append(dict(Run=run,Condition=i+1,NominalVisual=v,Contrast=contrast,
            Opto=opto,N=n,Choice90=k,Correct=int(success[i]),Pattern=image))
    return records

def pool_behavior(records):
    groups={}
    for r in records:
        key=(r['Run'],None if r['Contrast']==0 else r['NominalVisual'],r['Contrast'],r['Opto'])
        a=groups.setdefault(key,dict(N=0,Choice90=0,Conditions=[]))
        a['N']+=r['N'];a['Choice90']+=r['Choice90'];a['Conditions'].append(r['Condition'])
    return groups

def verify_delivered_drive(ts,records):
    c=ts['Header']['Conditions']; result=[]
    for opto in (0,90):
        selected=[r for r in records if r['Run']==4 and r['Opto']==opto]
        idx=[r['Condition']-1 for r in selected]
        assert len({r['Pattern'] for r in selected})==1
        fixed={}
        for field in ('ProjImgGain','ProjTTLPulseOn','ProjTTLPulseOff','ProjTTLnPulses','ProjTTLDelay'):
            values=np.asarray(c[field])[:,idx]
            assert np.all(values==values[:,[0]]),'Delivered settings vary across contrast'
            fixed[field]=values[:,0].tolist()
        result.append(dict(OptoOrientation=opto,Pattern=selected[0]['Pattern'],Settings=fixed,
            Interpretation='Acquisition settings fixed within pattern; no new power calibration.'))
    return result

def saved_group(run,visual,contrast,opto):
    if contrast not in (0,40): return None
    if run==2:return 'R2C0' if contrast==0 else f'R2C40V{visual}'
    return f'R4C0T{opto}' if contrast==0 else f'R4C40V{visual}T{opto}'

def pack_stats(point,draws,prefix):
    s=statistics(np.asarray(point),np.asarray(draws))
    return {prefix+name:float(value) for name,value in s.items()}

def run(output=OUT):
    out=Path(output);out.mkdir(parents=True,exist_ok=True)
    provenance=json.loads((POOLED/'januaryPooledProvenance.json').read_text())
    paths={k:Path(v) for k,v in provenance['SourcePaths'].items()}
    p=load_v5(POOLED/'januaryPooledC0.mat')
    support=p['SupportMasks'].astype(bool)
    assert support.shape==(3,2,5,512,512)
    ts={run:load_v5(paths[f'R{run}TS'],{'TS'})['TS'] for run in (2,4)}
    records=sum([condition_records(ts[r],r) for r in (2,4)],[])
    behavior=pool_behavior(records)
    delivered=verify_delivered_drive(ts[4],records)
    # Independent agreement with accepted behavioral summary, no fit/count reconstruction.
    source_summary=Path(json.loads(paths['NativeManifest'].read_text())['SourcePaths']['Summary'])
    with NativeMat(source_summary,HDF) as f:
        sx=f.get('/behavioralData/gaborContrasts')[...,35]
        sy=f.get('/behavioralData/percentageCorrect')[...,35]
    summary_error=0
    for run in (2,4):
        for opto in ((None,) if run==2 else (0,90)):
            row=0 if run==2 else 1+opto//90
            rr=sorted([r for r in records if r['Run']==run and r['Opto']==opto],key=lambda r:(r['NominalVisual'],r['Contrast']))
            for v in (0,90):
                side=[r for r in rr if r['NominalVisual']==v]
                for j,r in enumerate(side):
                    k=(0 if v==0 else 6)+j
                    assert sx[row,k]==orient_sign(v)*r['Contrast']
                    summary_error=max(summary_error,abs(sy[row,k]-100*r['Choice90']/r['N']))
    assert summary_error<1e-10
    cachefile=out/'januaryBridgeNativeTrialMeans.mat'
    cachemeta=out/'nativeCacheProvenance.json'
    source_hashes={f'R{r}{kind}':hash_file(paths[f'R{r}{kind}']) for r in (2,4) for kind in ('TS','DataTrial')}
    for k,h in source_hashes.items(): assert h==provenance['SourceSHA256'][k],f'Accepted source changed: {k}'
    cache={}; identities={}; extraction_error=0
    if cachefile.exists() and cachemeta.exists():
        meta=json.loads(cachemeta.read_text());assert meta['SourceSHA256']==source_hashes
        assert meta['SupportSHA256']==hash_file(POOLED/'januaryPooledC0.mat')
        cache=load_v5(cachefile)
        extraction_error=meta['SavedEndpointReproductionError']
    else:
        for run in (2,4):
            print(f'Extract native saved-valid means: R{run}',flush=True)
            raw=load_v5(paths[f'R{run}DataTrial'],{'DataTrial','iFramesIntg','iFramesNmlTrial','iFramesAnch'})
            assert np.array_equal(integer_vector(raw['iFramesIntg']),np.arange(4,11))
            assert np.array_equal(integer_vector(raw['iFramesNmlTrial']),[1,2,3])
            assert np.array_equal(integer_vector(raw['iFramesAnch']),[1,2,3])
            assert raw['DataTrial'].shape[:2]==(512,512)
            slices,original=trial_lists(ts[run],raw['DataTrial'].shape[2])
            cs=[r['Condition'] for r in records if r['Run']==run]
            vals=means_from_native(raw['DataTrial'],{c:slices[c] for c in cs},support)
            for c in cs:
                key=f'R{run}Condition{c}'
                cache[key+'TrialMeans']=vals[c]
                cache[key+'TrialIdentity']=np.column_stack((np.full(len(slices[c]),c),slices[c],original[c]))
            del raw,vals;gc.collect()
        for g in provenance['Groups']:
            key=g['Name'];run=g['Run'];cs=g['Conditions']
            actual=np.concatenate([cache[f'R{run}Condition{c}TrialMeans'] for c in cs]).reshape(-1,30)
            ids=np.concatenate([cache[f'R{run}Condition{c}TrialIdentity'] for c in cs])
            assert np.array_equal(ids,p[key+'TrialIdentity'])
            extraction_error=max(extraction_error,float(np.max(np.abs(actual-p[key+'TrialObservables'][:,:30]))))
        assert extraction_error<1e-12
        write_native_mat(cachefile,cache)
        json_write(cachemeta,dict(SourceSHA256=source_hashes,SupportSHA256=hash_file(POOLED/'januaryPooledC0.mat'),
            SavedEndpointReproductionError=extraction_error,FramesIntegrated=list(range(4,11)),
            Validity='Saved iValidBLKCond/iValidBLKTrialCond; no Outcome selection',
            NativeMapShape=[512,512],Filtering=False,Interpolation=False))
    # Raw signed states use the saved pooled trial vectors; uncertainty uses saved draws below.
    group_points={}
    for g in provenance['Groups']:
        name=g['Name'];values=p[name+'TrialObservables']
        group_points[name]=values.mean(axis=0)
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
        projection=float(group_points[g][-1]) if g in group_points else NAN
        fields[prefix+'Projection90Minus0']=projection
        fields[prefix+'SignedVisualReferenced']=projection*orient_sign(visual) if visual is not None else NAN
        return fields
    pattern_bias=[]
    pattern_lookup={}
    for key in behavior:
        run,v,c,o=key
        if run!=4 or o!=90:continue
        d=choice_shift(behavior[key],behavior[(4,v,c,0)],90)
        r=dict(ContrastPercent=c,VisualOrientation=NAN if v is None else v,
            PatternChoiceDifferencePP=d['BehaviorChoiceBiasTowardOptoPP'],
            CI95LowPP=d['BehaviorChoiceBiasCI95LowPP'],CI95HighPP=d['BehaviorChoiceBiasCI95HighPP'],
            O0N=behavior[(4,v,c,0)]['N'],O90N=behavior[key]['N'],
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
            ProvenanceID='Chip20240126-R2-R4-block36-SNR',ProvenanceFile='januaryBridgeProvenance.json',
            TrialProvenanceFile='januaryBridgeTrialProvenance.csv',NativeGrid='512x512',NeuralUnits='dF/F',SignedUnits='Frozen empirical orientation-projection units',
            BaselineRun='20240126R2' if have_baseline else '',OptoRun='20240126R4' if run==4 else '',
            BaselineBlockCount=1 if have_baseline else 0,OptoBlockCount=1 if run==4 else 0,
            BaselineConditions=';'.join(map(str,behavior[baseline_key]['Conditions'])) if have_baseline else '',
            OptoConditions=';'.join(map(str,b['Conditions'])) if run==4 else '',
            BaselineNeuralN=len(native_state(baseline_key)) if have_baseline else 0,
            OptoNeuralN=len(native_state(key)) if run==4 else 0,
            BaselineBehaviorN=behavior[baseline_key]['N'] if have_baseline else 0,OptoBehaviorN=b['N'] if run==4 else 0,
            BaselineChoice90Percent=100*behavior[baseline_key]['Choice90']/behavior[baseline_key]['N'] if have_baseline else NAN,
            OptoChoice90Percent=100*b['Choice90']/b['N'] if run==4 else NAN,
            BehaviorMidpointShift=NAN,MidpointStatus='Not present in canonical saved summary; no curve refit',
            MatchedStatus='exact physical contrast match' if run==4 and have_baseline else ('no exact R2 contrast; no interpolation' if run==4 else 'baseline only'))
        for prefix in ('VisualOnly','VisualPlusOpto','EffectiveOpto'):
            for metric in ('Net','Column0','Column90','Iso','Ortho','IsoMinusOrtho','Projection90Minus0','SignedVisualReferenced'):r[prefix+metric]=NAN
        if have_baseline:r.update(raw_fields(baseline_key,'VisualOnly',v))
        if run==4:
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
        if run==4 and c==40:
            i=PAIRS.index((v,o));iso=1+v//90;ortho=2-v//90
            mod=p['ContrastModulation'][i,0,:];md=p['ContrastModulationDraws'][:,i,0,:]
            r.update(InteractionNet=float(mod[0]),InteractionIso=float(mod[iso]),InteractionOrtho=float(mod[ortho]),
                InteractionIsoMinusOrtho=float(mod[iso]-mod[ortho]),
                InteractionSignedVisualReferenced=float(p['SignedContrastModulation'][i,0]*orient_sign(v)),
                InteractionSignedOptoAligned=float(p['TargetAlignedSignedContrastModulation'][i,0]))
            for name,j in [('Net',0),('Iso',iso),('Ortho',ortho)]:r.update(pack_stats(mod[j],md[:,j],'Interaction'+name))
            r.update(pack_stats(mod[iso]-mod[ortho],md[:,iso]-md[:,ortho],'InteractionIsoMinusOrtho'))
        if run==4 and have_baseline:
            j=o//90
            effect=p['PooledC0Effect'][j,0,:] if c==0 else p['C40Effect'][PAIRS.index((v,o)),0,:]
            draws=p['PooledC0EffectDraws'][:,j,0,:] if c==0 else p['C40EffectDraws'][:,PAIRS.index((v,o)),0,:]
            for metric,k in [('Net',0),('Column0',1),('Column90',2)]:
                assert abs(r['EffectiveOpto'+metric]-effect[k])<1e-12
                r.update(pack_stats(effect[k],draws[:,k],'EffectiveOpto'+metric))
        pb=pattern_lookup.get((v,c)) if run==4 else None
        r['BehaviorWithinR4PatternChoiceDifferencePP']=pb['PatternChoiceDifferencePP'] if pb else NAN
        r['BehaviorWithinR4PatternChoiceCI95LowPP']=pb['CI95LowPP'] if pb else NAN
        r['BehaviorWithinR4PatternChoiceCI95HighPP']=pb['CI95HighPP'] if pb else NAN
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
        BehavioralSummary=str(source_summary),BehavioralSummaryBlock=36,BehavioralSummaryAgreementMaxError=summary_error,
        SourceSHA256=source_hashes,PooledFileSHA256=hash_file(POOLED/'januaryPooledC0.mat'),
        NativeEndpointAgreementMaxError=extraction_error,DeliveredOptoSettings=delivered,
        NeuralSourceWindow='frames 4:10 inclusive; anchor/normalization 1:3',SavedBootstrapSeed=int(p['Seed'].item()),
        SavedBootstrapReplicates=int(p['Replicates'].item()),NewBootstrap=False,NewFit=False,
        ExactMatchedContrasts=[0,40],BaselineContrasts=[0,6,9,11,40],OptoContrasts=[0,8,12,14,40],
        NeuralValidity='Canonical saved-valid imaging lists; no Outcome reconstruction',
        BehavioralCounts='Saved CountCondTotalValid and CountCondSuccess; choice90=success for V90, total-success for V0; independent of neural slice validity',
        WithinBlockBehavioralMeasure='Established biasing=Pcorrect(congruent)-Pcorrect(incongruent) at positive contrast; equivalent O90-minus-O0 P(choose90); C0 only uses the latter physical-pattern comparison',
        BehavioralMeasure='Observed baseline-relative choice-probability shift toward opto orientation, percentage points; no fitted midpoint',
        BehavioralCI='Wilson individual probabilities; Newcombe independent-group difference interval, 95%; no assumed trial counts',
        C0Convention='Nominal visual groups pooled by underlying counts/trials separately for O0/O90; visual orientation and congruency undefined',
        SignedConvention='Existing 90-minus-0 weighted projection preserved; visual-referenced sign = -1 for V0,+1 for V90; opto-aligned sign defined separately',
        Limitation='Separate same-day R2/R4 blocks allow slow state drift; mismatched intermediate contrasts have no matched effect; one day/one opto block; behavior ceiling at C40')
    json_write(out/'januaryBridgeProvenance.json',manifest)
    return dict(Summary=summary,Interaction=endpoint,Visual=visual_rows,Behavior=behavior_rows,PatternBias=pattern_bias,Combined=combined,Provenance=manifest,Out=out)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=OUT);args=parser.parse_args()
    r=run(args.output);print(json.dumps(r['Combined'],indent=2));print('Rows:',len(r['Summary']))
