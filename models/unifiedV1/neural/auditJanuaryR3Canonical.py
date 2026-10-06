"""R3 acquisition-era provenance gate and frozen native observables. No model fit."""
import gc,json,sys
from pathlib import Path
import numpy as np
from januaryNativeOptoDecomposition import load_v5,NativeMat,trial_lists,integer_vector,means_from_native,hash_file,check_links,write_native_mat
from januaryNeuralBehavioralBridge import condition_records,pool_behavior,REPO,HDF,POOLED,json_write
from januarySavedArchive import chars
OUT=REPO/'outputs/unifiedV1Phase/january-r3-canonical'
DATA=Path(r"\\172.17.49.6\data\Chip\Chip20240126")
SUMMARY=Path(r"\\172.17.49.6\data\Chip\Meta\summary\statisticsL-full43.mat")

def check_window(raw):
    for k,expected in [('iFramesIntg',np.arange(4,11)),('iFramesNmlTrial',[1,2,3]),('iFramesAnch',[1,2,3])]:
        if not np.array_equal(integer_vector(raw[k]),expected):raise ValueError('Timing mismatch '+k)
    if raw['DataTrial'].shape[:2]!=(512,512):raise ValueError('Not native 512x512')

def verify_c0(c,records):
    fields=('TypeCond','GaborSize','GaborSF','GaborPhase','StimPosCond','StimCon','IncorTarCon','DurationPreTOn','DurationTOn','DurationSearchMin','DurationSearchMax','DurationPostTon')
    for o in set(r['Opto'] for r in records):
        idx=[r['Condition']-1 for r in records if r['Opto']==o and r['Contrast']==0]
        if len(idx)!=2:raise ValueError('Require both nominal labels at C0')
        for k in fields:
            a=np.asarray(c[k])[:,idx]
            if not np.array_equal(a[:,0],a[:,1]):raise ValueError('Physical C0 mismatch '+k)

def run():
    OUT.mkdir(parents=True,exist_ok=True)
    old=json.loads((POOLED/'januaryPooledProvenance.json').read_text());native=json.loads(Path(old['SourcePaths']['NativeManifest']).read_text())
    pooled=load_v5(POOLED/'januaryPooledC0.mat');support=pooled['SupportMasks'].astype(bool)
    with NativeMat(SUMMARY,HDF) as f:
        assert int(f.get('/analysisBlockID').ravel()[34])==112
        identity={}
        for k in ('monkey','date','run','greenImgID','referenceBlockNo','baselineTS','alignmentBlockNo'):
            a=f.reference('/datastruct/'+k,111)
            identity[k]=chars(a) if k in ('monkey','date','run','baselineTS') else a.tolist()
        assert identity['date']=='20240126' and identity['run']=='3' and identity['baselineTS']=='2'
        assert np.asarray(identity['referenceBlockNo']).item()==111 and np.asarray(identity['greenImgID']).item()==3
        for k in ('mask',):
            a=f.get('/imagingData/'+k)
            assert np.array_equal(a[...,34],a[...,35]),'R3/R4 spatial support differs: '+k
        for k in ('greenImgID','referenceBlockNo','alignmentBlockNo'):
            assert np.array_equal(f.reference('/datastruct/'+k,111),f.reference('/datastruct/'+k,112))
        for k in ('columnarbitmap','columnarbitmapCoreg','gaussianContourLevel','orts'):
            a=f.get('/bitmapData/'+k);assert np.array_equal(a[...,34],a[...,35]),'R3/R4 saved columns differ: '+k
        for level in (1,64,74):
            assert np.array_equal(f.reference('/imagingData/gaussfit/area',34*200+level-1),f.reference('/imagingData/gaussfit/area',35*200+level-1))
        power={k:f.get('/bitmapData/'+k)[...,34].tolist() for k in ('temporalDutyCycle','projectorPowerDensity_mWmm2','areaPixelsONWithinROI','totalPowerToOnPixelsWithinROI_mW','nColumns','nColumnsWanted')}
        sx=f.get('/behavioralData/gaborContrasts')[...,34];sy=f.get('/behavioralData/percentageCorrect')[...,34]
    print('R3 summary identity/masks/registration: PASS',flush=True)
    prefix=DATA/'run3/M28D20240126R3';paths={'R3TS':Path(str(prefix)+'TS.mat'),'R3DataTrial':Path(str(prefix)+'StabIntgS004E010.mat')}
    ts=load_v5(paths['R3TS'],{'TS'})['TS'];records=condition_records(ts,3);verify_c0(ts['Header']['Conditions'],records)
    assert sorted({r['Contrast'] for r in records})==[0,8,12,14,40]
    r2=load_v5(DATA/'run2/M28D20240126R2TS.mat',{'TS'})['TS']
    links=[(3,2,0,0,0),(4,2,0,0,90),(11,6,0,40,0),(12,6,0,40,90),(13,7,90,0,0),(14,7,90,0,90),(21,11,90,40,0),(22,11,90,40,90)]
    rows=[dict(R4Condition=a,R2Condition=b,VisualOrientation=v,Contrast=c,Target='T%d'%o,PointID=i+1) for i,(a,b,v,c,o) in enumerate(links)]
    check_links(r2['Header']['Conditions'],ts['Header']['Conditions'],rows)
    # The legacy checker field name is an in-memory adapter only, not R3 identity.
    assert hash_file(SUMMARY)==native['SourceSHA256']['Summary']
    hashes={k:hash_file(p) for k,p in paths.items()}
    cachefile=OUT/'r3NativeTrialMeans.mat';meta=OUT/'r3CanonicalProvenance.json'
    if cachefile.exists() and meta.exists():
        report=json.loads(meta.read_text());assert report['SourceSHA256']==hashes
        report['MatchedVisualMetadataWithR2']=True;report['SummarySHA256']=native['SourceSHA256']['Summary']
        json_write(meta,report)
        return load_v5(cachefile),report
    print('Read R3 native trial maps',flush=True)
    raw=load_v5(paths['R3DataTrial'],{'DataTrial','iFramesIntg','iFramesNmlTrial','iFramesAnch'});check_window(raw)
    slices,original=trial_lists(ts,raw['DataTrial'].shape[2]);cs=[r['Condition'] for r in records]
    values=means_from_native(raw['DataTrial'],{c:slices[c] for c in cs},support)
    with NativeMat(native['SourcePaths']['Linkage'],HDF) as f:
        W=f.get('/result/R4Observation/SessionReferenceMap');mask=f.get('/result/R4Observation/SessionMask').astype(bool)
    arrays={'SupportMasks':support.astype(float)};manual=[]
    for c in cs:
        maps=raw['DataTrial'][:,:,slices[c]-1].astype(float)
        projection=(maps[mask,:]*W[mask,None]).sum(axis=0)/abs(W[mask]).sum()
        arrays[f'R3Condition{c}TrialMeans']=values[c]
        arrays[f'R3Condition{c}Projection']=projection
        arrays[f'R3Condition{c}TrialIdentity']=np.column_stack([np.full(len(slices[c]),c),slices[c],original[c]])
        manual.append(abs(projection.mean()-(maps.mean(axis=2)[mask]*W[mask]).sum()/abs(W[mask]).sum()))
    settings=[];c=ts['Header']['Conditions']
    for o in (0,90):
        idx=[r['Condition']-1 for r in records if r['Opto']==o];item={'OptoOrientation':o}
        for k in ('ProjImgGain','ProjTTLPulseOn','ProjTTLPulseOff','ProjTTLnPulses','ProjTTLDelay'):
            a=np.asarray(c[k])[:,idx];assert np.all(a==a[:,[0]]);item[k]=a[:,0].tolist()
        bmp=DATA/'run3'/('O00000HE0016G075S00100C74.bmp' if o==0 else 'O09000HE0016G080S00100C64.bmp')
        item['Pattern']=str(bmp);item['BitmapSHA256']=hash_file(bmp);assert hash_file(bmp)==hash_file(DATA/'run4'/bmp.name)
        settings.append(item)
    summary_error=0
    for o in (0,90):
        rr=sorted([r for r in records if r['Opto']==o],key=lambda r:(r['NominalVisual'],r['Contrast']))
        for j,r in enumerate(rr):
            k=j if j<5 else j+1
            assert sx[1+o//90,k]==(-1 if r['NominalVisual']==0 else 1)*r['Contrast']
            summary_error=max(summary_error,abs(sy[1+o//90,k]-100*r['Choice90']/r['N']))
    assert summary_error<1e-10
    report=dict(Status='PASS equivalent native-map provenance',SummaryBlock=35,ExperimentalEntry=112,Identity=identity,DataTrialShape=list(raw['DataTrial'].shape),
        TotalOriginalTSTrials=len(ts['Trial']['Items']),PhysicalSlices=len(integer_vector(ts['Header']['Index']['iBLKTrial'])),ValidVisualTrials=sum(len(slices[c]) for c in cs),
        ConditionCounts={str(c):len(slices[c]) for c in cs},SourcePaths={k:str(v) for k,v in paths.items()},SourceSHA256=hashes,
        SavedMaskAndCoregColumnsEqualityWithR4=True,Registration='Same saved greenImgID3/reference111/alignment97 and shared January transformParams file; opaque MATLAB affine objects not reinterpreted',SNRPrimary=True,LocalContourIndices=[74,64],Contour1Sensitivity=True,
        SourceWindow='frames4:10 inclusive; normalization/anchor1:3',ClockNote='Nominal200-500ms; intended50-350ms after visual onset; trigger-clock offset nonblocking; no display offset applied',
        DeliveredSettings=settings,Power=power,ExactContrasts=[0,40],R3Contrasts=[0,8,12,14,40],C0PhysicalMetadataMatch=True,
        Projection='Reused frozen January session W/mask after same saved green/reference/transform source and exact coregistered-column/support equality; no new warp/calibration',
        MatchedVisualMetadataWithR2=True,SummarySHA256=native['SourceSHA256']['Summary'],ProjectionLinearityError=max(manual),BehaviorSummaryError=summary_error,InputsUnchanged=True,NewFit=False)
    write_native_mat(cachefile,arrays);json_write(meta,report)
    del raw;gc.collect();print(json.dumps(report,indent=2),flush=True)
    return arrays,report
if __name__=='__main__':run()
