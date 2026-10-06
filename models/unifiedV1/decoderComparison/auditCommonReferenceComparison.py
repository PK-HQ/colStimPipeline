"""Freeze exact saved Reference and audit unchanged families without fitting."""
import csv,hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO/'models/unifiedV1/neural'))
from januarySavedArchive import Archive,chars
from januaryNeuralBehavioralBridge import HDF,write_csv,json_write
from januaryNativeOptoDecomposition import hash_file
SOURCE=Path('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat')
HISTORICAL=REPO/'outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat'
OUT=REPO/'outputs/unifiedV1Phase/common-reference-decoder-comparison/provenance'
def run():
    checks=[]
    def check(name,ok):
        assert ok,name;checks.append(dict(Check=name,Passed=True))
    check('Exact Reference source hash',hash_file(SOURCE)=='a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f')
    with Archive(SOURCE,HDF) as a:
        q=a.get('/result/FrozenFullParameters').ravel();fc=float(a.get('/result/FrozenContext/FrozenDonor/FComplex').item())
        check('Exact saved full vector donor',np.array_equal(q,a.get('/result/FrozenContext/FrozenDonor/FullFrozenParameters').ravel()))
        check('Exact Cluster2 Reference point',[q[1],q[7],q[9],fc]==[.0284914350460654,1.0436616252684185,6.136021842679357,.7])
        check('Reference excludes fitted N1-N3',np.array_equal(a.get('/result/Fit/N0Parameters').ravel(),q[[6,9]]))
    index=[0,1,2,6,7,8,9];upstream=np.r_[q[index],fc].astype('<f8').tobytes();statehash=hashlib.sha256(upstream).hexdigest()
    families=['Columnar','FeatureSF','FeatureSFPhase'];hist=[]
    check('Exact named historical source',hash_file(HISTORICAL)=='6c1d5efa4680bba959fec28dddceb9a8b8720c0906d1a4032ed49eb00301c4ce')
    with Archive(HISTORICAL,HDF) as a:
        for i in [3,4,5]:
            path=a.ref_path('/result/best',i);family=chars(a.get(path+'/decoder'));h=a.get(path+'/parameters').ravel()
            check('Historical identity '+family,family==families[i-3] and a.get(path+'/fComplex').item()==.7)
            hist.append(dict(Decoder=family,HistoricalSavedPath='result.best{%d}.parameters'%(i+1),HistoricalFullParameters=json.dumps(h.tolist()),HistoricalUpstreamParameters=json.dumps(h[index].tolist()),SourceFile=str(HISTORICAL)))
    hashes={str(SOURCE):hash_file(SOURCE),str(HISTORICAL):hash_file(HISTORICAL)}
    for name in ['buildPhaseV1Cache.m','predictPhaseV1.m','buildPhaseV1Encoder.m','buildUnifiedV1Params.m','phaseV1FitJob.m','unifiedV1Likelihood.m']:
        path='models/unifiedV1/'+name;committed=subprocess.check_output(['git','show','HEAD:'+path],cwd=REPO).decode('utf-8').replace('\r\n','\n')
        check('Existing scientific definition unchanged '+name,(REPO/path).read_text(encoding='utf-8')==committed);hashes[path]=hash_file(REPO/path)
    ds=REPO/'outputs/unifiedV1Phase/common-reference-decoder-comparison/dataset'
    provenance=json.loads((ds/'behaviorDatasetProvenance.json').read_text())
    check('Actual all42 count dataset',provenance['Blocks']==42 and provenance['ClusterBlockCounts']==[9,17,16] and provenance['Trials']==11801)
    check('Exact observation-table hash',hash_file(ds/'behaviorObservations.csv')==provenance['ObservationSHA256'])
    check('Exact trial-table hash',hash_file(ds/'behaviorTrials.csv')==provenance['TrialSHA256'])
    driver=(REPO/'models/unifiedV1/decoderComparison/runCommonReferenceDecoderComparison.m').read_text()
    check('All exactly three predefined families',"families={'Columnar','FeatureSF','FeatureSFPhase'}" in driver)
    check('Single load and identical upstream assertion',driver.count('state=loadCommonReferenceUpstream()')==1 and 'isequal(fit.FrozenUpstream.FullFrozenParameters,state.FullFrozenParameters)' in driver)
    check('No legacy donor fit/loading route',all(term not in driver for term in ['phaseV1FitJob(', 'runJanuaryNeuralFit(', 'loadPhaseV1Clusters(', 'final-results.mat']))
    audit=[]
    for family,sf,phase in zip(families,['all1/2/4/8','SF2 only','SF2 only'],['all0/90/180/270','all0/90/180/270','simplephase0 only; complexSF2 retained']):
        audit.append(dict(Decoder=family,Implementation='buildPhaseV1Cache -> predictPhaseV1; exact new row adapter commonDecoderForwardRows',Readout='Sum of fixed class-mass-weighted task Gaussian * -cos(2orientation) response / unchanged all-population normalization',SFReadout=sf,SimplePhaseReadout=phase,DecoderFreeParameters='sigmaRel1,sigmaRel2,sigmaRel3',DecoderParameterCount=3,UpstreamFreeParameters=0,Bounds='sigmaRel[0.01,100]',PsychometricLink='Gaussian correct-sign DV CDF; orientation-specific PC; choose90 from existing nominal-task complement',Objective='Actual measured completed-response binomial NLL; omitted combination constant; clip1e-10',Counts='Unique TS condition/trial ledger; no historical nominal20/40 fitting counts',Contrast='Exact native contrasts0..observedmax; no 5% binning in likelihood',Orientations='V0/V90 x O0/O90 retained; congruency only determines existing target lookup; physicalC0 has no V',Masking='Emerges from fixed drive+normalization and fitted noise; no masking-specific parameter',Power='Full saved gain1:3/gOpto1:3 frozen; sharedeta/fComplex; existing bands9/17/16',HistoricalUpstream='Different per-family saved upstream donors; excluded from new driver',HistoricalTarget='Selected20 blocks5/7/8 and nominal20/40 summaries; cannot rank new all42 count comparison',R4Assumptions='None in decoder forward path; R4 neural fitter/sensitivity excluded',StaleAssumptions='Selected20/family-specific donor routes bypassed; fixed20-column geometry remains explicit unchanged limitation',CV='No existing CV/heldout path; unavailable',AICBIC='New reporting on valid actual counts; k3 each; conditional independence caveat',Plotting='Existing plotPhaseV1/plotPhaseV1Forward conventions; new plotCommonReferenceDecoders5figures',FrozenUpstreamSHA256=statehash))
    for p in list((REPO/'models/unifiedV1/decoderComparison').glob('*.m'))+list((REPO/'models/unifiedV1/decoderComparison/tests').glob('*.m'))+[Path(__file__)]:hashes[str(p.relative_to(REPO))]=hash_file(p)
    metadata={}
    with (ds/'behaviorObservations.csv').open(newline='') as f:ob=list(csv.DictReader(f))
    for name in ['GaborSF','GaborSize','GaborPhase']:
        vals=[v for row in ob for v in json.loads(row[name]) if row[name]]
        metadata[name]=dict(Min=min(vals),Max=max(vals),Distinct=sorted(set(vals)))
    OUT.mkdir(parents=True,exist_ok=True)
    write_csv(OUT/'decoderAudit.csv',audit);write_csv(OUT/'historicalDecoderDonors.csv',hist)
    report=dict(Status='PASS static/common-Reference provenance; decoder runtime pending',ChecksPassed=len(checks),Checks=checks,SourceFile=str(SOURCE),SourceSHA256=hashes[str(SOURCE)],MATField='result.FrozenFullParameters',FullFrozenParameters=q.tolist(),UpstreamParameterIndicesMATLAB=[1,2,3,7,8,9,10],UpstreamStateSHA256=statehash,FullVectorSHA256=hashlib.sha256(q.astype('<f8').tobytes()).hexdigest(),FComplex=fc,Cluster2Reference=[float(q[1]),float(q[7]),float(q[9]),fc],SelectionReason='User explicitly selected independently saved Reference; not an R3 optimum',IdenticalFamilyUpstream=[dict(Decoder=name,UpstreamSHA256=statehash,DecoderParameterCount=3) for name in families],HistoricalDonors=hist,GeometryMetadata=metadata,SharedBaselineOwnership=provenance['SharedBaseline'],RuntimeTests=8,RuntimeTestsExecuted=False,DecoderFitsExecuted=False,DecoderFiguresGenerated=False,CanonicalNeuralRefresh='Blocked by Cluster1 calibration provenance',DecoderDecision='none adequate / specific unresolved issue: numerical comparison and adequacy assessment pending runtime; no measured failure inferred',UpstreamFrozen='YES - provisionally frozen',SourceCodeSHA256=hashes)
    json_write(OUT/'frozenReferenceProvenance.json',report)
    print(json.dumps({k:report[k] for k in ['Status','ChecksPassed','UpstreamStateSHA256','GeometryMetadata','DecoderFitsExecuted']}))
    return report
if __name__=='__main__':run()
