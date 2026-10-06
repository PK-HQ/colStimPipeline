"""Verify exact inputs/core preservation for the controlled legacy R3 refresh.
This audit performs no optimization, calibration, bootstrap or decoder fit.
"""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from januarySavedArchive import Archive
from januaryNeuralBehavioralBridge import HDF
from januaryNativeOptoDecomposition import load_v5,hash_file,trial_lists,check_links,LINKS
REPO=Path(__file__).resolve().parents[3]
PRIOR=Path('C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101')
OLD=Path('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat')
OUT=REPO/'outputs/unifiedV1Phase/r3-legacy-calibration-sensitivity-audit'
def run():
    checks=[]
    def check(name,ok):
        assert ok,name
        checks.append(dict(Check=name,Passed=True))
    canonical=REPO/'outputs/unifiedV1Phase/january-r3-canonical'
    manifest=json.loads((canonical/'r3CanonicalProvenance.json').read_text())
    paths={
      PRIOR/'january-calibrated-opto/januaryCalibratedOpto.mat':'6d2f56acffdcf950b27cb5ee0a1962ec48e89b629609c6bbadecd461329d34a2',
      PRIOR/'january-linkage/januaryOptoLinkage.mat':'c0a4beddcf0749a1dffc89d9e706f8dfd7a4eb77819f42ec11e0c880c8307066',
      OLD:'a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f',
      REPO/'outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat':'6c1d5efa4680bba959fec28dddceb9a8b8720c0906d1a4032ed49eb00301c4ce'}
    paths.update({Path(manifest['SourcePaths'][key]):value for key,value in manifest['SourceSHA256'].items()})
    hashes={}
    for p,expected in paths.items():
        hashes[str(p)]=hash_file(p);check('Exact source hash: '+p.name,hashes[str(p)]==expected)
    with Archive(OLD,HDF) as a:
        q=a.get('/result/FrozenFullParameters').ravel()
        n0=a.get('/result/Fit/N0Parameters').ravel()
        baseline=a.read('/result/Bootstrap/BaselineTrialProjections')
        check('Exact saved reference parameters',n0.tolist()==[.05926234438084618,6.136021842679357])
        check('Exact original bounds',np.array_equal(a.get('/result/Fit/Bounds'),[[0,0],[q[7],10]]))
        for key,value in [('Replicates',5000),('Seed',4172603),('GridCount',25)]:
            check('Existing '+key,int(a.get('/result/Options/'+key).item())==value)
    with Archive(PRIOR/'january-calibrated-opto/januaryCalibratedOpto.mat',HDF) as a:
        check('Exact Cluster1 calibration predictor',int(a.get('/result/CheckpointContext/ClusterID').item())==1 and a.get('/result/FrozenParameterSource/Parameters/visualGain').item()==.010000002423038513)
        check('Exact fixed R2 coefficients',a.get('/result/Calibration/Intercept').item()==.00021244563475114026 and a.get('/result/Calibration/Slope').item()==.028151331512432903)
        check('Exact full reference donor',np.array_equal(a.get('/result/FrozenParameterSource/FullFrozenParameters').ravel(),q))
    r3=load_v5(manifest['SourcePaths']['R3TS'],{'TS'})['TS']
    r2path=Path(r'\\172.17.49.6\data\Chip\Chip20240126\run2\M28D20240126R2TS.mat')
    r2=load_v5(r2path,{'TS'})['TS']
    links=[dict(R4Condition=o,R2Condition=b,VisualOrientation=v,Contrast=c,Target='T%d'%t,PointID=i+1) for i,(o,b,v,c,t) in enumerate(LINKS)]
    check_links(r2['Header']['Conditions'],r3['Header']['Conditions'],links)
    check('Exact eight legacy R2/R3 visual condition matches',len(links)==8)
    slices,trials=trial_lists(r3,220)
    cache=load_v5(canonical/'r3NativeTrialMeans.mat')
    with (PRIOR/'january-linkage/januaryEmpiricalMatchedDifferences.csv').open(newline='') as f:
        oldrows=list(csv.DictReader(f))
    observations=[]
    for i,(o,b,v,c,t) in enumerate(LINKS):
        ids=cache[f'R3Condition{o}TrialIdentity']
        vals=cache[f'R3Condition{o}Projection'].ravel()
        check('Saved-valid cache identity c%d'%o,np.array_equal(ids,np.column_stack([np.full(len(slices[o]),o),slices[o],trials[o]])) and len(vals)==(9 if o==12 else 10))
        base=float(baseline[b-1].mean())
        check('Original R2 baseline c%d'%b,abs(base-float(oldrows[i]['EmpiricalBaseline']))<1e-16)
        observations.append(dict(TargetRunID='20240126R3',OptoCondition=o,R2Condition=b,VisualOrientation=v,Contrast=c,Target='T%d'%t,BaselineTrialCount=baseline[b-1].size,OptoTrialCount=vals.size,EmpiricalBaseline=base,EmpiricalOpto=float(vals.mean()),EmpiricalDelta=float(vals.mean()-base),R4EmpiricalDelta=float(oldrows[i]['EmpiricalDelta'])))
    for name in ['fitJanuaryNestedModels.m','bootstrapJanuaryNeuralDeltas.m','makeJanuaryNeuralEvaluator.m','observePhaseV1Population.m','buildPhaseV1Encoder.m']:
        folder='models/unifiedV1/neural/' if (REPO/'models/unifiedV1/neural'/name).exists() else 'models/unifiedV1/'
        path=folder+name
        committed=subprocess.check_output(['git','show','HEAD:'+path],cwd=REPO).decode().replace('\r\n','\n')
        check('Unchanged scientific core: '+name,(REPO/path).read_text()==committed)
        hashes[str(REPO/path)]=hash_file(REPO/path)
    for p in [canonical/'r3NativeTrialMeans.mat',canonical/'r3CanonicalProvenance.json',REPO/'models/unifiedV1/neural/prepareJanuaryR3LegacyFit.m',REPO/'models/unifiedV1/neural/validateJanuaryR3LegacyRefresh.m',REPO/'models/unifiedV1/neural/tests/testJanuaryR3LegacyRefresh.m',REPO/'models/unifiedV1/neural/runJanuaryNeuralFit.m',REPO/'models/unifiedV1/neural/plotJanuaryNeuralFit.m',r2path,REPO/'models/unifiedV1/neural/applyJanuaryObservationCalibration.m',Path(__file__)]:hashes[str(p)]=hash_file(p)
    report=dict(Status='PASS static/input provenance; MATLAB runtime pending',Question='What happens if R3 replaces R4 while the entire previously validated Cluster-1 calibration/fitting framework is held fixed?',ChecksPassed=len(checks),Checks=checks,SourceSHA256=hashes,LegacyPredictorCluster=1,VisualGain=float(q[0]),gOptoParameter='gOpto1',N0Parameters=n0.tolist(),Bounds=[[0,0],[float(q[7]),10]],Objective='Existing calibrated signed Gaussian residual quadratic; same signed SSE fallback when covariance gate fails',Replicates=5000,Seed=4172603,GridCount=25,Observations=observations,ParameterBootstrapAdded=False,NetObjectiveAdded=False,Cluster2CalibrationInferred=False,MATLABRuntimeValidated=False,FitExecuted=False,StateRole='Legacy Cluster-1-calibration R3 sensitivity states',CanonicalDonorEligible=False,CanonicalRefreshStatus='Proper Cluster-2 R3 refresh blocked by calibration provenance',PreferredState=None,DecoderFits=0,CheckpointCreated=False)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'r3LegacyRefreshStaticAudit.json').write_text(json.dumps(report,indent=2)+'\n')
    with (OUT/'r3LegacyRefreshInputComparison.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(observations[0]));w.writeheader();w.writerows(observations)
    print(json.dumps({k:report[k] for k in ['Status','ChecksPassed','MATLABRuntimeValidated','FitExecuted','PreferredState']}))
if __name__=='__main__':run()
