"""Audit canonical Cluster-2 calibration eligibility. Never fit or transport.
Reads named accepted results; preserves the historical affine coefficients.
"""
import csv,json
from pathlib import Path
import numpy as np
from januarySavedArchive import Archive
from januaryNeuralBehavioralBridge import HDF
from januaryNativeOptoDecomposition import hash_file

REPO=Path(__file__).resolve().parents[3]
CAL=Path('C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-calibrated-opto/januaryCalibratedOpto.mat')
FIT=Path('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat')
PRIOR=REPO/'outputs/unifiedV1Phase/held-out-calibration-transport'
OUT=REPO/'outputs/unifiedV1Phase/r3-cluster2-calibration-gate'

def rows(path):
    with Path(path).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))

def run():
    checks=[]
    def check(name,passed):
        assert passed,name
        checks.append(dict(Check=name,Passed=True))
    prior=json.loads((PRIOR/'calibrationProvenance.json').read_text())
    check('Exact calibration MAT hash matches validated provenance',hash_file(CAL)==prior['SourceSHA256'][str(CAL)])
    check('Exact old neural-fit MAT hash remains unchanged',hash_file(FIT)=='a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f')
    with Archive(CAL,HDF) as f:
        cluster=int(f.get('/result/CheckpointContext/ClusterID').item())
        gain=float(f.get('/result/FrozenParameterSource/Parameters/visualGain').item())
        qcal=f.get('/result/FrozenParameterSource/FullFrozenParameters').ravel()
        a=float(f.get('/result/Calibration/Intercept').item());b=float(f.get('/result/Calibration/Slope').item())
    with Archive(FIT,HDF) as f:
        q=f.get('/result/FrozenFullParameters').ravel()
        qdonor=f.get('/result/FrozenContext/FrozenDonor/FullFrozenParameters').ravel()
        n0=f.get('/result/Fit/N0Parameters').ravel()
        fraction=float(f.get('/result/FrozenContext/FrozenDonor/FComplex').item())
    check('Calibration and old Reference full parameter donors agree exactly',np.array_equal(qcal,q) and np.array_equal(q,qdonor))
    check('Saved original N0 agrees with recorded reference parameters',n0.tolist()==[0.05926234438084618,6.136021842679357])
    check('Calibration explicitly used Cluster1 visual gain',cluster==1 and gain==q[0])
    check('Requested Cluster2 gain differs from calibration predictor state',q[1]==0.0284914350460654 and q[1]!=gain)
    check('Saved Cluster2 opto parameter and fraction agree',q[7]==1.0436616252684185 and fraction==.7)
    check('Existing affine coefficients are unchanged',a==prior['Intercept'] and b==prior['Slope'])
    rr=rows(PRIOR/'baselineFrozenTransport.csv')
    cluster1=[r for r in rr if int(r['ModelPowerCluster'])==1]
    cluster2=[r for r in rr if int(r['ModelPowerCluster'])==2]
    check('Transport diagnostics preserve 11 identical R2 condition identities',
          len(cluster1)==len(cluster2)==11 and all(x['SavedConditionIndex']==y['SavedConditionIndex'] and float(x['Empirical'])==float(y['Empirical']) for x,y in zip(cluster1,cluster2)))
    check('Saved prior Cluster2 predictions are explicitly old affine transport',
          all(abs(float(r['CalibratedFrozenPrediction'])-(a+b*float(r['ModelRaw'])))<1e-14 for r in cluster2))
    check('No independent net calibration is present in accepted provenance',prior['NetCalibration'] is False)
    rmse=lambda rr:float(np.sqrt(np.mean([(float(r['Empirical'])-float(r['CalibratedFrozenPrediction']))**2 for r in rr])))
    sources=[CAL,FIT,PRIOR/'calibrationProvenance.json',PRIOR/'baselineFrozenTransport.csv',
      REPO/'models/unifiedV1/neural/runJanuaryCalibratedOpto.m',
      REPO/'models/unifiedV1/neural/calibrateJanuaryObservation.m',
      REPO/'models/unifiedV1/neural/loadJanuaryPhaseV1Checkpoint.m',
      REPO/'models/unifiedV1/neural/makeJanuaryNeuralEvaluator.m',
      REPO/'models/unifiedV1/neural/runJanuaryNeuralFit.m',
      REPO/'models/unifiedV1/neural/fitJanuaryNestedModels.m',
      REPO/'models/unifiedV1/neural/bootstrapJanuaryNeuralDeltas.m',
      REPO/'models/unifiedV1/phaseV1FitJob.m',REPO/'models/unifiedV1/phaseV1Config.m',Path(__file__)]
    report=dict(CalibrationGate='B',Status='No admissible existing refresh objective after signed-calibration gate',
      CalibrationGeneration=dict(ResultFile=str(CAL),SavedClusterField='result.CheckpointContext.ClusterID',Cluster=cluster,
        SavedGainField='result.FrozenParameterSource.Parameters.visualGain',VisualGain=gain,
        Intercept=a,Slope=b,ModelPredictionPath='runJanuaryCalibratedOpto: context.Cases(1) -> observePhaseV1Population(no opto) -> calibrateJanuaryObservation',
        TrainingRun='20240126R2 only;11 conditions; no R3 calibration inputs'),
      RequestedCluster2Reference=dict(ResultFile=str(FIT),SavedField='result.FrozenFullParameters',
        FComplex=fraction,VisualGain=float(q[1]),VisualGainIndexMATLAB=2,gOpto2=float(q[7]),GOptoIndexMATLAB=8,
        EtaNorm=float(q[9]),EtaNormIndexMATLAB=10,FullReferenceParameters=q.tolist()),
      ProspectiveExistingBounds=dict(gOpto2=[float(q[6]),float(q[8])],etaNorm=[0,10],
        Interpretation='Inherited g1<=g2<=g3 with g1/g3 frozen, intersect saved production [0,1000]; not a fitted search domain result'),
      ExistingSignedObjective='sum((L\\(b*(modelOpto-modelBaseline)-empiricalSignedDelta)).^2), with bootstrap covariance L when stable; ordinary signed SSE fallback otherwise',
      SignedObjectiveAdmissible=False,ValidatedCluster2R2CalibrationFound=False,
      CalibrationPathSearchScope='Known accepted calibration/transport results and all neural MATLAB calibration callers; Jan31 gate not rerun',
      ExistingCalibrationIndependentNumericObjectiveFound=False,
      NetAttenuationUse='Calibration-independent empirical sign/relative diagnostic only; raw model net magnitude cannot be scored against dF/F',
      PriorSameR2RMSE=dict(Cluster1Original=rmse(cluster1),Cluster2UnvalidatedTransport=rmse(cluster2)),
      FourStateRefresh=dict(Reference='Existing exact Cluster2 reference recorded; not newly fitted',OptoGainOnly='not run',NormalizationOnly='not run',Joint='not run'),
      PreferredFrozenState=None,NewStateMetrics=None,NewStateIdentifiability='Unavailable: no admitted parameter-selection objective',
      NewFits=0,CalibrationRefits=0,DecoderFits=0,NewObjectives=0,NewMechanisms=0,ArchitectureChanged=False,
      UpstreamArchitectureDecision='Remain provisionally frozen; calibration uncertainty supplies no architecture-reopening evidence',
      ChecksPassed=len(checks),Failures=0,Checks=checks,SourcesSHA256={str(p):hash_file(p) for p in sources})
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'calibrationGate.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    state_rows=[dict(State='Reference',gOpto2=float(q[7]),etaNorm=float(q[9]),FreeParameterCount=0,Status='Existing reference only; not selected',Objective='',FitMetric='',Identifiability='Not newly evaluated'),
      dict(State='Opto-gain-only',gOpto2='',etaNorm=float(q[9]),FreeParameterCount=1,Status='Not fitted: calibration gateB',Objective='',FitMetric='',Identifiability='Unavailable'),
      dict(State='Normalization-only',gOpto2=float(q[7]),etaNorm='',FreeParameterCount=1,Status='Not fitted: calibration gateB',Objective='',FitMetric='',Identifiability='Unavailable'),
      dict(State='Joint opto+normalization',gOpto2='',etaNorm='',FreeParameterCount=2,Status='Not fitted: calibration gateB',Objective='',FitMetric='',Identifiability='Unavailable')]
    with (OUT/'fourStateStatus.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(state_rows[0]));w.writeheader();w.writerows(state_rows)
    print(json.dumps(dict(Gate='B',ChecksPassed=len(checks),Failures=0,Cluster2VisualGain=float(q[1]),gOpto2=float(q[7]),etaNorm=float(q[9]),SignedObjectiveAvailable=False,Fits=0,PreferredState=None)))

if __name__=='__main__':run()
