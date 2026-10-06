"""Close accepted interactive R3 sensitivity results without rerunning MATLAB."""
import csv,json
from pathlib import Path
import numpy as np
from januarySavedArchive import Archive,chars
from januaryNeuralBehavioralBridge import HDF
from januaryNativeOptoDecomposition import hash_file
REPO=Path(__file__).resolve().parents[3]
OUT=REPO/'outputs/unifiedV1Phase/r3-legacy-calibration-sensitivity'
def run():
    checks=[]
    def check(name,ok):
        assert ok,name
        checks.append(dict(Check=name,Passed=True))
    with (OUT/'januaryNeuralFitMetrics.csv').open(newline='') as f:metrics=list(csv.DictReader(f))
    with (OUT/'r3VersusR4FitMetrics.csv').open(newline='') as f:comparison=list(csv.DictReader(f))
    with Archive(OUT/'januaryNeuralFit.mat',HDF) as a:
        check('Actual saved state is supplementary/ineligible',a.get('/result/CanonicalDonorEligible').item()==0 and chars(a.get('/result/StateRole'))=='Legacy Cluster-1-calibration R3 sensitivity states')
        check('Actual target is R3',chars(a.get('/result/TargetRunID'))=='20240126R3')
        check('Actual accepted MATLAB tests pass',a.get('/result/RuntimeValidation/TestsPassed').item()==a.get('/result/RuntimeValidation/TestsTotal').item()==4 and a.get('/result/RuntimeValidation/ProvenanceChecksPassed').item()==1)
        check('Original Gaussian objective gate passes',a.get('/result/Bootstrap/UseUncertaintyWeighting').item()==1)
        params=[a.ref('/result/Fit/Models/Parameters',i).ravel().tolist() for i in range(4)]
        check('Exact N0 preserved',params[0]==[.05926234438084618,6.136021842679357])
        check('Original bounds preserved',np.array_equal(a.get('/result/Fit/Bounds'),[[0,0],[1.0436616252684185,10]]))
        for i,row in enumerate(metrics):
            check('MAT/CSV state agrees '+row['Model'],abs(params[i][0]-float(row['gOpto1']))<1e-14 and abs(params[i][1]-float(row['etaNorm']))<1e-13 and row['StateRole']=='Legacy Cluster-1-calibration R3 sensitivity states')
        idinfo={k:a.get('/result/Identifiability/'+k).tolist() for k in ['GainRange','EtaRange','JacobianCondition','SensitivityCosine']}
        check('Eta profile spans original domain',np.array_equal(a.get('/result/Identifiability/EtaRange'),[[0,10]]))
        check('Gain-only explains nearly all improvement',float(metrics[1]['Objective'])-float(metrics[3]['Objective'])<.01 and float(metrics[1]['Objective'])<7.1)
        check('Old R4 gain/joint fail on R3',float(comparison[1]['R4StateOnR3Objective'])>500 and float(comparison[3]['R4StateOnR3Objective'])>500)
        boot={k:a.get('/result/Bootstrap/'+k).item() for k in ['Replicates','Seed','CovarianceConditionNumber','HalfCovarianceDifference']}
        version=chars(a.get('/result/RuntimeValidation/MATLABVersion'))
    with (OUT/'r3RefreshSourceHashes.csv').open(newline='') as f:
        for row in csv.DictReader(f):check('Saved source unchanged '+Path(row['Path']).name,hash_file(row['Path'])==row['SHA256'])
    hashes={str(p.relative_to(REPO)):hash_file(p) for p in sorted(OUT.iterdir()) if p.is_file() and p.name!='sensitivityClosure.json'}
    report=dict(Status='PASS accepted supplementary result closure',ChecksPassed=len(checks),Checks=checks,MATLABVersion=version,RuntimeTestsPassed=4,Parameters=params,Metrics=metrics,HistoricalComparison=comparison,Bootstrap=boot,Identifiability=idinfo,StateRole='Legacy Cluster-1-calibration R3 sensitivity states',CanonicalDonorEligible=False,CanonicalResult='Proper Cluster-2 R3 refresh blocked by calibration provenance',SupplementaryPreference='Gain-only: joint improvement0.00764067 is negligible and eta remains unidentified',UpstreamArchitecture='Remain provisionally frozen; no new mechanism justified',ParameterBootstrap='Not part of existing framework; descriptive profiles and conditional empirical-trial bootstrap only',SourceSHA256=hashes)
    (OUT/'sensitivityClosure.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(Status=report['Status'],ChecksPassed=len(checks),RuntimeTestsPassed=4,CanonicalDonorEligible=False)))
    return report
if __name__=='__main__':run()
