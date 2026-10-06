"""Fixed-fit influence of existing decoders. No optimization, CV or model change."""
import argparse
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
ROOT = REPO / 'outputs/unifiedV1Phase/common-reference-decoder-comparison'
FAMILIES = ['Columnar', 'FeatureSF', 'FeatureSFPhase']
SEED = 4172606
REPLICATES = 50000

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def apportioned_rows(observations, memberships):
    """Allocate each actual source likelihood once, equally over its memberships."""
    m = memberships.drop_duplicates(['Session', 'ObservationID']).copy()
    assert set(m.ObservationID) == set(observations.ObservationID)
    m['MembershipWeight'] = 1 / m.groupby('ObservationID').ObservationID.transform('size')
    m = m.merge(observations, on='ObservationID', validate='many_to_one', suffixes=('', '_Likelihood'))
    for field in ['DeltaFSPvsColumnar', 'DeltaFSPvsFeatureSF', 'TrialCount']:
        m['Allocated' + field] = m.MembershipWeight * m[field]
    return m

def deletion_delta(observations, memberships, sessions, field='DeltaFSPvsColumnar'):
    """Delete the UNION of actual source observations referenced by these blocks."""
    excluded = set(memberships.loc[memberships.Session.isin(sessions), 'ObservationID'])
    return float(observations.loc[~observations.ObservationID.isin(excluded), field].sum())

def bootstrap(values, groups, replicates, seed):
    """Stratified fixed-score resampling; refits and held-out claims are excluded."""
    rng = np.random.default_rng(seed)
    scores = np.zeros(replicates)
    for group in np.unique(groups):
        v = values[groups == group]
        scores += v[rng.integers(0, len(v), size=(replicates, len(v)))].sum(axis=1)
    return scores

def summarize(scores):
    return dict(Mean=float(scores.mean()), Percentile95=np.quantile(scores, [.025, .975]).tolist(),
                FractionPositive=float(np.mean(scores > 0)), Replicates=len(scores))

def run(mat_copy=None):
    out = ROOT / 'interpretation'; out.mkdir(exist_ok=True)
    fit = ROOT / 'fit'; ds = ROOT / 'dataset'; checks = []
    def check(name, ok):
        assert bool(ok), name
        checks.append(dict(Check=name, Passed=True))
    metrics = pd.read_csv(fit / 'modelComparison.csv').set_index('Decoder')
    p = pd.read_csv(fit / 'conditionPredictions.csv')
    members = pd.read_csv(ds / 'behaviorMemberships.csv')
    blocks = pd.read_csv(ds / 'behaviorBlocks.csv')
    check('Exactly three existing families', set(p.Decoder) == set(FAMILIES))
    check('Exactly three decoder and zero upstream fitted parameters',
          (metrics.DecoderParameterCount == 3).all() and (metrics.UpstreamFreeParameterCount == 0).all())
    check('No fitted noise boundary hits', not metrics[['NoiseBoundHit1','NoiseBoundHit2','NoiseBoundHit3']].to_numpy().any())
    check('All families use identical upstream hash', p.FrozenUpstreamSHA256.nunique() == 1 and
          p.FrozenUpstreamSHA256.iloc[0] == '2de9e0a08de5ac0325c2f96fbc4776d45ddf7daa4809a63d0e3566b9b5d1c465')
    check('No duplicate prediction observation within family', not p.duplicated(['Decoder','ObservationID']).any())
    wide = p.pivot(index='ObservationID', columns='Decoder', values='ObservationNLL')
    check('All families evaluate identical actual observations', wide.shape == (1188, 3) and wide.notna().all().all())
    base = p[p.Decoder == 'Columnar'].drop(columns=['Decoder','ObservationNLL','PredictedCorrectPercent',
          'PredictedChoice90Percent','ResidualCorrectPP']).copy()
    for fam in FAMILIES:
        rows = p[p.Decoder == fam]
        pc = rows.PredictedCorrectPercent.to_numpy() / 100
        nll = -rows.CorrectCount.to_numpy()*np.log(pc) - (rows.TrialCount-rows.CorrectCount).to_numpy()*np.log1p(-pc)
        check('Saved count likelihood reproduces ' + fam, np.allclose(nll, rows.ObservationNLL, atol=1e-10, rtol=1e-10))
        check('Full NLL equals unique row sum ' + fam, abs(rows.ObservationNLL.sum()-metrics.loc[fam,'NLL']) < 1e-8)
    base['DeltaFSPvsColumnar'] = base.ObservationID.map(wide.Columnar-wide.FeatureSFPhase)
    base['DeltaFSPvsFeatureSF'] = base.ObservationID.map(wide.FeatureSF-wide.FeatureSFPhase)
    base['Condition'] = np.where(base.Pattern == 'baseline', 'baseline', np.where(
        base.OptoOrientation == base.NominalVisualOrientation, 'congruent', 'incongruent'))
    # C0 grouping follows the existing nominal task labels; physical congruence is unavailable.
    base['ContrastRange'] = pd.cut(base.ContrastPercent, [-.01,0,10,20,40,100],
        labels=['C0','(0,10]','(10,20]','(20,40]','(40,100]']).astype(str)
    check('Every native contrast assigned', (base.ContrastRange != 'nan').all())
    base['SourceDate'] = base.TSSource.str.extract(r'Chip(\d{8})')[0]
    base['SourceMonth'] = base.SourceDate.str[:6]
    breakdown = []
    for dimensions, label in [(['Condition'],'condition'),(['PowerCluster'],'cluster'),
            (['PowerCluster','Condition'],'cluster_condition'),(['ContrastRange'],'contrast'),
            (['ContrastRange','Condition'],'contrast_condition'),(['PowerCluster','ContrastRange'],'cluster_contrast'),
            (['SourceMonth'],'actual_source_month'),(['PowerCluster','SourceMonth'],'cluster_source_month')]:
        for keys, rows in base.groupby(dimensions, sort=True):
            if not isinstance(keys,tuple): keys=(keys,)
            breakdown.append(dict(Partition=label,Group=' / '.join(map(str,keys)),
                Observations=len(rows),Trials=int(rows.TrialCount.sum()),
                DeltaFSPvsColumnar=float(rows.DeltaFSPvsColumnar.sum()),
                DeltaFSPvsFeatureSF=float(rows.DeltaFSPvsFeatureSF.sum())))
    pd.DataFrame(breakdown).to_csv(out/'nllBreakdown.csv',index=False)
    base.to_csv(out/'observationAdvantages.csv',index=False)
    m = apportioned_rows(base,members)
    check('Shared source allocation conserves NLL exactly',
          abs(m.AllocatedDeltaFSPvsColumnar.sum()-base.DeltaFSPvsColumnar.sum()) < 1e-9)
    check('Shared source allocation conserves trial count', abs(m.AllocatedTrialCount.sum()-11801) < 1e-8)
    b = m.groupby(['Session','PowerCluster'],as_index=False).agg(
        DeltaFSPvsColumnar=('AllocatedDeltaFSPvsColumnar','sum'),
        DeltaFSPvsFeatureSF=('AllocatedDeltaFSPvsFeatureSF','sum'),
        AllocatedTrials=('AllocatedTrialCount','sum'))
    check('Exactly 42 distinct block influence rows', len(b)==42 and b.Session.nunique()==42)
    check('Cluster9/17/16 influences', b.PowerCluster.value_counts().sort_index().tolist()==[9,17,16])
    b['Date']=b.Session.str[:8];b['Month']=b.Date.str[:6]
    total=float(base.DeltaFSPvsColumnar.sum())
    b['RemainingDeltaAfterFractionalDeletion']=total-b.DeltaFSPvsColumnar
    b['RemainingDeltaAfterSourceUnionDeletion']=[deletion_delta(base,members,[s]) for s in b.Session]
    b.sort_values('DeltaFSPvsColumnar',ascending=False).to_csv(out/'blockInfluence.csv',index=False)
    dates=b.groupby('Date',as_index=False).agg(Blocks=('Session','size'),
        DeltaFSPvsColumnar=('DeltaFSPvsColumnar','sum'),DeltaFSPvsFeatureSF=('DeltaFSPvsFeatureSF','sum'))
    dates['RemainingDeltaAfterSourceUnionDeletion']=[deletion_delta(base,members,b.loc[b.Date==d,'Session']) for d in dates.Date]
    dates.to_csv(out/'dateInfluence.csv',index=False)
    months=b.groupby('Month',as_index=False).agg(Blocks=('Session','size'),
        DeltaFSPvsColumnar=('DeltaFSPvsColumnar','sum'),DeltaFSPvsFeatureSF=('DeltaFSPvsFeatureSF','sum'))
    months['RemainingDeltaAfterSourceUnionDeletion']=[deletion_delta(base,members,b.loc[b.Month==d,'Session']) for d in months.Month]
    months.to_csv(out/'monthInfluence.csv',index=False)
    samples=[];boot={}
    for field in ['DeltaFSPvsColumnar','DeltaFSPvsFeatureSF']:
        scores=bootstrap(b[field].to_numpy(),b.PowerCluster.to_numpy(),REPLICATES,SEED)
        key='StratifiedBlocks_'+field;boot[key]=summarize(scores)
        samples.append(pd.DataFrame(dict(Method=key,Replicate=np.arange(REPLICATES),DeltaNLL=scores)))
        scores=bootstrap(dates[field].to_numpy(),np.zeros(len(dates)),REPLICATES,SEED+1)
        key='Dates_'+field;boot[key]=summarize(scores)
        samples.append(pd.DataFrame(dict(Method=key,Replicate=np.arange(REPLICATES),DeltaNLL=scores)))
    # Cluster-specific block stability uses the original unique likelihood ownership,
    # NOT the descriptive cluster membership of shared baselines.
    cluster=[]
    for c in [1,2,3]:
        obs=base[base.PowerCluster==c]
        cm=members[(members.PowerCluster==c) & members.ObservationID.isin(obs.ObservationID)].drop_duplicates(['Session','ObservationID']).copy()
        cm['AllocatedDelta']=cm.ObservationID.map(obs.set_index('ObservationID').DeltaFSPvsColumnar)/cm.groupby('ObservationID').ObservationID.transform('size')
        cb=cm.groupby('Session').AllocatedDelta.sum().reindex(b.loc[b.PowerCluster==c,'Session'],fill_value=0)
        fixed=float(obs.loc[~obs.ObservationID.isin(cm.ObservationID),'DeltaFSPvsColumnar'].sum())
        check('Cluster score allocation conserves likelihood '+str(c),abs(cb.sum()+fixed-obs.DeltaFSPvsColumnar.sum())<1e-9)
        score=bootstrap(cb.to_numpy(),np.zeros(len(cb)),REPLICATES,SEED+c+1)+fixed
        deletions=[deletion_delta(obs,members,[s]) for s in b.loc[b.PowerCluster==c,'Session']]
        cluster.append(dict(PowerCluster=c,DeltaNLL=float(obs.DeltaFSPvsColumnar.sum()),
            MinRemainingSourceUnionDeletion=min(deletions),MaxRemainingSourceUnionDeletion=max(deletions),
            PositiveMembershipBlocks=int((cb>0).sum()),MembershipBlocks=len(cb),FixedSharedBaselineDelta=fixed,Bootstrap=summarize(score)))
    top=b.nlargest(2,'DeltaFSPvsColumnar');pair=deletion_delta(base,members,top.Session)
    pairwise=[]
    for i in range(len(b)):
        for j in range(i+1,len(b)):
            pairwise.append(dict(Block1=b.Session.iloc[i],Block2=b.Session.iloc[j],
                RemainingDeltaFractional=total-b.DeltaFSPvsColumnar.iloc[i]-b.DeltaFSPvsColumnar.iloc[j]))
    pd.DataFrame(pairwise).to_csv(out/'pairDeletionInfluence.csv',index=False)
    pd.concat(samples).to_csv(out/'fixedFitResampling.csv',index=False)
    sys.path.insert(0,str(REPO/'models/unifiedV1/neural'))
    from januarySavedArchive import Archive,chars
    from januaryNeuralBehavioralBridge import HDF
    mat=Path(mat_copy) if mat_copy else fit/'decoderComparison.mat'
    check('Read-only MAT copy exactly matches original',sha(mat)==sha(fit/'decoderComparison.mat'))
    with Archive(mat,HDF) as a:
        check('Completed MATLAB milestone',chars(a.get('/result/Status')).startswith('Runtime comparison complete'))
        check('Actual saved eight runtime tests passed',a.get('/result/RuntimeValidation/TestsPassed').item()==a.get('/result/RuntimeValidation/TestsTotal').item()==8)
        version=chars(a.get('/result/RuntimeValidation/MATLABVersion'))
        q=a.get('/result/FrozenUpstream/FullFrozenParameters').ravel()
        check('Exact common Cluster2 donor',np.array_equal(q[[1,7,9]],[.0284914350460654,1.0436616252684185,6.136021842679357]))
        for i,fam in enumerate(FAMILIES):
            path=a.ref_path('/result/Fits',i)
            check('MAT family order '+fam,chars(a.get(path+'/Decoder'))==fam)
            check('MAT equals CSV NLL '+fam,abs(a.get(path+'/NLL').item()-metrics.loc[fam,'NLL'])<1e-8)
            check('MAT full frozen vector identical '+fam,np.array_equal(q,a.get(path+'/FrozenUpstream/FullFrozenParameters').ravel()))
            check('MAT noise equals CSV '+fam,np.allclose(a.get(path+'/sigmaRel').ravel(),metrics.loc[fam,['sigmaRel1','sigmaRel2','sigmaRel3']].to_numpy(float),rtol=1e-13))
    hashes=pd.read_csv(fit/'sourceCodeHashes.csv')
    for row in hashes.itertuples():
        name=Path(row.Path.replace('\\','/')).name
        path=REPO/'models/unifiedV1'/name
        if not path.exists():path=REPO/'models/unifiedV1/decoderComparison'/name
        check('Exact runtime source unchanged '+name,sha(path)==row.SHA256)
    for name in ['psychometricCurves','cluster2OrientationTargets','powerGeneralization','residualDiagnostics','modelComparison']:
        check('Completed figure pair '+name,all((fit/(name+suffix)).stat().st_size>1000 for suffix in ['.png','.svg']))
    inputs={str(path.relative_to(REPO)):sha(path) for path in list(fit.iterdir()) if path.is_file()}
    for path in ds.iterdir():
        if path.is_file():inputs[str(path.relative_to(REPO))]=sha(path)
    inputs[str(Path(__file__).relative_to(REPO))]=sha(__file__)
    report=dict(Status='PASS completed-runtime provenance and fixed-fit interpretation',ChecksPassed=len(checks),Checks=checks,
        MATLABVersion=version,DeltaNLL=total,DeltaConditionalAIC=2*total,DeltaNLLPerTrial=total/11801,
        RMSEImprovement=float(metrics.loc['Columnar','CountWeightedRMSE']-metrics.loc['FeatureSFPhase','CountWeightedRMSE']),
        PositiveBlocks=int((b.DeltaFSPvsColumnar>0).sum()),Blocks=42,PositiveDates=int((dates.DeltaFSPvsColumnar>0).sum()),Dates=len(dates),
        SingleFractionalDeletionRange=[float(b.RemainingDeltaAfterFractionalDeletion.min()),float(b.RemainingDeltaAfterFractionalDeletion.max())],
        SingleSourceUnionDeletionRange=[float(b.RemainingDeltaAfterSourceUnionDeletion.min()),float(b.RemainingDeltaAfterSourceUnionDeletion.max())],
        DateSourceUnionDeletionRange=[float(dates.RemainingDeltaAfterSourceUnionDeletion.min()),float(dates.RemainingDeltaAfterSourceUnionDeletion.max())],
        TopTwoBlocks=top[['Session','DeltaFSPvsColumnar']].to_dict('records'),
        RemainingAfterTopTwoFractional=float(total-top.DeltaFSPvsColumnar.sum()),RemainingAfterTopTwoSourceUnion=pair,
        PairFractionalDeletionsReversingPreference=int(sum(r['RemainingDeltaFractional']<0 for r in pairwise)),
        Bootstrap=boot,ClusterStability=cluster,Seed=SEED,Replicates=REPLICATES,
        Method='Fixed fitted noise/upstream; no refit, no CV. Each shared source is split equally across memberships for additive block/date resampling. Union deletion removes each affected actual observation once. Original power ownership preserved for all NLL partitions.',
        ResamplingLimit='Conditional descriptive stability intervals, not calibrated population confidence or posterior probabilities; shared baselines induce dependencies. Date resampling and exact source-union deletions supplement block resampling. Historical upstream was trained on overlapping behavior.',
        Winner='FeatureSFPhase best full-data conditional score; robust superiority over Columnar not established' if boot['StratifiedBlocks_DeltaFSPvsColumnar']['Percentile95'][0]<=0 else 'FeatureSFPhase conditional robust advantage',
        UpstreamFrozen='YES; no model/upstream modification',SourceSHA256=inputs)
    (out/'interpretationProvenance.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:report[k] for k in ['Status','ChecksPassed','DeltaNLL','PositiveBlocks','SingleSourceUnionDeletionRange','TopTwoBlocks','RemainingAfterTopTwoSourceUnion','Bootstrap','ClusterStability','Winner']},indent=2),flush=True)
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--mat-copy');args=parser.parse_args();run(args.mat_copy)
