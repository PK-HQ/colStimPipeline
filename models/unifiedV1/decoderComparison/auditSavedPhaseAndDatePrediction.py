"""C0 phase identity + conditional date CV using accepted SAVED decision values only."""
import argparse, hashlib, json, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
REPO=Path(__file__).resolve().parents[3]
ROOT=REPO/'outputs/unifiedV1Phase/common-reference-decoder-comparison'
FAMILIES=('Columnar','FeatureSFPhase')
UPSTREAM='2de9e0a08de5ac0325c2f96fbc4776d45ddf7daa4809a63d0e3566b9b5d1c465'
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def probability(dv,sigma):
    z=-np.asarray(dv)/np.asarray(sigma)/math.sqrt(2)
    p=np.fromiter((.5*math.erfc(float(x)) for x in z.ravel()),float,count=z.size)
    return np.clip(p.reshape(z.shape),1e-10,1-1e-10)
def row_nll(dv,k,n,sigma):
    p=probability(dv,sigma)
    return -np.asarray(k)*np.log(p)-(np.asarray(n)-k)*np.log1p(-p)
def golden(fun,lo,hi):
    ratio=(math.sqrt(5)-1)/2
    a=hi-ratio*(hi-lo); b=lo+ratio*(hi-lo); fa=fun(a); fb=fun(b)
    for _ in range(150):
        if hi-lo<=1e-8: break
        if fa<=fb:
            hi,b,fb=b,a,fa; a=hi-ratio*(hi-lo); fa=fun(a)
        else:
            lo,a,fa=a,b,fb; b=lo+ratio*(hi-lo); fb=fun(b)
    return (a,fa) if fa<=fb else (b,fb)
def fit_noise(dv,k,n,cluster,canonical):
    dv,k,n,cluster=map(np.asarray,(dv,k,n,cluster))
    assert np.all(np.isfinite(dv)) and canonical>0
    assert np.all(n>0) and np.all((k>=0)&(k<=n)) and set(cluster)=={1,2,3}
    grid=np.linspace(math.log(.01),math.log(100),101); sigma=[]; scores=[]; hits=[]
    for c in (1,2,3):
        use=cluster==c
        fun=lambda x: float(row_nll(dv[use],k[use],n[use],math.exp(x)*canonical).sum())
        values=np.array([fun(x) for x in grid]); where=int(values.argmin())
        chosen,best=grid[where],values[where]
        basins=np.where((values[1:-1]<=values[:-2])&(values[1:-1]<=values[2:]))[0]+1
        for j in sorted(set([where]+basins.tolist())):
            x,value=golden(fun,grid[max(0,j-1)],grid[min(100,j+1)])
            if value<best: chosen,best=x,value
        sigma.append(math.exp(chosen)); scores.append(float(best))
        hits.append(bool(min(abs(chosen-grid[0]),abs(chosen-grid[-1]))<1e-5))
    return np.array(sigma),float(sum(scores)),hits

def fold_masks(obs,members,sessions,source_date=None):
    ids=set(members.loc[members.Session.isin(sessions),'ObservationID'])
    test=obs.SourceDate.eq(source_date).to_numpy() if source_date else obs.ObservationID.isin(ids).to_numpy()
    purge=obs.ObservationID.isin(ids).to_numpy()|test; train=~purge
    assert not np.any(train&test) and not set(obs.loc[train,'ObservationID'])&ids
    return train,test,purge&~test

def partitions(rows,fields,members):
    result=[]
    dims=[('overall',[]),('contrast',['ContrastRange']),('condition',['Condition']),
        ('contrast_condition',['ContrastRange','Condition']),('cluster',['PowerCluster']),
        ('cluster_contrast_condition',['PowerCluster','ContrastRange','Condition']),
        ('source_date',['SourceDate']),('date_cluster',['SourceDate','PowerCluster']),
        ('date_cluster_contrast_condition',['SourceDate','PowerCluster','ContrastRange','Condition'])]
    def append(label,key,g):
        if not isinstance(key,tuple): key=(key,)
        r=dict(Partition=label,Group=' / '.join(map(str,key)) or 'all',Observations=len(g),Trials=float(g.TrialCount.sum()))
        r.update({v:float(g[v].sum()) for v in fields}); result.append(r)
    for label,d in dims:
        for key,g in (rows.groupby(d,sort=True) if d else [((),rows)]): append(label,key,g)
    m=members.drop_duplicates(['Session','ObservationID']).copy()
    m['Weight']=1/m.groupby('ObservationID').ObservationID.transform('size')
    j=m[['Session','ObservationID','Weight']].merge(rows,on='ObservationID',validate='many_to_one')
    for field in ['TrialCount']+fields: j[field]*=j.Weight
    for d,label in [(['Session'],'block_allocated'),(['Session','ContrastRange','Condition'],'block_contrast_condition_allocated')]:
        for key,g in j.groupby(d,sort=True): append(label,key,g)
    return pd.DataFrame(result)

def run(mat_path,out,secondary_blocks=False):
    sys.path.insert(0,str(REPO/'models/unifiedV1/neural'))
    from januarySavedArchive import Archive,chars
    from januaryNeuralBehavioralBridge import HDF
    out=Path(out); assert not (out/'validation.json').exists(),'Preserve completed outputs'
    out.mkdir(parents=True,exist_ok=True); fit=ROOT/'fit'; ds=ROOT/'dataset'; checks=[]
    def check(name,ok):
        assert bool(ok),name
        checks.append(dict(Check=name,Passed=True))
    inputs=[fit/'decoderComparison.mat',fit/'conditionPredictions.csv',fit/'modelComparison.csv',ds/'behaviorObservations.csv',ds/'behaviorMemberships.csv',ds/'behaviorBlocks.csv']
    before={str(p.relative_to(REPO)):sha(p) for p in inputs}
    check('Read-only MAT copy exact',sha(mat_path)==before[str((fit/'decoderComparison.mat').relative_to(REPO))])
    obs=pd.read_csv(ds/'behaviorObservations.csv'); members=pd.read_csv(ds/'behaviorMemberships.csv'); blocks=pd.read_csv(ds/'behaviorBlocks.csv')
    pred=pd.read_csv(fit/'conditionPredictions.csv'); metrics=pd.read_csv(fit/'modelComparison.csv').set_index('Decoder')
    obs['SourceDate']=obs.TSSource.str.extract(r'Chip(\d{8})')[0]
    check('1188 unique observations / 11801 choices',len(obs)==1188 and obs.ObservationID.is_unique and obs.TrialCount.sum()==11801)
    check('21 actual source dates',obs.SourceDate.notna().all() and obs.SourceDate.nunique()==21)
    j=members.merge(obs[['ObservationID','SourceDate']],on='ObservationID',validate='many_to_one')
    check('No cross-date shared baseline',j.Session.str[:8].eq(j.SourceDate).all())
    obs['Condition']=np.where(obs.Pattern.eq('baseline'),'baseline',np.where(obs.OptoOrientation.eq(obs.NominalVisualOrientation),'congruent','incongruent'))
    obs['ContrastRange']=np.select([obs.ContrastPercent.eq(0),obs.ContrastPercent.le(10),obs.ContrastPercent.le(20)],['C0','(0,10]','(10,20]'],default='>20')
    check('C0 no physical visual orientation',obs.loc[obs.ContrastPercent.eq(0),'PhysicalVisualOrientation'].isna().all())
    dv={}; canonical={}; raw={}
    with Archive(mat_path,HDF) as a:
        check('Exact common upstream',chars(a.get('/result/FrozenUpstream/UpstreamStateSHA256'))==UPSTREAM)
        f=float(a.get('/result/FrozenUpstream/FComplex').item()); check('fComplex .70',f==.7)
        for i,family in enumerate(('Columnar','FeatureSF','FeatureSFPhase')):
            p=a.ref_path('/result/Fits',i); check('Saved family '+family,chars(a.get(p+'/Decoder'))==family)
            dv[family]=a.get(p+'/SignedDV').ravel(); canonical[family]=float(a.get(p+'/canonicalVisualDV').item()); raw[family]=a.get(p+'/sigmaRaw').ravel()
            score=row_nll(dv[family],obs.CorrectCount,obs.TrialCount,raw[family][obs.PowerCluster.to_numpy()-1])
            saved=pred[pred.Decoder.eq(family)].set_index('ObservationID').loc[obs.ObservationID]
            check('Saved row likelihood '+family,np.allclose(score,saved.ObservationNLL,atol=2e-10,rtol=1e-11))
            check('Saved total likelihood '+family,abs(score.sum()-metrics.loc[family,'NLL'])<1e-8)
    # No upstream recomputation: exact a=0 mass algebra from saved FSP decisions.
    c0=obs[obs.ContrastPercent.eq(0)].copy(); ix=c0.index.to_numpy(); mass=f+(1-f)/4
    c0['C']=dv['FeatureSFPhase'][ix]*f/mass
    for s in ('S0','S90','S180','S270'): c0[s]=dv['FeatureSFPhase'][ix]*((1-f)/4)/mass
    c0['Savg']=c0[['S0','S90','S180','S270']].mean(axis=1)
    check('C0 independently saved FeatureSF mass identity',np.allclose(dv['FeatureSF'][ix]*mass,dv['FeatureSFPhase'][ix],atol=2e-14,rtol=2e-12))
    noise=raw['FeatureSFPhase'][c0.PowerCluster.to_numpy()-1]
    for s in ('S0','S90','S180','S270','Savg'):
        c0[s+'PlusC']=c0[s]+c0.C
        c0[s+'NLL']=row_nll(c0[s+'PlusC'],c0.CorrectCount,c0.TrialCount,noise)
    check('All C0 phase controls exactly identical',all(np.array_equal(c0.S0NLL,c0[s+'NLL']) for s in ('S90','S180','S270','Savg')))
    for family in ('Columnar','FeatureSF'):
        c0[family+'NLL']=row_nll(dv[family][ix],c0.CorrectCount,c0.TrialCount,raw[family][c0.PowerCluster.to_numpy()-1])
        c0['DeltaFSPvs'+family]=c0[family+'NLL']-c0.S0NLL
    c0.to_csv(out/'c0PhaseContributions.csv',index=False)
    fields=[s+'NLL' for s in ('S0','S90','S180','S270','Savg')]+['DeltaFSPvsColumnar','DeltaFSPvsFeatureSF']
    partitions(c0,fields,members).to_csv(out/'c0PhasePartitions.csv',index=False)
    phase=dict(Status='BLOCKED full nonzero-contrast no-recompute audit; exact C0 identity completed',Reason='Known accepted archives lack phase-resolved tensors; user confirms no persisted tensor file; computer-use initialization timed out twice, so resident workspace tensors remain unverified.',
        Controls='Diagnostic permutations and Savg+C only; zero fits; unchanged FSP sigmaRaw and canonicalVisualDV.',C0='a=0 removes phase visual terms; opto drive and denominators are phase-independent, so S0=S90=S180=S270=Savg exactly.',
        C0Contributions='C=f/(f+(1-f)/4)*savedFSPDV; each S=((1-f)/4)/(f+(1-f)/4)*savedFSPDV, including opto contribution.',
        Interpretation='C0 cannot support phase0 selectivity in this implementation. FSP-vs-FeatureSF C0 differences reflect mass/relative complex weighting and separately fitted historical noise.',
        PrimaryCluster=2,FrozenNoiseRaw=raw['FeatureSFPhase'].tolist(),C0Observations=len(c0),C0Trials=int(c0.TrialCount.sum()),
        RequiredNextInput='Already-resident/persisted four-phase response tensors. Do not regenerate upstream; other contrast controls unavailable.')
    (out/'phaseAuditStatus.json').write_text(json.dumps(phase,indent=2)+'\n')
    replay=[]
    for family in FAMILIES:
        sigma,value,hits=fit_noise(dv[family],obs.CorrectCount,obs.TrialCount,obs.PowerCluster,canonical[family])
        check('Optimizer reproduces accepted MATLAB NLL '+family,abs(value-metrics.loc[family,'NLL'])<1e-7)
        check('Optimizer reproduces accepted MATLAB parameters '+family,np.allclose(sigma,metrics.loc[family,['sigmaRel1','sigmaRel2','sigmaRel3']].to_numpy(float),atol=1e-7,rtol=2e-6))
        replay.append(dict(Decoder=family,NLL=value,sigmaRel=sigma.tolist(),BoundHits=hits))
    fold_rows=[]; held_rows=[]
    for date in sorted(obs.SourceDate.unique()):
        sessions=blocks.loc[blocks.Session.str[:8].eq(date),'Session']; train,test,extra=fold_masks(obs,members,sessions,date)
        r=dict(Date=date,TrainObservations=int(train.sum()),TrainTrials=int(obs.loc[train,'TrialCount'].sum()),HeldObservations=int(test.sum()),HeldTrials=int(obs.loc[test,'TrialCount'].sum()),ExtraPurged=int(extra.sum()))
        held=obs[test].copy(); held['FoldDate']=date
        for family in FAMILIES:
            sigma,value,hits=fit_noise(dv[family][train],obs.CorrectCount[train],obs.TrialCount[train],obs.PowerCluster[train],canonical[family])
            score=row_nll(dv[family][test],held.CorrectCount,held.TrialCount,sigma[held.PowerCluster.to_numpy()-1]*canonical[family])
            r[family+'NLL']=float(score.sum()); r[family+'TrainingNLL']=value; r[family+'BoundHits']=json.dumps(hits)
            for c in (1,2,3): r[family+'SigmaRel'+str(c)]=float(sigma[c-1])
            held[family+'NLL']=score
        held['DeltaNLL']=held.ColumnarNLL-held.FeatureSFPhaseNLL; r['DeltaNLL']=float(held.DeltaNLL.sum())
        r['Winner']='FeatureSFPhase' if r['DeltaNLL']>0 else 'Columnar' if r['DeltaNLL']<0 else 'tie'
        fold_rows.append(r); held_rows.append(held)
    folds=pd.DataFrame(fold_rows); held=pd.concat(held_rows,ignore_index=True)
    check('Date folds score each observation exactly once',len(held)==len(obs) and held.ObservationID.is_unique and set(held.ObservationID)==set(obs.ObservationID))
    check('Date folds score all 11801 trials',held.TrialCount.sum()==11801)
    check('Fold likelihood conservation',abs(folds.DeltaNLL.sum()-held.DeltaNLL.sum())<1e-9)
    folds.to_csv(out/'leaveOneDateOut.csv',index=False); held.to_csv(out/'dateHeldOutPredictions.csv',index=False)
    partitions(held,['ColumnarNLL','FeatureSFPhaseNLL','DeltaNLL'],members).to_csv(out/'dateHeldOutPartitions.csv',index=False)
    ids=set(members.loc[members.Session.eq('20240126R3'),'ObservationID']); jan=held[held.ObservationID.isin(ids)]
    check('Canonical January Cluster2 wholly held out on Jan26',len(jan)==len(ids) and len(jan)>0 and jan.FoldDate.eq('20240126').all())
    january=dict(Session='20240126R3',FoldDate='20240126',Observations=len(jan),Trials=int(jan.TrialCount.sum()),ColumnarNLL=float(jan.ColumnarNLL.sum()),FeatureSFPhaseNLL=float(jan.FeatureSFPhaseNLL.sum()),DeltaNLL=float(jan.DeltaNLL.sum()),Definition='Unique sources referenced by canonical Cluster2 R3, including baseline with existing likelihood-owner noise.')
    block_rows=[]
    if secondary_blocks:
        for session in sorted(blocks.Session):
            train,test,_=fold_masks(obs,members,[session]); r=dict(Session=session,HeldObservations=int(test.sum()),HeldTrials=int(obs.loc[test,'TrialCount'].sum()))
            for family in FAMILIES:
                sigma,value,hits=fit_noise(dv[family][train],obs.CorrectCount[train],obs.TrialCount[train],obs.PowerCluster[train],canonical[family])
                r[family+'NLL']=float(row_nll(dv[family][test],obs.CorrectCount[test],obs.TrialCount[test],sigma[obs.loc[test,'PowerCluster'].to_numpy()-1]*canonical[family]).sum())
                r[family+'BoundHits']=json.dumps(hits)
                for c in (1,2,3): r[family+'SigmaRel'+str(c)]=float(sigma[c-1])
            r['DeltaNLL']=r['ColumnarNLL']-r['FeatureSFPhaseNLL']; block_rows.append(r)
        pd.DataFrame(block_rows).to_csv(out/'leaveOneBlockOutSecondary.csv',index=False)
    for p in inputs: check('Accepted input unchanged '+p.name,sha(p)==before[str(p.relative_to(REPO))])
    summary=dict(Status='PASS conditional date validation; full phase audit BLOCKED',DeltaDefinition='Columnar NLL minus FeatureSFPhase NLL; positive favors FeatureSFPhase.',Dates=len(folds),ColumnarNLL=float(folds.ColumnarNLL.sum()),FeatureSFPhaseNLL=float(folds.FeatureSFPhaseNLL.sum()),SummedHeldOutDeltaNLL=float(folds.DeltaNLL.sum()),FeatureSFPhaseDateWins=int((folds.DeltaNLL>0).sum()),ColumnarDateWins=int((folds.DeltaNLL<0).sum()),CanonicalJanuaryCluster2=january,FullDataOptimizerReplay=replay,PhaseAudit=phase,FittedNoiseParametersPerFamilyPerFold=3,UpstreamFittedParameters=0,
        FoldDefinition='Actual TS source date; same-date block source aliases purged from training. Unique test sources counted once.',
        ConditionalLimit='Upstream Reference was historically estimated on overlapping selected20 behavior, and existing power banding is fixed. This validates readout noise refits conditional on Reference, not fully held-out upstream/model selection.',
        SecondaryBlocks='Shared baselines can appear in multiple block TEST folds; do not interpret summed block NLL as unique-trial predictive likelihood.',SecondaryBlockWins=int(sum(r['DeltaNLL']>0 for r in block_rows)),SecondaryBlockFolds=len(block_rows),
        Decision='Existing data insufficient to distinguish Columnar from FeatureSFPhase; no new decoder or latent gain.' if (folds.DeltaNLL>0).any() and (folds.DeltaNLL<0).any() else 'Inspect held-out consistency; no new decoder.',SourceSHA256=before,AnalysisCodeSHA256=sha(__file__),ChecksPassed=len(checks),Checks=checks)
    (out/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:summary[k] for k in ['SummedHeldOutDeltaNLL','FeatureSFPhaseDateWins','ColumnarDateWins','CanonicalJanuaryCluster2','ChecksPassed']},indent=2),flush=True)
    return summary
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--mat',required=True); p.add_argument('--out',default=str(ROOT/'phase-basis-and-date-validation')); p.add_argument('--secondary-blocks',action='store_true'); a=p.parse_args(); run(a.mat,a.out,a.secondary_blocks)