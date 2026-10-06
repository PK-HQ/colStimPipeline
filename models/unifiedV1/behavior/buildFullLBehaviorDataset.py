"""All42 L behavior from actual completed responses, with exact TS provenance.
Behavioral responses use Outcome10/11 plus the saved count ledger. Imaging-valid
lists do NOT define behavioral counts; no neural data are read here.
"""
import csv,json,re,sys
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO/'models/unifiedV1/neural'))
from januarySavedArchive import Archive,chars
from januaryNeuralBehavioralBridge import HDF,write_csv,json_write
from januaryNativeOptoDecomposition import load_v5,hash_file,integer_vector
SOURCE=Path(r'\\172.17.49.6\data\Chip\Meta\summary\statisticsL-final43.mat')
TARGET=REPO/'outputs/unifiedV1Phase/l-chamber-behavior-targets'
OUT=REPO/'outputs/unifiedV1Phase/common-reference-decoder-comparison/dataset'
DATA=Path(r'\\172.17.49.6\data\Chip')
def rows(p):
    with Path(p).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def scalar(a):return float(np.asarray(a).item())
def group(c,i):
    img=c['ProjImg'][i].replace('\\','/');gain=scalar(np.asarray(c['ProjImgGain'])[:,i])
    if gain==0 or re.search(r'Dot.*L000',img):return 'baseline',None
    m=re.search(r'/O(00000|09000)',img)
    if not m:raise ValueError('Unresolved delivered pattern: '+img)
    orientation=int(m[1])/100
    return 'O%d'%orientation,int(orientation)
def ts_path(date,run):return DATA/f'Chip{date}/run{run}/M28D{date}R{run}TS.mat'
def run():
    checks=[]
    def check(name,ok):
        assert ok,name;checks.append(dict(Check=name,Passed=True))
    inventory=rows(TARGET/'lBehaviorScopeInventory.csv')
    blocks=[r for r in inventory if r['FullLUsable']=='True']
    targets=rows(TARGET/'lFullUsableBlocks.csv')
    check('Exactly42 unique usable L blocks',len(blocks)==42 and len({b['Session'] for b in blocks})==42 and all(b['Chamber']=='L' for b in blocks))
    check('Power groups9/17/16',Counter(int(b['FixedPowerBand']) for b in blocks)=={1:9,2:17,3:16})
    check('Explicit single exclusion',set(b['Session'] for b in inventory)-set(b['Session'] for b in blocks)=={'20230811R4'})
    check('Accepted summary hash',hash_file(SOURCE)=='8e54d82a087dd7c8d7f14b6705dbcd74566cf10c44129fa6840a01781efcb164')
    cache={};hashes={str(SOURCE):hash_file(SOURCE)}
    def get_ts(date,run):
        p=ts_path(date,run)
        if p not in cache:
            print('Read behavior TS:',p.name,flush=True)
            cache[p]=load_v5(p,{'TS'})['TS'];hashes[str(p)]=hash_file(p)
        return p,cache[p]
    observations={};trials={};members=[];blockrecords=[];summary_errors=[]
    def extract(p,ts,cidx):
        key=str(p)+'#condition'+str(cidx+1)
        if key in observations:return observations[key]
        c=ts['Header']['Conditions'];kind,o=group(c,cidx);v=int(scalar(np.asarray(c['GaborOrt'])[:,cidx]));contrast=scalar(np.asarray(c['StimCon'])[:,cidx])
        assert v in (0,90) and contrast>=0
        saved=ts['Header']['Outcomes'];n=int(integer_vector(saved['CountCondTotalValid'])[cidx]);success=int(integer_vector(saved['CountCondSuccess'])[cidx]);failed=int(integer_vector(saved['CountCondFailed'])[cidx]);assert n==success+failed and n>0
        selected=[(i+1,t) for i,t in enumerate(ts['Trial']['Items']) if int(scalar(t['CurrCond']))==cidx+1 and int(scalar(t['Outcome'])) in (10,11)]
        check('Completed response ledger '+p.name+' c'+str(cidx+1),len(selected)==n and sum(int(scalar(t['Outcome']))==10 for _,t in selected)==success)
        choice90=success if v==90 else n-success
        row=dict(ObservationID=key,TSSource=str(p),SavedCondition=cidx+1,Pattern=kind,NominalVisualOrientation=v,PhysicalVisualOrientation=v if contrast>0 else '',ContrastPercent=contrast,OptoOrientation=o if o is not None else '',CorrectCount=success,Choice90Count=choice90,TrialCount=n,MeasuredCorrectPercent=100*success/n,MeasuredChoice90Percent=100*choice90/n,ProjImg=c['ProjImg'][cidx],ProjImgGain=scalar(np.asarray(c['ProjImgGain'])[:,cidx]))
        for field in ['GaborSize','GaborSF','GaborPhase','StimPosCond','ProjTTLPulseOn','ProjTTLPulseOff','ProjTTLnPulses','ProjTTLDelay']:
            row[field]=json.dumps(np.asarray(c[field])[:,cidx].ravel().tolist()) if field in c else ''
        for trialid,t in selected:
            trialkey=str(p)+'#trial'+str(trialid);correct=int(scalar(t['Outcome']))==10
            new=dict(TrialID=trialkey,ObservationID=key,TSSource=str(p),OriginalTSTrial=trialid,SavedCondition=cidx+1,Outcome=int(scalar(t['Outcome'])),Correct=int(correct),Choice90=int(correct if v==90 else not correct),FlagOIBLK=int(scalar(t['FlagOIBLK'])))
            assert trialkey not in trials;trials[trialkey]=new
        observations[key]=row;return row
    with Archive(SOURCE,HDF) as a:
        rawx=a.get('/behavioralData/gaborContrasts');rawy=a.get('/behavioralData/percentageCorrect')
        patternColumns=a.get('/bitmapData/nColumns')
        patternPower=np.squeeze(a.get('/bitmapData/projectorPowerDensity_mWmm2'))*a.get('/bitmapData/areaPixelsONWithinROI')*np.squeeze(a.get('/bitmapData/temporalDutyCycle'))
        for b in blocks:
            number=int(b['SummaryBlock']);entry=int(b['Entry']);date,runlabel=b['Session'].split('R');p,ts=get_ts(date,runlabel)
            x=a.ref('/datastruct/baselineTS',entry-1)
            baseline_run=chars(x).strip('\x00') if np.asarray(x).dtype.kind=='u' else ''
            c=ts['Header']['Conditions'];pairs=[(p,ts,i) for i,typ in enumerate(integer_vector(c['TypeCond'])) if typ==3]
            if not any(group(c,i)[0]=='baseline' for _,_,i in pairs):
                check('Explicit external baseline source '+b['Session'],bool(baseline_run))
                bp,base=get_ts(date,baseline_run)
                pairs += [(bp,base,i) for i,typ in enumerate(integer_vector(base['Header']['Conditions']['TypeCond'])) if typ==3 and group(base['Header']['Conditions'],i)[0]=='baseline']
            grouped=defaultdict(list)
            for source,source_ts,i in pairs:
                ob=extract(source,source_ts,i);grouped[ob['Pattern']].append(ob)
                pi=0 if ob['Pattern']=='O0' else 1
                ob['PhysicalPatternColumns']=0 if ob['Pattern']=='baseline' else float(patternColumns[pi,number-1])
                ob['PhysicalPatternPower_mW']=0 if ob['Pattern']=='baseline' else float(patternPower[pi,number-1])
                members.append(dict(SummaryBlock=number,Session=b['Session'],Chamber='L',PowerCluster=int(b['FixedPowerBand']),ObservationID=ob['ObservationID'],Pattern=ob['Pattern'],DeliveredPower_mW=float(b['DeliveredPower_mW']),MeanColumns=float(b['MeanColumns'])))
            check('Three measured pattern groups '+b['Session'],set(grouped)=={'baseline','O0','O90'})
            for k,name in enumerate(['baseline','O0','O90']):
                points=sorted(grouped[name],key=lambda ob:(ob['NominalVisualOrientation'],ob['ContrastPercent'],ob['SavedCondition']))
                xx=rawx[k,:,number-1];yy=rawy[k,:,number-1];use=np.isfinite(xx)&np.isfinite(yy)
                xx=xx[use];yy=yy[use]
                check('Summary condition cardinality '+b['Session']+' '+name,len(points)==len(xx))
                expectedx=np.array([(-1 if ob['NominalVisualOrientation']==0 else 1)*ob['ContrastPercent'] for ob in points]);expectedy=np.array([ob['MeasuredChoice90Percent'] for ob in points])
                check('Exact source contrasts '+b['Session']+' '+name,np.allclose(expectedx,xx,atol=1e-12,rtol=0))
                err=float(np.max(abs(expectedy-yy)));summary_errors.append(err)
                check('Measured choice ledger reproduces summary '+b['Session']+' '+name,err<1e-10)
            # Reproduce the established equal-condition/nominal40-at-C0 summary.
            side={}
            for name in ['baseline','O0','O90']:
                byv={v:sorted([ob for ob in grouped[name] if ob['NominalVisualOrientation']==v],key=lambda ob:ob['ContrastPercent']) for v in [0,90]}
                check('Paired visual contrast grids '+b['Session']+' '+name,[ob['ContrastPercent'] for ob in byv[0]]==[ob['ContrastPercent'] for ob in byv[90]])
                side[name]=byv
            con=[];inc=[];weights=[];baseline=[]
            for l,r in zip(side['O0'][0],side['O90'][90]):
                con.append((l['MeasuredCorrectPercent']+r['MeasuredCorrectPercent'])/2);weights.append(40 if l['ContrastPercent']==0 else 20)
            for l,r in zip(side['O0'][90],side['O90'][0]):inc.append((l['MeasuredCorrectPercent']+r['MeasuredCorrectPercent'])/2)
            bias=float(np.average(con,weights=weights)-np.average(inc,weights=weights))
            old=next(row for row in targets if int(row['SummaryBlock'])==number)
            check('Established block bias reproduction '+b['Session'],abs(bias-float(old['MeanBlockBiasingPP']))<1e-10)
            blockrecords.append(dict(SummaryBlock=number,Session=b['Session'],Chamber='L',PowerCluster=int(b['FixedPowerBand']),DeliveredPower_mW=float(b['DeliveredPower_mW']),MeanColumns=float(b['MeanColumns']),MeanBlockBiasingPP=bias,BaselineSource=next(ob['TSSource'] for ob in grouped['baseline'])))
    memberships=defaultdict(list)
    for m in members:memberships[m['ObservationID']].append(m)
    for oid,ob in observations.items():
        ms=memberships[oid];clusters=sorted({m['PowerCluster'] for m in ms})
        if len(clusters)>1 and 2 not in clusters:raise ValueError('Shared baseline has no primary Cluster2 owner: '+oid)
        # Each real observation contributes once. Shared baseline is evaluated
        # once in the prespecified primary Cluster2 regime, not duplicated.
        ob['PowerCluster']=2 if len(clusters)>1 else clusters[0]
        ob['MembershipClusters']='|'.join(map(str,clusters));ob['MemberBlocks']='|'.join(str(m['SummaryBlock']) for m in ms)
        ob['SharedBaseline']=int(len(ms)>1)
        assert len(ms)==1 or ob['Pattern']=='baseline'
        ob['Ownership']='Shared baseline: primary Cluster2; likelihood once' if len(clusters)>1 else 'Unique source condition; likelihood once'
    clusterstats=[]
    for cl,expected in zip([1,2,3],[10.555555555555555,19.090336134453782,28.498511904761905]):
        rr=[r for r in blockrecords if r['PowerCluster']==cl];mean=float(np.mean([r['MeanBlockBiasingPP'] for r in rr]))
        check('Established cluster mean '+str(cl),abs(mean-expected)<1e-10)
        clusterstats.append(dict(PowerCluster=cl,Blocks=len(rr),MeanBlockBiasingPP=mean))
    check('No duplicate actual trial identities',len(trials)==sum(ob['TrialCount'] for ob in observations.values()))
    check('No R-chamber memberships',all(m['Chamber']=='L' for m in members))
    check('No neural source used',all(p.endswith('TS.mat') or p.endswith('statisticsL-final43.mat') for p in hashes))
    OUT.mkdir(parents=True,exist_ok=True)
    write_csv(OUT/'behaviorObservations.csv',list(observations.values()));write_csv(OUT/'behaviorTrials.csv',list(trials.values()));write_csv(OUT/'behaviorMemberships.csv',members);write_csv(OUT/'behaviorBlocks.csv',blockrecords);write_csv(OUT/'behaviorClusterSummary.csv',clusterstats)
    for p in [TARGET/'lBehaviorScopeInventory.csv',TARGET/'lFullUsableBlocks.csv',Path(__file__)]:hashes[str(p)]=hash_file(p)
    report=dict(Status='PASS actual completed choice/count reconstruction',Blocks=42,ClusterBlockCounts=[9,17,16],Observations=len(observations),Trials=len(trials),Memberships=len(members),SharedBaselineObservations=sum(ob['SharedBaseline'] for ob in observations.values()),MaxSummaryChoiceError=max(summary_errors),ChecksPassed=len(checks),Checks=checks,ClusterSummary=clusterstats,SourceSHA256=hashes,ObservationSHA256=hash_file(OUT/'behaviorObservations.csv'),TrialSHA256=hash_file(OUT/'behaviorTrials.csv'),MembershipSHA256=hash_file(OUT/'behaviorMemberships.csv'),BlockSHA256=hash_file(OUT/'behaviorBlocks.csv'),Selection='Completed behavioral responses Outcome10/11 verified against Header.Outcomes CountCondSuccess/Failed/TotalValid; imaging validity is never inferred or used',SharedBaseline='Deduplicated exact TS condition/trial source; if referenced by multiple power groups, evaluate once in primary Cluster2. Memberships retain every block association for plots/summaries.',ModelInputs='Exact native contrasts and nominal visual0/90 labels; at physicalC0 nominal labels retained solely to map task choice/correctness, no physical congruency',BiasSummary='Established equal-condition summary with nominal20/nonzero40/C0 weights used only for descriptive validation, never likelihood counts',MidpointShift='Unavailable; no fabricated signed midpoint shifts',NoNeuralData=True,September='Behavioral TS blocks retained as required for all42; no September neural products or registration used',PowerCaution='Saved power bands partly reflect behavioral selection; stratified scores are descriptive conditional comparisons')
    json_write(OUT/'behaviorDatasetProvenance.json',report)
    print(json.dumps({k:report[k] for k in ['Status','Blocks','ClusterBlockCounts','Observations','Trials','SharedBaselineObservations','ChecksPassed']}),flush=True)
    return report
if __name__=='__main__':run()
