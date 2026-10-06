"""No-fit frozen encoder comparison. Reuses validated phase/class coefficients.
Re-evaluates the existing normalization operator only; no empirical-map filtering.
"""
import json,math
from pathlib import Path
import numpy as np
from januaryNeuralBehavioralBridge import REPO,HDF,ROOT,POOLED,PAIRS,write_csv,json_write,pack_stats
from januaryNativeOptoDecomposition import NativeMat,load_v5,hash_file,statistics
from auditJanuaryR3Canonical import OUT

def normalize(energy):
    sf=np.array([1.,2.,4.,8.]);ori=np.arange(0,180,15)
    wsf=np.exp(-.5*(np.log2(sf[None,:]/sf[:,None])/.3)**2);wsf/=wsf[1].sum()
    dist=abs((ori[None,:]-ori[:,None]+90)%180-90)
    wo=1+2*np.exp(-.5*(dist/20)**2);wo/=wo.sum(axis=1)[:,None]
    mixed=np.einsum('xyjo,fj->xyfo',energy,wsf);mixed=np.einsum('xyfj,oj->xyfo',mixed,wo)
    pool=np.empty_like(mixed)
    sigma=math.sqrt(math.log(2)/2)/math.pi*(2**1.5+1)/(2**1.5-1)/sf*1.5
    for f in range(4):
        radius=math.ceil(3*sigma[f]*50);t=np.arange(-radius,radius+1)/50
        g=np.exp(-.5*(t/sigma[f])**2);g/=g.sum();k=np.outer(g,g)
        size=2**math.ceil(math.log2(101+len(g)-1));fk=np.fft.fft2(k,(size,size))
        for o in range(12):
            z=np.fft.ifft2(np.fft.fft2(mixed[:,:,f,o],(size,size))*fk).real
            pool[:,:,f,o]=z[radius:radius+101,radius:radius+101]
    assert pool.min()>-1e-12
    return np.maximum(pool,0)

def effects(X,V,D,Q,G,g,eta):
    low=[];high=[];net=[];signed=[]
    for t in (0,1):low.append(g*D[t]/(g*eta*Q[t]+G))
    for v,t in ((0,0),(0,1),(1,0),(1,1)):
        a=(X[v]+g*D[t])/(V[v]+g*eta*Q[t]+G)-X[v]/(V[v]+G)
        high.append(a);m=a-low[t];net.append(float(m.mean()));signed.append(float((m[:,:,:,6]-m[:,:,:,0]).mean())*(-1 if t==0 else 1))
    proj=lambda a:float((a[:,:,:,6]-a[:,:,:,0]).mean())
    return np.array([proj(a) for a in low+high]),np.array(net),np.array(signed)

def empirical(p):
    return np.concatenate([p['SignedPooledC0Effect'].ravel(),p['SignedC40Effect'].ravel()])

def run():
    b=load_v5(ROOT/'architecture-feasibility/januaryFeasibilityBasis.mat',{'basis'})['basis']
    frozen=load_v5(ROOT/'frozen-upstream-pooled-c0/januaryFrozenUpstream.mat',{'result'})['result']
    q=frozen['FrozenFullParameters'].ravel();slope=float(frozen['Observable']['CalibrationSlopeSignedOnly'].item())
    with NativeMat(ROOT/'mechanism-localization/januaryMechanismClassPhase.mat',HDF) as f:
        Xclasses=f.get('/result/VisualNumeratorC40')
    pc=[normalize(a[:,:,:,:,0]) for a in Xclasses];ps=[normalize(a[:,:,:,:,1:].mean(axis=4)) for a in Xclasses]
    errors=[float(np.max(abs(.7*pc[v]+.3*ps[v]-b['V'][v]))) for v in (0,1)]
    assert max(errors)<1e-12,'Normalization must reproduce unchanged saved MATLAB coefficients'
    p3=load_v5(OUT/'r3PooledC0.mat');p4=load_v5(POOLED/'januaryPooledC0.mat')
    comparison=[];preds=[];models=[]
    for i,label in enumerate(('Reference Cluster1','Opto-gain fit on R4','Normalization fit on R4','Joint fit on R4')):
        par=frozen['Models'][i]['Parameters'];models.append((label,b['X'],b['V'],float(par['gOpto'].item()),float(par['etaNorm'].item()),float(par['visualGain'].item()),1))
    ratio=q[1]/q[0];X2=[.7*a[:,:,:,:,0]*ratio**2+.3*a[:,:,:,:,1:].mean(axis=4)*ratio for a in Xclasses];V2=[.7*pc[v]*ratio**2+.3*ps[v]*ratio for v in (0,1)]
    models.append(('Reference Cluster2',X2,V2,q[7],q[9],q[1],2))
    for label,X,V,g,eta,vg,cluster in models:
        raw,net,signed=effects(X,V,b['D'],b['Q'],float(b['G'].item()),g,eta)
        pred=raw*slope
        for run,p in ((3,p3),(4,p4)):
            y=empirical(p);res=y-pred
            comparison.append(dict(ModelState=label,EmpiricalRun=run,SavedPowerCluster=cluster,VisualGain=vg,gOpto=g,etaNorm=eta,
                SignedRMSE6PhysicalEffects=float(np.sqrt(np.mean(res**2))),SignedRelativeRMSE=float(np.sqrt(np.mean(res**2)/np.mean(y**2))),SignedSSE6PhysicalEffects=float(np.sum(res**2)),
                FrozenSignedCalibrationSlope=slope,CalibrationTransport='Frozen R2/Cluster1 calibration; cluster2 transport unvalidated; descriptive rescore, no fitting',
                PowerMatch=(run==3 and cluster==2) or (run==4 and cluster==1),NetUnits='Uncalibrated model population; no raw magnitude comparison'))
        for i,(v,o) in enumerate(PAIRS):
            preds.append(dict(ModelState=label,VisualOrientation=v,OptoOrientation=o,NetModulationModel=net[i],SignedModulationModelRaw=signed[i],SignedModulationFrozenCalibrated=signed[i]*slope,
                C0SignedRaw=raw[o//90],C40SignedRaw=raw[2+i],SavedPowerCluster=cluster))
    r34=[]
    for i,(v,o) in enumerate(PAIRS):
        row=dict(Condition=f'V{v}/O{o}')
        for metric,key in [('Net','ContrastModulation'),('SignedOptoAligned','TargetAlignedSignedContrastModulation')]:
            a=p3[key][i,0,0] if metric=='Net' else p3[key].ravel()[i]
            c=p4[key][i,0,0] if metric=='Net' else p4[key].ravel()[i]
            d3=p3[key+'Draws'][:,i,0,0] if metric=='Net' else p3[key+'Draws'][:,i]
            d4=p4[key+'Draws'][:,i,0,0] if metric=='Net' else p4[key+'Draws'][:,i]
            row.update({metric+'R3':float(a),metric+'R4':float(c),**pack_stats(a-c,d3-d4,metric+'R3MinusR4')})
        r34.append(row)
    row={'Condition':'Combined mean'}
    for metric,key in [('Net','ContrastModulation'),('SignedOptoAligned','TargetAlignedSignedContrastModulation')]:
        a=p3[key][:,0,0].mean() if metric=='Net' else p3[key].mean()
        c=p4[key][:,0,0].mean() if metric=='Net' else p4[key].mean()
        d3=p3[key+'Draws'][:,:,0,0].mean(axis=1) if metric=='Net' else p3[key+'Draws'].mean(axis=1)
        d4=p4[key+'Draws'][:,:,0,0].mean(axis=1) if metric=='Net' else p4[key+'Draws'].mean(axis=1)
        row.update({metric+'R3':float(a),metric+'R4':float(c),**pack_stats(a-c,d3-d4,metric+'R3MinusR4')})
    r34.append(row)
    write_csv(OUT/'r3VsR4Modulation.csv',r34);write_csv(OUT/'r3FrozenSignedRescore.csv',comparison);write_csv(OUT/'r3FrozenModelPredictions.csv',preds)
    json_write(OUT/'frozenComparisonValidation.json',dict(NormalizationReproductionError=max(errors),NoFit=True,NoArchitectureChange=True,
        Cluster2Parameters='Unchanged saved full primary donor q2,q8,q10; not a4x heuristic power multiplier',
        Scope='Old feasibility certificate remains for its Cluster1 visual drive and domain; not automatically an R3 architecture rejection',
        Sources={str(p):hash_file(p) for p in (ROOT/'architecture-feasibility/januaryFeasibilityBasis.mat',ROOT/'mechanism-localization/januaryMechanismClassPhase.mat',REPO/'models/unifiedV1/computeNormalization.m',REPO/'models/unifiedV1/buildUnifiedV1Params.m')}))
    print('Normalization reproduction',max(errors),flush=True)
    for r in comparison:print(r['ModelState'],r['EmpiricalRun'],r['SignedRMSE6PhysicalEffects'],flush=True)
    for r in preds:
        if r['ModelState']=='Reference Cluster2':print(r,flush=True)
if __name__=='__main__':run()
