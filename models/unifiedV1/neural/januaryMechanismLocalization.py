"""Frozen congruent/incongruent mechanism localization from saved coefficients, no encoder/fit."""
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np
from januaryNativeOptoDecomposition import load_v5, write_native_mat

REPO=Path(__file__).resolve().parents[3]
SF=(1,2,4,8)
def read_csv(path):
    with Path(path).open(newline="",encoding="utf-8-sig") as f: return list(csv.DictReader(f))
def write_csv(path,rows):
    with Path(path).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def loss_terms(X,V,D,Q,G,g,eta):
    O=g*D; P=g*eta*Q
    direct=O*V/((V+P+G)*(P+G))
    visual=X*P/((V+G)*(V+P+G))
    return direct,visual
def population_trace(X,V,O,P,G):
    return (X+O)/(V+P+G)
def analyze(repo=REPO,output=None):
    repo=Path(repo); out=Path(output) if output else repo/"outputs/unifiedV1Phase/mechanism-localization"
    out.mkdir(parents=True,exist_ok=True)
    old=repo/"outputs/unifiedV1Phase"
    basis_file=old/"architecture-feasibility/januaryFeasibilityBasis.mat"
    states_file=old/"frozen-upstream-pooled-c0/januaryFrozenUpstreamCombined.csv"
    frozen_file=old/"frozen-upstream-pooled-c0/januaryFrozenUpstream.mat"
    effects_file=old/"frozen-upstream-pooled-c0/januaryFrozenUpstreamEffects.csv"
    cert_file=old/"architecture-feasibility/januaryFeasibilityCertificate.csv"
    validation_file=old/"architecture-feasibility/validation.json"
    sources=[basis_file,frozen_file,states_file,effects_file,cert_file,validation_file,
        repo/"models/unifiedV1/buildPhaseV1Encoder.m",
        repo/"models/unifiedV1/computeNormalization.m",
        repo/"models/unifiedV1/neural/observePhaseV1Population.m"]
    hashes={str(p):sha(p) for p in sources}
    b=load_v5(basis_file,["basis"])["basis"]
    frozen=load_v5(frozen_file,["result"])["result"]
    expected={(r["Model"],int(r["VisualOrientation"]),int(r["TargetOrientation"])):r for r in read_csv(effects_file)}
    G=float(b["G"].item()); indices=b["TargetIndices"].ravel().astype(int)-1
    assert indices.tolist()==[0,6] and b["X"][0].shape==(101,101,4,12)
    slope=float(frozen["Observable"]["CalibrationSlopeSignedOnly"].item())
    traces=[]; summary=[]; sfrows=[]; channels=[]; audits=[]; arrays={}
    outputs={name:[] for name in ("MatchedDeltaC0","MatchedDeltaC40","ContrastModulation",
        "TargetDirectLoss","TargetVisualLoss","OpponentVisualLoss","LocalSignedModulation",
        "TargetBaselineC40","TargetPatternedC40","OpponentBaselineC40","OpponentPatternedC40")}
    max_error=0.; max_identity_error=0.
    kappa=3/(1+2*math.exp(-.5*(90/20)**2))
    for model in ("N0","N3"):
        parameters=frozen["Models"][{"N0":0,"N3":3}[model]]["Parameters"]
        g=float(parameters["gOpto"].item()); eta=float(parameters["etaNorm"].item())
        for v,t in ((0,0),(1,1),(0,1),(1,0)):
            X,V=b["X"][v],b["V"][v]
            D,Q=b["D"][t],b["Q"][t]
            T,U=int(indices[t]),int(indices[1-t]); O=g*D; P=g*eta*Q
            zero=np.zeros_like(X)
            base40=X/(V+G); pattern40=population_trace(X,V,O,P,G)
            delta40=O/(V+P+G)-X*P/((V+G)*(V+P+G))
            delta0=O/(P+G)
            direct,visual=loss_terms(X,V,D,Q,G,g,eta)
            M=-direct-visual; local=M[:,:,:,T]-M[:,:,:,U]
            identity=np.max(np.abs(M-((pattern40-base40)-delta0)))
            max_identity_error=max(max_identity_error,float(identity))
            ref=expected[model,v*90,t*90]
            max_error=max(max_error,abs(float(M.mean())-float(ref["NetModulation"])),
                abs(float(local.mean())-float(ref["TargetAlignedSignedModulation"])))
            for contrast,XX,VV in ((0,zero,zero),(40,X,V)):
                for arm,OO,PP in (("Baseline",zero,zero),("Patterned",O,P)):
                    R=population_trace(XX,VV,OO,PP,G)
                    row=dict(Model=model,VisualOrientation=v*90,TargetOrientation=t*90,Contrast=contrast,
                        Arm=arm,VisualNumeratorMean=float(XX.mean()),OptoNumeratorMean=float(OO.mean()),
                        CombinedNumeratorMean=float((XX+OO).mean()),VisualPoolMean=float(VV.mean()),
                        OptoPoolMean=float(PP.mean()),DenominatorMean=float((VV+PP+G).mean()),
                        TargetPopulationMean=float(R[:,:,:,T].mean()),OpponentPopulationMean=float(R[:,:,:,U].mean()),
                        TargetMinusOpponent=float((R[:,:,:,T]-R[:,:,:,U]).mean()),NetPopulationMean=float(R.mean()))
                    traces.append(row)
                    for f,sf in enumerate(SF):
                        for o,orientation in enumerate(range(0,180,15)):
                            channels.append(dict(Model=model,VisualOrientation=v*90,TargetOrientation=t*90,
                                Contrast=contrast,Arm=arm,SF=sf,PreferredOrientation=orientation,
                                VisualNumerator=float(XX[:,:,f,o].mean()),OptoNumerator=float(OO[:,:,f,o].mean()),
                                CombinedNumerator=float((XX[:,:,f,o]+OO[:,:,f,o]).mean()),
                                VisualPool=float(VV[:,:,f,o].mean()),OptoPool=float(PP[:,:,f,o].mean()),
                                Denominator=float((VV[:,:,f,o]+PP[:,:,f,o]+G).mean()),Population=float(R[:,:,f,o].mean())))
            dl=float(direct[:,:,:,T].mean()); vt=float(visual[:,:,:,T].mean()); vo=float(visual[:,:,:,U].mean())
            signed=float(local.mean()); net=float(M.mean())
            row=dict(Model=model,VisualOrientation=v*90,TargetOrientation=t*90,gOpto1=g,etaNorm=eta,
                DirectTargetLoss=dl,TargetVisualSuppressionLoss=vt,OpponentVisualSuppressionLoss=vo,
                TargetContrastModulation=-dl-vt,OpponentContrastModulation=-vo,
                SignedRaw=signed,SignedCalibrated=slope*signed,NetModel=net,
                NetDeltaC0=float(delta0.mean()),NetDeltaC40=float(delta40.mean()),
                TargetDeltaC0=float(delta0[:,:,:,T].mean()),OpponentDeltaC0=float(delta0[:,:,:,U].mean()),
                TargetDeltaC40=float(delta40[:,:,:,T].mean()),OpponentDeltaC40=float(delta40[:,:,:,U].mean()),
                SignedDeltaC0=float((delta0[:,:,:,T]-delta0[:,:,:,U]).mean()),
                SignedDeltaC40=float((delta40[:,:,:,T]-delta40[:,:,:,U]).mean()),
                TargetBaselineC40=float(base40[:,:,:,T].mean()),
                OpponentBaselineC40=float(base40[:,:,:,U].mean()),
                OpponentFurtherSuppressionCapacity=float(pattern40[:,:,:,U].mean()),
                AdditionalOpponentLossNeeded=-signed,
                TargetOnlyBoostNeeded=-signed,TargetOnlyBoostNetZeroThreshold=-12*net,
                SpatialSFPositiveFractionAbove1e_15=float(np.mean(local>1e-15)),
                SpatialPositiveFractionAbove1e_15=float(np.mean(local.mean(axis=2)>1e-15)),
                LargestPositiveLocalSigned=float(max(0,local.max())),
                PositiveLocalSignedMass=float(np.maximum(local,0).mean()),
                NegativeLocalSignedMass=float(np.minimum(local,0).mean()))
            summary.append(row)
            for f,sf in enumerate(SF):
                sfrows.append(dict(Model=model,VisualOrientation=v*90,TargetOrientation=t*90,SF=sf,
                    DirectTargetLoss=float(direct[:,:,f,T].mean()),TargetVisualLoss=float(visual[:,:,f,T].mean()),
                    OpponentVisualLoss=float(visual[:,:,f,U].mean()),SignedMean=float(local[:,:,f].mean()),
                    ContributionToSignedMean=float(local[:,:,f].mean()/4),
                    NetMean=float(M[:,:,f,:].mean()),
                    PositiveSpatialFractionAbove1e_15=float(np.mean(local[:,:,f]>1e-15))))
            rdiff=base40[:,:,:,T]-base40[:,:,:,U]; active=D[:,:,:,T]>0; bad=rdiff<-1e-12
            audits.append(dict(Model=model,VisualOrientation=v*90,TargetOrientation=t*90,
                Congruent=bool(v==t),OrientationPoolRatioTheory=kappa,
                TargetOpponentDenominatorRelativeDifference=float(np.max(np.abs((V+P+G)[:,:,:,T]-(V+P+G)[:,:,:,U]))/np.max(V+P+G)),
                TargetOpponentDenominatorEqual=bool(np.array_equal((V+P+G)[:,:,:,T],(V+P+G)[:,:,:,U])),
                OrientationPoolRatioRelativeError=float(np.max(np.abs(Q[:,:,:,T]-kappa*Q[:,:,:,U]))/np.max(Q[:,:,:,T])),
                VisualPoolRatioBoundMaximumViolation=float(np.max(V[:,:,:,T]-kappa*V[:,:,:,U])),
                TargetDominanceMinimumOnExistingDriveSupport=float(rdiff[active].min()),
                OpponentDominantFeatureCount=int(bad.sum()),OpponentDominantOnDriveSupport=int((bad&active).sum()),
                MaximumBadFeaturePoolRelativeToPeak=float(Q[:,:,:,T][bad].max()/Q[:,:,:,T].max()) if bad.any() else 0))
            for name,value in (("MatchedDeltaC0",delta0),("MatchedDeltaC40",delta40),("ContrastModulation",M),
                ("TargetDirectLoss",direct[:,:,:,T]),("TargetVisualLoss",visual[:,:,:,T]),
                ("OpponentVisualLoss",visual[:,:,:,U]),("LocalSignedModulation",local),
                ("TargetBaselineC40",base40[:,:,:,T]),("TargetPatternedC40",pattern40[:,:,:,T]),
                ("OpponentBaselineC40",base40[:,:,:,U]),("OpponentPatternedC40",pattern40[:,:,:,U])):
                outputs[name].append(value)
    assert max_error<1e-12 and max_identity_error<1e-12
    for name,values in outputs.items(): arrays[name]=np.stack(values,axis=-1)
    arrays["SummaryNumbers"]=np.array([[r[k] for k in ("DirectTargetLoss","TargetVisualSuppressionLoss",
        "OpponentVisualSuppressionLoss","SignedRaw","NetModel")] for r in summary])
    arrays["SpatialAxisMM"]=np.linspace(-4,4,101); arrays["SpatialFrequencies"]=np.array(SF)
    write_native_mat(out/"januaryMechanismLocalization.mat",arrays)
    with (out/"januaryMechanismLocalization.mat").open("r+b") as f:
        f.write(b"MATLAB 5.0 MAT-file, January frozen model mechanism localization (model units)".ljust(116,b" "))
    write_csv(out/"januaryMechanismTraces.csv",traces)
    write_csv(out/"januaryMechanismSummary.csv",summary)
    write_csv(out/"januaryMechanismSF.csv",sfrows)
    write_csv(out/"januaryMechanismFeatureChannels.csv",channels)
    write_csv(out/"januaryMechanismAssumptionAudit.csv",audits)
    loaded=load_v5(out/"januaryMechanismLocalization.mat",list(arrays))
    assert all(np.array_equal(v if v.ndim>1 else v[:,None],loaded[k]) for k,v in arrays.items())
    assert hashes=={str(p):sha(p) for p in sources}
    metadata=dict(Status="Saved-coefficient mechanism localization complete",FrozenReproductionMaxError=max_error,
        MatchedIdentityMaxError=max_identity_error,NumericMATRoundtripExact=True,
        EncoderBuilt=False,FitRun=False,BootstrapRun=False,FeasibilityGridRerun=False,
        InputSHA256=hashes,ArrayCaseOrder=[f"{r['Model']}_V{r['VisualOrientation']}T{r['TargetOrientation']}" for r in summary],
        FullFeatureAxes=["y","x","SF","orientation","case"],ChannelAxes=["y","x","SF","case"],
        NumericalClassPhaseSeparation="Unavailable in saved basis; exact fixed class/phase aggregation traced from existing source, never fabricated.",
        ClassWeights=dict(Complex=.7,EachSimplePhase=.075),SimplePhases=[0,90,180,270],
        NetUnits="Uncalibrated model population activity; no dF/F comparison.",
        SignedSlopeOnly=slope,PositiveFractionTolerance=1e-15,
        PositiveFractionToleranceMeaning="Audit of floating-point-scale tails only; all means/MAT retain every original feature and no masks/trials are changed.",
        CheckpointTag="unifiedV1Phase-architecture-feasibility")
    (out/"januaryMechanismProvenance.json").write_text(json.dumps(metadata,indent=2)+"\n")
    return dict(Out=out,Summary=summary,SF=sfrows,Traces=traces,Audit=audits,Arrays=arrays,Metadata=metadata)

if __name__=="__main__":
    parser=argparse.ArgumentParser(); parser.add_argument("--output",type=Path); args=parser.parse_args()
    r=analyze(output=args.output)
    print(json.dumps(r["Metadata"],indent=2))
    for row in r["Summary"]: print(json.dumps(row))
