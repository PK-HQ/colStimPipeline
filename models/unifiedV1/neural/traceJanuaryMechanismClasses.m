function result=traceJanuaryMechanismClasses(base)
%TRACEJANUARYMECHANISMCLASSES Trace the unchanged encoder; no fit or new mechanism.
% Optional existing base avoids rebuilding. Otherwise construct it exactly once.
% Retains y,x,SF,orientation,class/phase in coefficients and matched effects.
neural=fileparts(mfilename('fullpath')); repo=fileparts(fileparts(fileparts(neural)));
oldPath=path; cleanup=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
root=fullfile(repo,'outputs','unifiedV1Phase');
out=fullfile(root,'mechanism-localization');
if ~exist(out,'dir'), mkdir(out); end
frozenFile=fullfile(root,'frozen-upstream-pooled-c0','januaryFrozenUpstream.mat');
basisFile=fullfile(root,'architecture-feasibility','januaryFeasibilityBasis.mat');
frozenHash=localSHA(frozenFile); basisHash=localSHA(basisFile);
s=load(frozenFile,'result'); frozen=s.result;
s=load(basisFile,'basis'); basis=s.basis; clear s
if nargin<1, base=buildPhaseV1Encoder(); end
assert(base.params.PowerN==1,'Class marginal requires PowerN=1.');
f=frozen.FrozenDonor.FComplex; weights=[f repmat((1-f)/4,1,4)];
a=frozen.FrozenDonor.Parameters.visualGain*.4; G=base.params.G50;
assert(isequal(base.phases,[0 90 180 270]));
assert(abs(f-basis.FComplex)<1e-15 && G==basis.G);
labels={'Complex','Simple0','Simple90','Simple180','Simple270'};
phases=[NaN 0 90 180 270];
X=cell(1,2); V=cell(1,2); maxBasisError=0;
for v=1:2
    X{v}=cat(5,base.complex{v}*a^2,base.simple{v}*a);
    V{v}=f*base.poolC{v}*a^2+(1-f)*base.poolS{v}*a;
    aggregated=sum(bsxfun(@times,X{v},reshape(weights,1,1,1,1,5)),5);
    maxBasisError=max([maxBasisError,max(abs(aggregated(:)-basis.X{v}(:))), ...
        max(abs(V{v}(:)-basis.V{v}(:))), ...
        max(abs(base.drive{v}(:)-basis.D{v}(:))), ...
        max(abs(base.drivePool{v}(:)-basis.Q{v}(:)))]);
end
assert(maxBasisError<1e-12,'Encoder coefficients differ from accepted saved basis.');
rows=cell(0,18); channels=cell(0,15); summaries=cell(0,14); cases=cell(8,1);
maxObserverError=0; maxFrozenError=0; maxIdentityError=0; n=0;
for modelIndex=[1 4]
    model=sprintf('N%d',modelIndex-1); par=frozen.Models{modelIndex}.Parameters;
    for v=1:2
        for t=1:2
            n=n+1; target=90*(t-1); visual=90*(v-1);
            ti=basis.TargetIndices(t); oi=basis.TargetIndices(3-t);
            O=par.gOpto*base.drive{t}; P=par.gOpto*par.etaNorm*base.drivePool{t};
            den0=P+G; den40=V{v}+P+G;
            delta0=O./den0; % identical for all five populations
            baseline=bsxfun(@rdivide,X{v},V{v}+G);
            patterned=bsxfun(@rdivide,bsxfun(@plus,X{v},O),den40);
            delta40=patterned-baseline;
            modulation=bsxfun(@minus,delta40,delta0);
            weighted=sum(bsxfun(@times,patterned,reshape(weights,1,1,1,1,5)),5);
            [~,state]=observePhaseV1Population(base,f,visual,40,par,target);
            maxObserverError=max(maxObserverError,max(abs(weighted(:)-state.Population(:))));
            direct=O.*V{v}./(den40.*den0);
            visualLoss=bsxfun(@times,X{v},P./((V{v}+G).*den40));
            stable=-bsxfun(@plus,visualLoss,direct);
            maxIdentityError=max(maxIdentityError,max(abs(stable(:)-modulation(:))));
            weightedM=sum(bsxfun(@times,modulation,reshape(weights,1,1,1,1,5)),5);
            signed=weightedM(:,:,:,ti)-weightedM(:,:,:,oi);
            ref=frozen.ModelEffects;
            r=strcmp(ref.Model,model) & ref.VisualOrientation==visual & ref.TargetOrientation==target;
            assert(sum(r)==1);
            maxFrozenError=max([maxFrozenError,abs(mean(weightedM(:))-ref.NetModulation(r)), ...
                abs(mean(signed(:))-ref.TargetAlignedSignedModulation(r))]);
            if par.etaNorm==0
                for k=2:5
                    check=modulation(:,:,:,:,k)-modulation(:,:,:,:,1);
                    assert(max(abs(check(:)))<1e-12,'eta=0 opto modulation differs across classes.');
                end
            end
            cases{n}=struct('Model',model,'VisualOrientation',visual,'TargetOrientation',target, ...
                'Parameters',par,'OptoNumerator',O,'OptoPool',P, ...
                'DenominatorC0',den0,'DenominatorC40',den40, ...
                'DeltaC0AllClasses',delta0,'DeltaC40',delta40,'ContrastModulation',modulation);
            % Visual numerator retains all class/phase axes in result.VisualNumeratorC40.
            % Combined numerator is exactly X{v}+O; baseline/patterned responses
            % reconstruct exactly from these numerators and saved denominators.
            for c=[0 40]
                if c==0
                    xx=zeros(size(X{v})); vv=zeros(size(V{v})); nominalVisual=NaN;
                else
                    xx=X{v}; vv=V{v}; nominalVisual=visual;
                end
                for arm=0:1
                    oo=arm*O; pp=arm*P; denom=vv+pp+G;
                    pop=bsxfun(@rdivide,bsxfun(@plus,xx,oo),denom);
                    armNames={'Baseline','Patterned'};
                    for k=1:5
                        xk=xx(:,:,:,:,k); rk=pop(:,:,:,:,k);
                        tr=rk(:,:,:,ti); op=rk(:,:,:,oi);
                        rows(end+1,:)={model,visual,nominalVisual,target,c,armNames{arm+1},labels{k}, ...
                            phases(k),weights(k),mean(xk(:)),mean(oo(:)),mean(xk(:)+oo(:)), ...
                            mean(vv(:)),mean(pp(:)),mean(denom(:)),mean(tr(:)),mean(op(:)),mean(rk(:))}; %#ok<AGROW>
                        for sf=1:4
                            for ori=1:12
                                xch=xk(:,:,sf,ori); och=oo(:,:,sf,ori);
                                dch=denom(:,:,sf,ori); rch=rk(:,:,sf,ori);
                                channels(end+1,:)={model,visual,nominalVisual,target,c,armNames{arm+1}, ...
                                    labels{k},phases(k),weights(k),base.params.spatialFrequencies(sf), ...
                                    base.params.orientations(ori),mean(xch(:)),mean(och(:)), ...
                                    mean(dch(:)),mean(rch(:))}; %#ok<AGROW>
                            end
                        end
                        if c==40 && arm==1
                            mk=modulation(:,:,:,:,k); tk=mk(:,:,:,ti); ok=mk(:,:,:,oi);
                            sk=tk-ok;
                            dk=delta40(:,:,:,:,k); dt=dk(:,:,:,ti); dop=dk(:,:,:,oi);
                            d0t=delta0(:,:,:,ti); d0o=delta0(:,:,:,oi);
                            summaries(end+1,:)={model,visual,target,labels{k},phases(k),weights(k), ...
                                mean(tk(:)),mean(ok(:)),mean(sk(:)),mean(mk(:)), ...
                                mean(d0t(:)-d0o(:)),mean(dt(:)-dop(:)),mean(delta0(:)),mean(dk(:))}; %#ok<AGROW>
                        end
                    end
                end
            end
        end
    end
end
assert(maxObserverError<1e-12 && maxFrozenError<1e-12 && maxIdentityError<1e-12);
assert(strcmp(frozenHash,localSHA(frozenFile)) && strcmp(basisHash,localSHA(basisFile)));
traces=cell2table(rows,'VariableNames',{'Model','ComparisonVisualOrientation','PhysicalVisualOrientation', ...
    'TargetOrientation','Contrast','Arm','ClassPhase','PhaseDegrees','PopulationWeight', ...
    'VisualNumerator','OptoNumerator','CombinedNumerator','VisualPool','OptoPool','Denominator', ...
    'TargetResponse','OpponentResponse','NetResponse'});
traces.TargetMinusOpponent=traces.TargetResponse-traces.OpponentResponse;
featureChannels=cell2table(channels,'VariableNames',{'Model','ComparisonVisualOrientation', ...
    'PhysicalVisualOrientation','TargetOrientation','Contrast','Arm','ClassPhase','PhaseDegrees', ...
    'PopulationWeight','SF','PreferredOrientation','VisualNumerator','OptoNumerator','Denominator','Response'});
summary=cell2table(summaries,'VariableNames',{'Model','VisualOrientation','TargetOrientation', ...
    'ClassPhase','PhaseDegrees','PopulationWeight','TargetModulation','OpponentModulation','SignedModulation','NetModulation', ...
    'SignedOptoEffectC0','SignedOptoEffectC40','NetOptoEffectC0','NetOptoEffectC40'});
validation=struct('CoefficientError',maxBasisError,'ObserverError',maxObserverError, ...
    'FrozenPredictionError',maxFrozenError,'MatchedIdentityError',maxIdentityError, ...
    'InputHashesUnchanged',true,'MATLABVersion',version,'ArchitectureChanged',false,'FitRun',false);
result=struct('VisualNumeratorC40',{X},'VisualPoolC40',{V},'Cases',{cases}, ...
    'ClassWeights',weights,'ClassPhaseLabels',{labels},'SimplePhases',[0 90 180 270], ...
    'SpatialAxisMM',frozen.Observable.SpatialAxisMM,'Orientations',base.params.orientations, ...
    'SpatialFrequencies',base.params.spatialFrequencies,'SimpleScale',base.simpleScale, ...
    'G',G,'Axes',{{'y','x','SF','orientation','classPhase'}}, ...
    'Traces',traces,'FeatureChannels',featureChannels,'Summary',summary,'Validation',validation, ...
    'C0Definition','One physical C0 per target; nominal visual label only identifies C40 comparison path.', ...
    'PhaseConvention','Complex is phase invariant; simple phases 0/90/180/270; class means are unweighted, use ClassWeights for marginal.', ...
    'FrozenSHA256',frozenHash,'BasisSHA256',basisHash);
save(fullfile(out,'januaryMechanismClassPhase.mat'),'result','-v7.3');
writetable(traces,fullfile(out,'januaryMechanismClassPhaseTraces.csv'));
writetable(featureChannels,fullfile(out,'januaryMechanismClassPhaseChannels.csv'));
writetable(summary,fullfile(out,'januaryMechanismClassPhaseSummary.csv'));
disp(validation); disp(summary);
fprintf('Phase/class trace complete: 8 cases, 160 state rows, 7680 feature rows. No fit.\n');
end

function value=localSHA(file)
md=java.security.MessageDigest.getInstance('SHA-256');
fid=fopen(file,'rb'); assert(fid>=0); cleanup=onCleanup(@() fclose(fid));
while ~feof(fid)
    bytes=fread(fid,1024*1024,'*uint8'); md.update(typecast(bytes(:),'int8'));
end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
