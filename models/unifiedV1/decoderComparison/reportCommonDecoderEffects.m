function result=reportCommonDecoderEffects(result,outputDir,base)
% Established block bias/masking summaries; descriptive weights never fit counts.
effects=table(); power=table(); dose=table();
for m=1:3
    fit=result.Fits{m}; family=string(fit.Decoder); state=fit.FrozenUpstream;
    cache=buildPhaseV1Cache(base,state.FComplex,fit.Decoder);
    [ok,memberIndex]=ismember(string(result.Memberships.ObservationID),string(result.ObservationData.ObservationID));assert(all(ok));
    memberData=result.ObservationData(memberIndex,:);memberData.PowerCluster=result.Memberships.PowerCluster;
    memberDV=commonDecoderForwardRows(cache,memberData,state);
    for b=1:height(result.Blocks)
        block=result.Blocks(b,:); mem=result.Memberships(result.Memberships.SummaryBlock==block.SummaryBlock,:);
        [ok,index]=ismember(string(mem.ObservationID),string(result.ObservationData.ObservationID));assert(all(ok));
        t=result.ObservationData(index,:); t.PowerCluster(:)=block.PowerCluster;
        % Descriptive prediction at each block's power; shared baseline not refitted.
        dv=memberDV(result.Memberships.SummaryBlock==block.SummaryBlock);
        p=100*.5*erfc(-dv/fit.sigmaRaw(block.PowerCluster)/sqrt(2));
        kind=string(t.Pattern); o=zeros(height(t),1);o(kind=="O90")=90;
        groups={kind=="baseline",kind~="baseline" & o==t.NominalVisualOrientation,kind~="baseline" & o~=t.NominalVisualOrientation};
        mu=zeros(1,3); measured=mu;
        for k=1:3
            use=groups{k}; w=ones(nnz(use),1); w(t.ContrastPercent(use)==0)=2;
            mu(k)=sum(w.*p(use))/sum(w); measured(k)=sum(w.*t.MeasuredCorrectPercent(use))/sum(w);
        end
        assert(abs(measured(2)-measured(3)-block.MeanBlockBiasingPP)<1e-8);
        row=table(family,block.SummaryBlock,string(block.Session),block.PowerCluster, ...
            measured(2)-measured(3),mu(2)-mu(3),measured(1)-(measured(2)+measured(3))/2, ...
            mu(1)-(mu(2)+mu(3))/2,mu(1),mu(2),mu(3), ...
            'VariableNames',{'Decoder','SummaryBlock','Session','PowerCluster','MeasuredBiasingPP', ...
            'PredictedBiasingPP','MeasuredMaskingPP','PredictedMaskingPP','PredictedBaselinePC', ...
            'PredictedCongruentPC','PredictedIncongruentPC'});
        for orientation=[0 90]
            use=kind==string(sprintf('O%d',orientation)); con=use & t.NominalVisualOrientation==orientation;inc=use & ~con;
            row.(sprintf('MeasuredO%dBiasingPP',orientation))=mean(t.MeasuredCorrectPercent(con))-mean(t.MeasuredCorrectPercent(inc));
            row.(sprintf('PredictedO%dBiasingPP',orientation))=mean(p(con))-mean(p(inc));
        end
        effects=[effects;row]; %#ok<AGROW>
    end
    means=zeros(1,3);
    for c=1:3
        t=effects(effects.Decoder==family & effects.PowerCluster==c,:);means(c)=mean(t.PredictedBiasingPP);
        power=[power;table(family,c,height(t),mean(t.MeasuredBiasingPP),means(c), ...
            mean(t.MeasuredMaskingPP),mean(t.PredictedMaskingPP), ...
            'VariableNames',{'Decoder','PowerCluster','Blocks','MeasuredBiasingPP','PredictedBiasingPP','MeasuredMaskingPP','PredictedMaskingPP'})]; %#ok<AGROW>
    end
    dose=[dose;table(family,means(1),means(2),means(3),all(diff(means)>0), ...
        'VariableNames',{'Decoder','PredictedCluster1BiasPP','PredictedCluster2BiasPP','PredictedCluster3BiasPP','StrictlyIncreasing'})]; %#ok<AGROW>
end
result.BlockEffects=effects;result.PowerEffects=power;result.DoseOrdering=dose;
writetable(effects,fullfile(outputDir,'blockEffects.csv'));writetable(power,fullfile(outputDir,'powerEffects.csv'));
writetable(dose,fullfile(outputDir,'doseOrdering.csv'));
end
