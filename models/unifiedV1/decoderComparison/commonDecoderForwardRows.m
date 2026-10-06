function dv=commonDecoderForwardRows(cache,observations,state)
% Exact existing forward tensors; evaluate native contrast/nominal pairing.
dv=nan(height(observations),1); q=state.FullFrozenParameters;
for cluster=1:3
    rows=find(observations.PowerCluster==cluster); x=unique(observations.ContrastPercent(rows))';
    if isempty(rows), continue; end
    par=struct('visualGain',q(cluster),'gOpto',q(cluster+6),'etaNorm',q(10),'sigma',1);
    [~,detail]=predictPhaseV1(cache,x,par);
    [found,ix]=ismember(observations.ContrastPercent(rows),x); assert(all(found));
    for j=1:numel(rows)
        i=rows(j); v=1+(observations.NominalVisualOrientation(i)==90);
        pattern=string(observations.Pattern(i)); condition=1;
        if pattern~="baseline"
            o=str2double(extractAfter(pattern,"O"));
            condition=2+(o~=observations.NominalVisualOrientation(i));
        end
        dv(i)=detail.signedDV(condition,ix(j),v);
    end
end
assert(all(isfinite(dv)));
end
