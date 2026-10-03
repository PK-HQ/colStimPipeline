function context = loadJanuaryPhaseV1Checkpoint(checkpointFile,metadataFile)
%LOADJANUARYPHASEV1CHECKPOINT Select existing primary-fraction frozen parameters.
% No neural-data-dependent selection. Return all primary decoder donors separately.
archive=load(checkpointFile,'result'); result=archive.result;
assert(strcmp(result.status,'complete'),'unifiedV1:neural:IncompleteModel','Finalized checkpoint must be complete.');
metadata=load(metadataFile,'analysisBlockID','datastruct');
match=false(numel(metadata.datastruct),1);
for k=1:numel(match)
    dateLabel=scalarSessionLabel(metadata.datastruct(k).date);
    runLabel=scalarSessionLabel(metadata.datastruct(k).run);
    match(k)=strcmp(dateLabel,"20240126") && strcmp(runLabel,"4");
end
session=find(match); assert(isscalar(session),'unifiedV1:neural:JanuarySession','Exact January R4 session must be unique.');
block=find(metadata.analysisBlockID==session); assert(isscalar(block),'unifiedV1:neural:JanuaryBlock','Exact January R4 block must be unique.');
cluster=find(arrayfun(@(c) any(c.blocks==block),result.clusters));
assert(isscalar(cluster),'unifiedV1:neural:JanuaryCluster','January block must belong to exactly one saved cluster.');
c=result.clusters(cluster).clusterID;
fraction=result.config.PrimaryFComplex; donors=result.config.PrimaryDecoders;
cases=repmat(struct('Donor',"",'FComplex',fraction,'Parameters',[], ...
    'FullFrozenParameters',[],'Checkpoint',"",'BaselineCheckpoint',""),numel(donors),1);
for d=1:numel(donors)
    use=find(cellfun(@(b) strcmp(b.decoder,donors{d}) && b.fComplex==fraction,result.best));
    assert(isscalar(use),'unifiedV1:neural:MissingFrozenFit','One primary finalized fit per donor required.');
    fit=result.best{use}; q=fit.parameters;
    assert(strcmp(fit.status,'complete') && fit.exitflag>0 && all(fit.baselineExitflag>0) && ...
        numel(q)==10 && all(isfinite(q)) && isequal(q(1:6),fit.baselineParameters), ...
        'unifiedV1:neural:InvalidFrozenFit','Converged frozen-baseline parameters required.');
    cases(d).Donor=string(donors{d});
    cases(d).Parameters=struct('visualGain',q(c),'gOpto',q(c+6),'etaNorm',q(10));
    cases(d).FullFrozenParameters=q;
    cases(d).Checkpoint=string(fit.checkpoint);
    cases(d).BaselineCheckpoint=string(fit.baselineCheckpoint);
end
context=struct('CheckpointFile',char(checkpointFile),'MetadataFile',char(metadataFile), ...
    'SessionID',session,'BlockIndex',block,'ClusterID',c,'Cases',cases, ...
    'Selection','Saved primary fraction, all configured primary parameter donors; no ranking/selection on neural data', ...
    'IgnoredDownstream','SigmaRel, SigmaRaw and decoder weights do not enter the neural observable');
end

function label=scalarSessionLabel(value)
% Empty records and aggregate multi-run vectors are not single session labels.
% Do not use ANY to convert a group containing run 4 into the exact R4 session.
label="";
if ischar(value) && ~isempty(value) && isvector(value)
    label=string(value(:)');
elseif isstring(value) && isscalar(value) && ~ismissing(value)
    label=value;
elseif isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value) && value==fix(value)
    label=string(value);
end
end
