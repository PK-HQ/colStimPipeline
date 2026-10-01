function [rows,comparison] = phaseV1Summary(result)
empty = struct('Decoder',"",'FComplex',NaN,'Primary',false,'BoundaryControl',false, ...
    'Cluster',NaN,'VisualGain',NaN,'SigmaRel',NaN,'SigmaRaw',NaN,'CanonicalVisualDV',NaN,'gOpto',NaN,'etaNorm',NaN, ...
    'BaselineNLL',NaN,'CongruentNLL',NaN,'IncongruentNLL',NaN,'TotalNLL',NaN, ...
    'WeibullNLL',NaN,'DeltaNLL',NaN,'GainBound',false,'SigmaRelBound',false, ...
    'OptoBound',false,'NormBound',false,'OrderingActive',false,'Converged',false);
rows = repmat(empty,3*numel(result.best),1);
total = struct('Decoder',"",'FComplex',NaN,'Primary',false,'BoundaryControl',false, ...
    'etaNorm',NaN,'TotalNLL',NaN,'WeibullNLL',NaN,'DeltaNLL',NaN, ...
    'Restart',NaN,'ExitFlag',NaN,'Converged',false,'AnyBound',false,'OrderingActive',false, ...
    'JointNLL',NaN,'JointImprovement',NaN);
comparison = repmat(total,numel(result.best),1);
for j = 1:numel(result.best)
    b = result.best{j}; q = b.parameters; primary = b.fComplex==result.config.PrimaryFComplex;
    assert(isfield(b,'noiseParameterization') && strcmp(b.noiseParameterization,'sigmaRel-v1'), ...
        'phaseV1:StaleCheckpoint','Raw-sigma checkpoints cannot be reported as sigmaRel; rerun calibration.');
    assert(isequal(b.sigmaRel,q(4:6)) && isequal(b.sigmaRaw,b.sigmaRel*abs(b.canonicalVisualDV)));
    converged = b.exitflag>0 && all(b.baselineExitflag>0);
    for c = 1:3
        k = (j-1)*3+c;
        rows(k).Decoder = string(b.decoder); rows(k).FComplex = b.fComplex;
        rows(k).Primary = primary; rows(k).BoundaryControl = b.fComplex==1;
        rows(k).Cluster = c; rows(k).VisualGain = q(c); rows(k).SigmaRel = b.sigmaRel(c);
        rows(k).SigmaRaw = b.sigmaRaw(c); rows(k).CanonicalVisualDV = b.canonicalVisualDV;
        rows(k).gOpto = q(c+6); rows(k).etaNorm = q(10);
        rows(k).BaselineNLL = b.conditionNLL(c,1); rows(k).CongruentNLL = b.conditionNLL(c,2);
        rows(k).IncongruentNLL = b.conditionNLL(c,3); rows(k).TotalNLL = sum(b.conditionNLL(c,:));
        rows(k).WeibullNLL = result.clusters(c).weibull.NLL; rows(k).DeltaNLL = rows(k).TotalNLL-rows(k).WeibullNLL;
        rows(k).GainBound = b.boundHits(c); rows(k).SigmaRelBound = b.SigmaRelBound(c);
        rows(k).OptoBound = b.boundHits(c+6); rows(k).NormBound = b.boundHits(10);
        rows(k).OrderingActive = b.orderingActive; rows(k).Converged = converged;
    end
    comparison(j).Decoder = string(b.decoder); comparison(j).FComplex = b.fComplex;
    comparison(j).Primary = primary; comparison(j).BoundaryControl = b.fComplex==1;
    comparison(j).etaNorm = q(10); comparison(j).TotalNLL = b.totalNLL;
    comparison(j).WeibullNLL = sum(arrayfun(@(c) c.weibull.NLL,result.clusters));
    comparison(j).DeltaNLL = b.totalNLL-comparison(j).WeibullNLL;
    comparison(j).Restart = b.restart; comparison(j).ExitFlag = b.exitflag;
    comparison(j).Converged = converged; comparison(j).AnyBound = any(b.boundHits);
    comparison(j).OrderingActive = b.orderingActive;
    if ~isempty(b.joint), comparison(j).JointNLL = b.joint.NLL; comparison(j).JointImprovement = b.joint.improvement; end
end
rows = struct2table(rows); comparison = struct2table(comparison);
end
