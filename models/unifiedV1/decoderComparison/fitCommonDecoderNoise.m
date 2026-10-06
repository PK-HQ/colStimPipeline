function fit=fitCommonDecoderNoise(signedDV,success,total,cluster,canonicalDV,bounds)
% Existing Gaussian task link and measured binomial NLL; three sigmaRel only.
validateattributes(signedDV,{'numeric'},{'column','real','finite'});
assert(isequal(size(signedDV),size(success),size(total),size(cluster)) && ...
    all(total>0 & total==fix(total)) && all(success>=0 & success<=total & success==fix(success)) && ...
    all(ismember(cluster,[1 2 3])),'unifiedV1:decoder:Counts','Valid actual counts/cluster required.');
assert(isfinite(canonicalDV) && canonicalDV>0 && isequal(bounds,[.01 100]));
sigma=zeros(1,3); values=zeros(1,3); flags=zeros(1,3); hits=false(1,3); profiles=table();
logBounds=log(bounds); grid=linspace(logBounds(1),logBounds(2),101);
for c=1:3
    use=cluster==c; assert(any(use)); fun=@(x) nll(signedDV(use),success(use),total(use),exp(x)*canonicalDV);
    score=arrayfun(fun,grid); [best,where]=min(score); chosen=grid(where); flag=NaN;
    candidates=find(score(2:end-1)<=score(1:end-2) & score(2:end-1)<=score(3:end))+1;
    candidates=unique([where candidates]);
    for j=candidates
        lo=grid(max(1,j-1)); hi=grid(min(numel(grid),j+1));
        if hi>lo
            [x,value,exit]=fminbnd(fun,lo,hi,optimset('Display','off','TolX',1e-8));
            if value<best, best=value; chosen=x; flag=exit; end
        end
    end
    sigma(c)=exp(chosen); values(c)=best; flags(c)=flag;
    hits(c)=min(abs(chosen-logBounds))<1e-5;
    profiles=[profiles;table(repmat(c,101,1),exp(grid(:)),score(:), ...
        'VariableNames',{'PowerCluster','sigmaRel','NLL'})]; %#ok<AGROW>
end
fit=struct('sigmaRel',sigma,'sigmaRaw',sigma*canonicalDV,'NLL',sum(values), ...
    'ClusterNLL',values,'Bounds',bounds,'BoundHits',hits,'ExitFlags',flags, ...
    'Profiles',profiles,'FreeParameterCount',3,'UpstreamFreeParameterCount',0, ...
    'Optimization','Deterministic full-log-domain101-point screen; all local basins refined by fminbnd; endpoints retained.');
end
function value=nll(dv,k,n,sigma)
p=min(max(.5*erfc(-dv/sigma/sqrt(2)),1e-10),1-1e-10);
value=-sum(k.*log(p)+(n-k).*log1p(-p));
end
