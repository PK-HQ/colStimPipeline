function fit=fitJanuaryNestedModels(evaluate,observed,L,n0,bounds,gridCount)
%FITJANUARYNESTEDMODELS Bounded fits, full-domain grid and refined profiles.
% Coordinate convention inherited from phaseV1FitJob: log1p(g), linear eta.
% No new scientific parameterization; reported values are always physical.
if nargin<6, gridCount=25; end
validateattributes(gridCount,{'numeric'},{'scalar','integer','>=',9});
assert(isequal(size(bounds),[2 2]) && all(bounds(2,:)>bounds(1,:)) && ...
    all(n0>=bounds(1,:) & n0<=bounds(2,:)));
observed=observed(:); assert(numel(observed)==8 && all(isfinite(observed)));
assert(isequal(size(L),[8 8]) && all(isfinite(L(:))));
lo=[log1p(bounds(1,1)) bounds(1,2)];
hi=[log1p(bounds(2,1)) bounds(2,2)];
toUnit=@(p) ([log1p(p(1)) p(2)]-lo)./(hi-lo);
fromUnit=@(u) [expm1(lo(1)+u(1)*(hi(1)-lo(1))) lo(2)+u(2)*(hi(2)-lo(2))];
u0=toUnit(n0);
objective=@loss;
template=struct('Model',"",'Parameters',[],'Prediction',[], ...
    'Objective',NaN,'SSE',NaN,'Starts',[],'BestExitFlag',NaN, ...
    'Status',"",'BoundHits',[]);
models=repmat(template,4,1);
models(1)=pack("N0",n0,table(),NaN,"Untouched checkpoint");
% Full scientifically allowed domain including both endpoints and N0.
ug=unique([linspace(0,1,gridCount) u0(1)]);
ue=unique([linspace(0,1,gridCount) u0(2)]);
surface=zeros(numel(ue),numel(ug));
fprintf('Evaluating full-domain %dx%d objective grid...\n',numel(ug),numel(ue));
for j=1:numel(ue)
    for i=1:numel(ug), surface(j,i)=objective([ug(i) ue(j)]); end
    if mod(j,5)==0, fprintf('Surface row %d/%d\n',j,numel(ue)); drawnow; end
end
[~,gi]=min(abs(ug-u0(1))); [~,ei]=min(abs(ue-u0(2)));
[n1,starts1]=profileMinimum(1,u0(2),ug,surface(ei,:),u0(1));
[n2,starts2]=profileMinimum(2,u0(1),ue,surface(:,gi)',u0(2));
models(2)=pack("N1",fromUnit([n1 u0(2)]),starts1,bestFlag(starts1),"Grid-bracketed bounded scalar minimum");
models(3)=pack("N2",fromUnit([u0(1) n2]),starts2,bestFlag(starts2),"Grid-bracketed bounded scalar minimum");
% Independent starts: checkpoint, two nested optima, best grid local minima,
% plus full-domain corners. Grid/boundary candidates are retained explicitly.
[jj,ii]=find(surface==min(surface(:)),1);
seeds=[u0;n1 u0(2);u0(1) n2;ug(ii) ue(jj);0 0;0 1;1 0;1 1];
local=[];
for j=1:numel(ue)
    for i=1:numel(ug)
        neighbors=surface(max(1,j-1):min(end,j+1),max(1,i-1):min(end,i+1));
        if surface(j,i)<=min(neighbors(:)), local=[local;surface(j,i) ug(i) ue(j)]; end %#ok<AGROW>
    end
end
if ~isempty(local)
    local=sortrows(local,1); seeds=[seeds;local(1:min(4,size(local,1)),2:3)];
end
seeds=unique(seeds,'rows','stable'); records=table(); best=u0; bestValue=objective(best);
options=optimset('Display','off','MaxFunEvals',600,'MaxIter',400,'TolX',1e-6,'TolFun',1e-9*max(models(1).Objective,realmin));
for s=1:size(seeds,1)
    start=seeds(s,:); startValue=objective(start);
    [candidate,~,flag,out]=fminsearch(@penalty,start,options);
    candidate=min(1,max(0,candidate)); value=objective(candidate);
    if startValue<value, candidate=start; value=startValue; flag=0; end
    records=[records;record("N3",start,candidate,startValue,value,flag,out.funcCount,string(out.message))]; %#ok<AGROW>
    if value<bestValue, best=candidate; end
    fprintf('N3 start %d/%d: objective %.9g; exit %d\n',s,size(seeds,1),value,flag); drawnow;
end
% Add a denser neighborhood around the provisional N3 optimum to the
% full-domain axes, retaining all broad-domain samples and N0 coordinates.
radius=2/(gridCount-1);
ug=unique([ug linspace(max(0,best(1)-radius),min(1,best(1)+radius),13) best(1)]);
ue=unique([ue linspace(max(0,best(2)-radius),min(1,best(2)+radius),13) best(2)]);
surface=zeros(numel(ue),numel(ug));
for j=1:numel(ue)
    for i=1:numel(ug), surface(j,i)=objective([ug(i) ue(j)]); end
    if mod(j,5)==0, fprintf('Refined surface row %d/%d\n',j,numel(ue)); drawnow; end
end
% Refined 1D profiles minimize over the other physical parameter, including
% endpoint candidates and every detected coarse-grid local basin.
pg=zeros(numel(ug),1); pe=zeros(numel(ue),1);
argEta=pg; argG=pe; profileRecords=table();
for i=1:numel(ug)
    [u,rec]=profileMinimum(2,ug(i),ue,surface(:,i)',best(2));
    argEta(i)=u; pg(i)=objective([ug(i) u]); profileRecords=[profileRecords;rec]; %#ok<AGROW>
    if pg(i)<bestValue, best=[ug(i) u]; bestValue=pg(i); end
end
for j=1:numel(ue)
    [u,rec]=profileMinimum(1,ue(j),ug,surface(j,:),best(1));
    argG(j)=u; pe(j)=objective([u ue(j)]); profileRecords=[profileRecords;rec]; %#ok<AGROW>
    if pe(j)<bestValue, best=[u ue(j)]; bestValue=pe(j); end
end
% Polish any better point discovered by profiles, retaining its status.
start=best; startValue=objective(start);
[candidate,~,flag,out]=fminsearch(@penalty,start,options);
candidate=min(1,max(0,candidate)); value=objective(candidate);
if value>startValue, candidate=start; value=startValue; flag=0; end
records=[records;record("N3 profile polish",start,candidate,startValue,value,flag,out.funcCount,string(out.message))];
best=candidate;
models(4)=pack("N3",fromUnit(best),records,bestFlag(records),"Multistart plus full-domain grid and bounded profiles");
assert(models(2).Objective<=models(1).Objective+1e-10 && ...
    models(3).Objective<=models(1).Objective+1e-10 && ...
    models(4).Objective<=min([models(2:3).Objective])+1e-8, ...
    'unifiedV1:neural:NestedOptimization','Nested objective worsened; optimizer failure.');
g=expm1(lo(1)+ug*(hi(1)-lo(1))); eta=lo(2)+ue*(hi(2)-lo(2));
gProfile=table(g',pg,lo(2)+argEta*(hi(2)-lo(2)), ...
    'VariableNames',{'gOpto1','Objective','MinimizingEtaNorm'});
etaProfile=table(eta',pe,expm1(lo(1)+argG*(hi(1)-lo(1))), ...
    'VariableNames',{'etaNorm','Objective','MinimizingGOpto1'});
% Add exact fitted-coordinate profile points so minima aren't grid artifacts.
[ae,recG]=profileMinimum(2,best(1),ue,[],best(2));
[ag,recE]=profileMinimum(1,best(2),ug,[],best(1));
gProfile=[gProfile;table(models(4).Parameters(1),objective([best(1) ae]), ...
    fromEta(ae),'VariableNames',gProfile.Properties.VariableNames)];
etaProfile=[etaProfile;table(models(4).Parameters(2),objective([ag best(2)]), ...
    fromG(ag),'VariableNames',etaProfile.Properties.VariableNames)];
gProfile=sortrows(gProfile,'gOpto1'); etaProfile=sortrows(etaProfile,'etaNorm');
fit=struct('Models',models,'Bounds',bounds,'N0Parameters',n0, ...
    'GridGOpto1',g,'GridEtaNorm',eta,'GridObjective',surface, ...
    'GProfile',gProfile,'EtaProfile',etaProfile, ...
    'ProfileStarts',[profileRecords;recG;recE], ...
    'CoordinateConvention','Inherited log1p(gOpto1) and linear etaNorm scaled to unit bounds.', ...
    'SurfaceCoverage','Entire allowed domain, endpoints, N0 coordinates; 1D profiles bracket every detected grid basin.');

    function value=loss(u)
        residual=evaluate(fromUnit(u))-observed;
        whitened=L\residual; value=sum(whitened.^2);
        assert(isfinite(value) && value>=0);
    end
    function value=penalty(u)
        excess=max(-u,0)+max(u-1,0);
        if any(excess>0), value=1e10*(1+sum(excess.^2)); else, value=objective(u); end
    end
    function m=pack(name,theta,starts,flag,status)
        prediction=evaluate(theta); residual=prediction-observed;
        m=template; m.Model=name; m.Parameters=theta; m.Prediction=prediction;
        m.Objective=sum((L\residual).^2); m.SSE=sum(residual.^2);
        m.Starts=starts; m.BestExitFlag=flag; m.Status=status;
        unit=toUnit(theta); m.BoundHits=unit<1e-5 | unit>1-1e-5;
    end
    function [bestX,rec]=profileMinimum(which,fixed,axis,values,warm)
        if isempty(values)
            values=zeros(size(axis));
            for z=1:numel(axis), values(z)=lineLoss(axis(z)); end
        end
        candidates=unique([axis(1) axis(end) warm]);
        rec=table(); bestX=candidates(1); bestF=Inf;
        for z=1:numel(candidates)
            x=candidates(z); v=lineLoss(x);
            rec=[rec;record("Profile candidate",pair(x),pair(x),v,v,NaN,1,"Explicit endpoint/warm candidate")]; %#ok<AGROW>
            if v<bestF, bestX=x; bestF=v; end
        end
        for z=2:numel(axis)-1
            if values(z)<=values(z-1) && values(z)<=values(z+1) && ...
                    (values(z)<values(z-1) || values(z)<values(z+1))
                opts=optimset('Display','off','TolX',1e-6,'MaxFunEvals',120);
                [x,v,flag,out]=fminbnd(@lineLoss,axis(z-1),axis(z+1),opts);
                rec=[rec;record("Profile bracket",pair(axis(z)),pair(x),values(z),v,flag,out.funcCount,string(out.message))]; %#ok<AGROW>
                if v<bestF, bestX=x; bestF=v; end
            end
        end
        function u=pair(x)
            if which==1, u=[x fixed]; else, u=[fixed x]; end
        end
        function v=lineLoss(x), v=objective(pair(x)); end
    end
    function row=record(label,start,opt,startF,optF,flag,count,message)
        ps=fromUnit(start); po=fromUnit(opt);
        row=table(string(label),ps(1),ps(2),po(1),po(2),startF,optF,flag,count,message, ...
            'VariableNames',{'Search','StartGOpto1','StartEtaNorm','gOpto1','etaNorm', ...
            'StartObjective','OptimumObjective','ExitFlag','Evaluations','Message'});
    end
    function y=fromEta(x), y=lo(2)+x*(hi(2)-lo(2)); end
    function y=fromG(x), y=expm1(lo(1)+x*(hi(1)-lo(1))); end
end
function flag=bestFlag(t)
[~,k]=min(t.OptimumObjective); flag=t.ExitFlag(k);
end
