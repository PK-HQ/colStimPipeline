function matches = matchJanuaryVisualConditions(baseline,opto)
%MATCHJANUARYVISUALCONDITIONS Exact saved visual inputs, no interpolation.
% Projector fields deliberately differ. Timing and distractor contrast must match.
fields={'TypeCond','GaborOrt','StimCon','GaborSize','GaborSF','GaborPhase', ...
    'IncorTarCon','StimPosCond','DurationPreTOn','DurationTOn', ...
    'DurationSearchMin','DurationSearchMax','DurationPostTon'};
assert(all(isfield(baseline,fields)) && all(isfield(opto,fields)), ...
    'unifiedV1:neural:MatchFields','All explicit visual/timing fields are required.');
nb=numel(baseline.StimCon); no=numel(opto.StimCon);
bc=nan(no,1); status=repmat("unmatched exact visual grid",no,1);
for c=1:no
    hit=false(nb,1);
    for b=1:nb
        same=true;
        for k=1:numel(fields)
            name=fields{k}; x=baseline.(name); y=opto.(name);
            assert(size(x,2)==nb && size(y,2)==no, ...
                'unifiedV1:neural:MatchShape','Saved fields must be columns by condition.');
            same=same && isequaln(double(x(:,b)),double(y(:,c))) && ...
                all(isfinite(double(x(:,b)))) && all(isfinite(double(y(:,c))));
        end
        hit(b)=same;
    end
    if nnz(hit)==1, bc(c)=find(hit); status(c)="exact visual match";
    elseif nnz(hit)>1, status(c)="ambiguous baseline; not merged";
    end
end
matches=table((1:no)',bc,status,'VariableNames', ...
    {'R4Condition','R2Condition','MatchStatus'});
end
