function diagnostics = summarizeJanuaryForwardComparison(comparison)
%SUMMARIZEJANUARYFORWARDCOMPARISON Descriptive, non-fitted paired correlations.
% Exact tied ranks, no Statistics Toolbox, no p-values or decoder ranking.
donors=unique(comparison.ParameterDonor,'stable');
template=struct('ParameterDonor',"",'Scope',"",'Orientation',NaN, ...
    'N',0,'Pearson',NaN,'Spearman',NaN, ...
    'SignAgreementFraction',NaN,'NonzeroSignPairs',0);
rows=repmat(template,6*numel(donors),1); rowIndex=0;
for d=1:numel(donors)
    for mode=1:2
        for orientation=[NaN 0 90]
            use=comparison.ParameterDonor==donors(d);
            if mode==1
                use=use & comparison.ComparisonScope=="fully-represented";
                model=comparison.MatchedModelObservable;
                scope="fully-represented";
            else
                use=use & comparison.VisualRepresentable;
                model=comparison.VisualOnlyCounterfactual;
                scope="visual-component-only; unresolved active opto excluded from model";
            end
            if isfinite(orientation), use=use & comparison.GaborOrt==orientation; end
            empirical=comparison.NormalizedProjection;
            use=use & isfinite(empirical) & isfinite(model);
            x=empirical(use); y=model(use);
            row=struct('ParameterDonor',donors(d),'Scope',scope,'Orientation',orientation, ...
                'N',numel(x),'Pearson',pairedCorrelation(x,y), ...
                'Spearman',pairedCorrelation(tiedRanks(x),tiedRanks(y)), ...
                'SignAgreementFraction',NaN,'NonzeroSignPairs',0);
            valid=x~=0 & y~=0; row.NonzeroSignPairs=nnz(valid);
            if any(valid), row.SignAgreementFraction=mean(sign(x(valid))==sign(y(valid))); end
            rowIndex=rowIndex+1; rows(rowIndex)=row;
        end
    end
end
diagnostics=struct2table(rows);
end
function r=pairedCorrelation(x,y)
r=NaN; if numel(x)<3, return; end
x=x(:)-mean(x); y=y(:)-mean(y); denominator=sqrt(sum(x.^2)*sum(y.^2));
if denominator>0, r=sum(x.*y)/denominator; end
end
function ranks=tiedRanks(x)
ranks=zeros(size(x)); [sorted,order]=sort(x);
first=1;
while first<=numel(x)
    last=first; while last<numel(x) && sorted(last+1)==sorted(first), last=last+1; end
    ranks(order(first:last))=(first+last)/2; first=last+1;
end
end
