function d=describeJanuaryPairs(empirical,predicted)
%DESCRIBEJANUARYPAIRS Descriptive paired metrics in the supplied common units.
assert(isnumeric(empirical) && isnumeric(predicted) && numel(empirical)==numel(predicted));
x=empirical(:); y=predicted(:); use=isfinite(x) & isfinite(y); x=x(use); y=y(use);
d=struct('N',numel(x),'Pearson',NaN,'Spearman',NaN,'RMSE',NaN, ...
    'MAE',NaN,'SignAgreement',NaN,'NonzeroSignPairs',0);
if isempty(x), return; end
d.Pearson=correlation(x,y); d.Spearman=correlation(ranks(x),ranks(y));
d.RMSE=sqrt(mean((y-x).^2)); d.MAE=mean(abs(y-x));
nz=x~=0 & y~=0; d.NonzeroSignPairs=nnz(nz);
if any(nz), d.SignAgreement=mean(sign(x(nz))==sign(y(nz))); end
end
function r=correlation(x,y)
r=NaN; if numel(x)<3, return; end
x=x-mean(x); y=y-mean(y); den=sqrt(sum(x.^2)*sum(y.^2));
if den>0, r=sum(x.*y)/den; end
end
function r=ranks(x)
r=zeros(size(x)); [sorted,order]=sort(x); first=1;
while first<=numel(x)
    last=first; while last<numel(x) && sorted(last+1)==sorted(first), last=last+1; end
    r(order(first:last))=(first+last)/2; first=last+1;
end
end
