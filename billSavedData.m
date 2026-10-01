function [data,ok,reason,divergence,oldReason] = billSavedData(m,row)
%BILLSAVEDDATA Use canonical saved merged observations on their native grids.
% Padding is storage only: absent bins never enter the likelihood.
data = struct(); ok = false; reason = ''; divergence = ''; oldReason = '';
xNames = {'xBaseline','xConOpto','xInconOpto'};
yNames = {'yBaseline','yConOpto','yInconOpto'};
xs = cell(1,3); ys = cell(1,3);
for c = 1:3
    x = m.(xNames{c})(row,:); y = m.(yNames{c})(row,:);
    if ~isreal(x) || ~isreal(y)
        reason = 'Complex contrast or observation';
    elseif any(isinf(x) | isinf(y))
        reason = 'Infinite contrast or observation';
    elseif ~isequal(isfinite(x),isfinite(y))
        reason = 'Unpaired finite contrast and observation';
    end
    if ~isempty(reason)
        reason = sprintf('%s/%s: %s.',xNames{c},yNames{c},reason);
        divergence = 'runBillOneBlock > savedData: finite x/y mask';
        oldReason = reason; return
    end
    valid = isfinite(x); x = x(valid); y = y(valid);
    if isempty(x)
        reason = 'No usable observations';
    elseif any(x<0)
        reason = 'Negative contrast';
    elseif any(y<0 | y>100)
        reason = 'Percentage outside [0,100]';
    end
    if ~isempty(reason)
        reason = sprintf('%s/%s: %s. x=%s; y=%s', ...
            xNames{c},yNames{c},reason,mat2str(x),mat2str(y));
        divergence = 'runBillOneBlock > savedData: observation validity';
        oldReason = reason; return
    end
    xs{c} = x; ys{c} = y;
    if isempty(divergence) && (numel(x)<3 || any(diff(x)<=0))
        divergence = 'runBillOneBlock > savedData: numel(x)<3 || any(diff(x)<=0)';
        oldReason = sprintf('%s=%s: legacy minimum-length/strict-order filter; not a simulator requirement.', ...
            xNames{c},mat2str(x));
    end
    if isempty(divergence) && c>1 && ~isequal(x,xs{1})
        divergence = 'runBillOneBlock > savedData: ~isequal(x,data.x)';
        oldReason = sprintf('%s=%s differs from xBaseline=%s; legacy common-grid requirement.', ...
            xNames{c},mat2str(x),mat2str(xs{1}));
    end
end
if isempty(divergence) && ~all(isfinite(m.fittedParams(row,1:12,1)))
    divergence = 'runBillOneBlock > savedData: finite Weibull parameters';
    oldReason = 'Legacy filter required finite Weibull parameters; these are not Bill inputs.';
end
width = max(cellfun(@numel,xs));
data.x = xs{1}; data.xByCondition = xs;
data.y = nan(3,width); data.total = zeros(3,width); data.valid = false(3,width);
for c = 1:3
    bins = 1:numel(xs{c});
    data.y(c,bins) = ys{c}; data.valid(c,bins) = true;
    totals = 20*ones(size(xs{c})); totals(xs{c}==0) = 40;
    data.total(c,bins) = totals;
end
data.success = data.y/100 .* data.total;
ok = true;
end
