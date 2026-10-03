function [target,label,evidence] = parseJanuaryPatternIdentity(projImg,gain)
%PARSEJANUARYPATTERNIDENTITY Audited January names, not a general filename guess.
% Producer: getColumnarBitmapV4 -> generateBitmap -> convertForProjectorGPT.
% O%05g stores ort*100. Exact dated source BMPs equal the run4 copies (SHA256).
validateattributes(gain,{'numeric'},{'real','scalar','finite','nonnegative'});
assert(ischar(projImg) || (isstring(projImg) && isscalar(projImg) && ~ismissing(projImg)), ...
    'unifiedV1:neural:PatternString','Expected one saved ProjImg string.');
target=NaN; label="UNRESOLVED"; evidence="Outside audited January pattern set";
if gain==0
    label="NONE"; evidence="Saved ProjImgGain=0"; return
end
name=strrep(char(projImg),'\','/');
known={'PK/ColSeries/20240126/O00000HE0016G075S00100C74.bmp', ...
       'PK/ColSeries/20240126/O09000HE0016G080S00100C64.bmp'};
which=find(strcmp(name,known));
if isempty(which), return; end
token=regexp(name,'/O([0-9]{5})HE','tokens','once');
target=str2double(token{1})/100;
assert(target==90*(which-1),'unifiedV1:neural:PatternRule','Audited producer rule changed.');
label=string(sprintf('T%d',target));
evidence="Producer ort*100; saved block36 orts=[0 90]; exact ColSeries/run4 bitmap equality";
end
