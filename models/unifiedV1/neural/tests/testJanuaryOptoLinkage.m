function tests=testJanuaryOptoLinkage
tests=functiontests(localfunctions);
end
function setupOnce(t)
t.TestData.Path=path; addpath(fileparts(fileparts(mfilename('fullpath'))));
end
function teardownOnce(t)
path(t.TestData.Path);
end
function testProducerRuleAndExactScope(t)
[a,b]=parseJanuaryPatternIdentity('PK\ColSeries\20240126\O00000HE0016G075S00100C74.bmp',100);
verifyEqual(t,a,0); verifyEqual(t,b,"T0");
[a,b]=parseJanuaryPatternIdentity('PK/ColSeries/20240126/O09000HE0016G080S00100C64.bmp',100);
verifyEqual(t,a,90); verifyEqual(t,b,"T90");
[a,b]=parseJanuaryPatternIdentity('PK/ColSeries/20240127/O09000HE0016G080S00100C64.bmp',100);
verifyTrue(t,isnan(a)); verifyEqual(t,b,"UNRESOLVED");
[a,b]=parseJanuaryPatternIdentity('O09000HE0016G080S00100C64.bmp',100);
verifyTrue(t,isnan(a)); verifyEqual(t,b,"UNRESOLVED");
end
function testOffAndUnknown(t)
[a,b]=parseJanuaryPatternIdentity('',0); verifyTrue(t,isnan(a)); verifyEqual(t,b,"NONE");
[a,b]=parseJanuaryPatternIdentity('PK/LumSeries/Dot0125P00000L000HTInf.bmp',100);
verifyTrue(t,isnan(a)); verifyEqual(t,b,"UNRESOLVED"); % separate baseline raster evidence needed
end
function testExactMatchingNoInterpolation(t)
b=fixture([0 6 9 11 40]); o=fixture([0 8 12 14 40]);
m=matchJanuaryVisualConditions(b,o);
verifyEqual(t,m.R2Condition,[1;NaN;NaN;NaN;5]);
end
function testPositionTimingAndAmbiguity(t)
b=fixture([0 40]); o=b; o.StimPosCond(1,2)=1;
m=matchJanuaryVisualConditions(b,o); verifyTrue(t,isnan(m.R2Condition(2)));
o=b; o.DurationTOn(2)=301; m=matchJanuaryVisualConditions(b,o);
verifyTrue(t,isnan(m.R2Condition(2)));
b=fixture([40 40]); o=fixture(40); m=matchJanuaryVisualConditions(b,o);
verifyTrue(t,isnan(m.R2Condition)); verifyEqual(t,m.MatchStatus,"ambiguous baseline; not merged");
end
function testMissingVisualMetadataRejected(t)
b=fixture(40); verifyError(t,@() matchJanuaryVisualConditions(rmfield(b,'GaborSF'),b), ...
    'unifiedV1:neural:MatchFields');
end
function s=fixture(contrast)
n=numel(contrast); z=zeros(1,n);
s=struct('TypeCond',z+3,'GaborOrt',z,'StimCon',contrast,'GaborSize',z+2, ...
    'GaborSF',z+2,'GaborPhase',z,'IncorTarCon',z+100,'StimPosCond',zeros(2,n), ...
    'DurationPreTOn',z+120,'DurationTOn',z+300,'DurationSearchMin',z+25, ...
    'DurationSearchMax',z+500,'DurationPostTon',z+300);
end

function testBaselineUsesUnwarpedReferenceAndPreservesMaps(t)
TS.Header.Conditions=fixture(zeros(1,11));
TS.Header.Conditions.ProjImg=repmat({''},1,11);
TS.Header.Imaging=struct('SizePxl',0.016058823529411768);
TS.Header.Index.iBLKTrial=1:11;
TS.Header.Index.iValidBLKCond=num2cell(1:11);
TS.Header.Index.iValidBLKTrialCond=num2cell(1:11);
TS.Trial=repmat(struct('CurrCond',1,'Outcome',10,'FlagOIBLK',1),11,1);
data=zeros(512,512,11); W=zeros(512); W(1,1)=2; mask=false(512); mask(1,1)=true;
for c=1:11
    TS.Trial(c).CurrCond=c; data(1,1,c)=c; data(2,2,c)=1000;
end
b=extractJanuaryBaseline(data,TS,'synthetic',W,mask);
verifyEqual(t,b.Behavior.Maps,data);
verifyEqual(t,b.NormalizedProjection,(1:11)');
verifyEqual(t,b.DiagnosticProjection.Unnormalized,2*(1:11)');
verifyEqual(t,b.Behavior.TrialCount,ones(11,1));
verifyEqual(t,b.ReferenceMap,W);
end
