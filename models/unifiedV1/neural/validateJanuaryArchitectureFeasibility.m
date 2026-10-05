function result=validateJanuaryArchitectureFeasibility()
%VALIDATEJANUARYARCHITECTUREFEASIBILITY ONE interactive command; no fits/bootstraps.
neural=fileparts(mfilename('fullpath')); repo=fileparts(fileparts(fileparts(neural)));
oldPath=path; cleanup=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
files={'makeUpstreamContrastBasis','upstreamContrastFactors','sweepUpstreamFeasibility', ...
    'runJanuaryArchitectureFeasibility','plotJanuaryArchitectureFeasibility','writeJanuaryFeasibilityReview'};
for k=1:numel(files)
    issues=checkcode(which(files{k}),'-id'); if ~isempty(issues), disp(issues); end
end
checks=runtests(fullfile(neural,'tests','testJanuaryArchitectureFeasibility.m'));
disp(checks); assertSuccess(checks);
result=runJanuaryArchitectureFeasibility();
out=fullfile(repo,'outputs','unifiedV1Phase','architecture-feasibility');
validation=struct('MATLABVersion',version,'TestsPassed',nnz([checks.Passed]), ...
    'TestsFailed',nnz([checks.Failed]),'TestsIncomplete',nnz([checks.Incomplete]), ...
    'FrozenReproductionMaxError',result.FrozenStateReproductionMaxError, ...
    'GridPoints',result.Sweep.TotalGridPoints,'Summary',table2struct(result.Sweep.Summary), ...
    'SignedConditionNonpositiveCertificates',result.Sweep.Certificate.ConditionNonpositiveOverDomain, ...
    'CombinedNonpositiveCertificate',result.Sweep.Certificate.CombinedNonpositiveOverDomain);
fid=fopen(fullfile(out,'validation.json'),'w'); assert(fid>=0);
closeFile=onCleanup(@() fclose(fid)); fprintf(fid,'%s\n',jsonencode(validation));
fprintf('FEASIBILITY_VALIDATED\n');
end
