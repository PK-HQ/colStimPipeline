function result=validateJanuaryFrozenUpstream()
%VALIDATEJANUARYFROZENUPSTREAM One diagnostic-only interactive runtime command.
% No fitting, bootstrap, objective surface or behavioral decoder evaluation.
neural=fileparts(mfilename('fullpath')); root=fileparts(fileparts(fileparts(neural)));
oldPath=path; cleanup=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
for name={'frozenUpstreamContrast','runJanuaryFrozenUpstream','testJanuaryFrozenUpstream'}
    if strcmp(name{1},'testJanuaryFrozenUpstream')
        file=fullfile(neural,'tests',[name{1} '.m']);
    else
        file=which(name{1});
    end
    issues=checkcode(file,'-id');
    if ~isempty(issues), disp(issues); end
end
checks=runtests(fullfile(neural,'tests','testJanuaryFrozenUpstream.m'));
disp(checks); assertSuccess(checks);
result=runJanuaryFrozenUpstream();
out=fullfile(root,'outputs','unifiedV1Phase','frozen-upstream-pooled-c0');
validation=struct('MATLABVersion',version,'TestsPassed',nnz([checks.Passed]), ...
    'TestsFailed',nnz([checks.Failed]),'TestsIncomplete',nnz([checks.Incomplete]), ...
    'SignedReproductionMaxError',result.SignedReproductionMaxError);
fid=fopen(fullfile(out,'validation.json'),'w'); assert(fid>=0);
closeFile=onCleanup(@() fclose(fid)); fprintf(fid,'%s\n',jsonencode(validation));
disp(result.Comparison);
fprintf('FROZEN_UPSTREAM_COMPLETE\n');
end
