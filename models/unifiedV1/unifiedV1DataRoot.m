function dataRoot = unifiedV1DataRoot()
% Platform mount point for the same shared storage; no filesystem probing.
if ispc
    dataRoot = '\\172.17.49.6\data';
elseif isunix
    dataRoot = '/eslab/data';
else
    error('unifiedV1:Platform','No default shared-data root for this platform.');
end
end
