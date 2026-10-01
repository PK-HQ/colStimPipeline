function audit = auditUnifiedV1Memory(encoder,fullCaches,cheapCaches,data,owners,blocks)
% Logical unique-cache footprint; MATLAB may share copy-on-write storage.
names = {'encoder (visual basis, pools, frozen weights)'};
value = encoder; info = whos('value'); bytes = info.bytes;
largestBytes = 0; largestName = ''; largestSize = [];
for j = find(owners==1:numel(owners))
    groups = {fullCaches{j},cheapCaches{j}};
    groupNames = {'full','fit'};
    for k = 1:2
        value = groups{k}; info = whos('value');
        names{end+1} = sprintf('%s cache, block %d',groupNames{k},blocks(j)); %#ok<AGROW>
        bytes(end+1) = info.bytes; %#ok<AGROW>
        fields = {'energy','pool','drive','drivePool','weights','mass'};
        for f = 1:numel(fields)
            arrays = groups{k}.(fields{f});
            if ~iscell(arrays), arrays = {arrays}; end
            for a = 1:numel(arrays)
                value = arrays{a}; info = whos('value');
                if info.bytes>largestBytes
                    largestBytes = info.bytes; largestSize = size(value);
                    largestName = sprintf('%s cache block %d: %s{%d}',groupNames{k},blocks(j),fields{f},a);
                end
            end
        end
    end
end
contrasts = [];
for j = 1:numel(data)
    contrasts = [contrasts data{j}.xByCondition{:}]; %#ok<AGROW>
end
audit = struct('requestedBlocks',blocks,'visualBasisStimuli',2, ...
    'nativeVisualStimuli',2*numel(unique(contrasts)), ...
    'cacheSizes',table(string(names(:)),bytes(:)/2^20,'VariableNames',{'Cache','MiB'}), ...
    'totalCacheMiB',sum(bytes)/2^20,'largestArray',largestName, ...
    'largestArraySize',largestSize,'largestArrayMiB',largestBytes/2^20, ...
    'baselineFreeParameters',numel(blocks),'optoFreeParameters',numel(blocks)+1, ...
    'deterministicLikelihood',true,'contrastChunkSize',4);
% Conservative algebra-workspace estimate: five simultaneous chunk arrays.
audit.algebraWorkspaceEstimateMiB = 5*size(fullCaches{1}.weights,1)*4*8/2^20;
fprintf('\nMemory/computation audit | blocks %s\n',mat2str(blocks));
fprintf('Cached visual stimuli: 2 unit-contrast orientations; %d native category/contrast combinations use exact quadratic scaling.\n', ...
    audit.nativeVisualStimuli);
disp(audit.cacheSizes);
fprintf('Total unique cache footprint: %.2f MiB (logical; copy-on-write may share storage).\n',audit.totalCacheMiB);
fprintf('Largest individual cached array: %s, %s, %.2f MiB.\n', ...
    largestName,mat2str(largestSize),audit.largestArrayMiB);
fprintf('Algebra workspace estimate: %.2f MiB; at most 4 contrasts per batch.\n',audit.algebraWorkspaceEstimateMiB);
fprintf('Free parameters: %d baseline sigma, frozen before %d opto parameters.\n', ...
    audit.baselineFreeParameters,audit.optoFreeParameters);
fprintf('Likelihood: deterministic analytic Gaussian CDF and binomial NLL; no Monte Carlo.\n\n');
end
