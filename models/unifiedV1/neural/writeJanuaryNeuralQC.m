function files = writeJanuaryNeuralQC(o,referenceGreen,sessionGreen,outputDir)
%WRITEJANUARYNEURALQC Display native maps, transformed ROI and diagnostics.
% No smoothing, subtraction, map normalization, or condition merging.
files=struct;
cm=[linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ...
    ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
f=figure('Visible','off','Color','w','Position',[100 100 1300 900]);
cleanup=onCleanup(@() close(f));
limit=max(abs(o.ReferenceMap(:))); if limit==0, limit=1; end
subplot(2,3,1); imagesc(referenceGreen); axis image off; colormap(gca,gray(256)); title('Reference green: 20240126R0');
subplot(2,3,2); imagesc(o.ReferenceMap); axis image off; colormap(gca,cm); caxis([-limit limit]); colorbar; title('Saved signed reference: 90 minus 0');
subplot(2,3,3); h=imagesc(o.SessionReferenceMap); set(h,'AlphaData',isfinite(o.SessionReferenceMap)); axis image off; colormap(gca,cm); caxis([-limit limit]); colorbar; title('Saved transform: reference to session');
subplot(2,3,4); imagesc(sessionGreen); axis image off; colormap(gca,gray(256)); title('Session green: 20240126R4');
subplot(2,3,5); imagesc(sessionGreen); axis image off; colormap(gca,gray(256)); hold on;
contour(double(o.SessionMask),[0.5 0.5],'y','LineWidth',1); title(sprintf('Nearest-neighbor ROI: %d pixels',nnz(o.SessionMask)));
subplot(2,3,6); imagesc(sessionGreen); axis image off; hold on;
% Truecolor overlay allows the underlying green to remain grayscale.
scaled=max(1,min(size(cm,1),round((o.SessionReferenceMap/limit+1)*(size(cm,1)-1)/2)+1));
scaled(~isfinite(scaled))=1;
overlay=reshape(cm(scaled(:),:),[size(scaled) 3]);
h=image(overlay); set(h,'AlphaData',0.65*double(o.SessionMask)); colormap(gca,gray(256));
title('Signed reference overlay: red = 90, blue = 0');
files.Registration=fullfile(outputDir,'januaryRegistrationQC.png');
print(f,files.Registration,'-dpng','-r120'); clear cleanup
maps=o.Behavior.Maps; meta=o.Behavior.ConditionMetadata;
n=size(maps,3); finite=maps(isfinite(maps));
if isempty(finite), limit=1; else, limit=max(abs(finite)); if limit==0, limit=1; end; end
f=figure('Visible','off','Color','w','Position',[100 100 1600 1050]);
cleanup=onCleanup(@() close(f));
for c=1:n
    subplot(ceil(n/6),6,c); imagesc(maps(:,:,c)); axis image off; colormap(gca,cm); caxis([-limit limit]);
    label=sprintf('c%d, n=%d',c,o.Behavior.TrialCount(c));
    if all(ismember({'GaborOrt','StimCon'},meta.Properties.VariableNames))
        label=sprintf('%s, ort=%g, con=%g',label,meta.GaborOrt(c),meta.StimCon(c));
    end
    title(label,'Interpreter','none','FontSize',8);
end
if n<ceil(n/6)*6
    subplot(ceil(n/6),6,n+1); axis off; colormap(gca,cm); caxis([-limit limit]);
    cb=colorbar; ylabel(cb,'Native dF/F (common scale)');
end
files.ConditionMaps=fullfile(outputDir,'januaryNativeConditionMaps.png');
print(f,files.ConditionMaps,'-dpng','-r120'); clear cleanup
p=o.DiagnosticProjection;
f=figure('Visible','off','Color','w','Position',[100 100 1300 500]);
cleanup=onCleanup(@() close(f));
subplot(1,2,1); plot(p.SavedConditionIndex,p.Unnormalized,'o'); xlabel('Exact saved condition'); ylabel('sum(M .* W)'); grid on; title('Diagnostic signed projection');
subplot(1,2,2);
if all(ismember({'GaborOrt','StimCon','ProjImg'},meta.Properties.VariableNames))
    group=string(meta.GaborOrt)+" deg | "+meta.ProjImg;
    groups=unique(group,'stable'); hold on;
    for k=1:numel(groups)
        rows=find(group==groups(k));
        scatter(double(meta.StimCon(rows)),p.Normalized(rows),35,'DisplayName',char(groups(k)));
        for j=rows', text(double(meta.StimCon(j)),p.Normalized(j),sprintf(' c%d',j),'FontSize',7); end
    end
    xlabel('Saved visual contrast (StimCon)'); legend('show','Interpreter','none','Location','best','FontSize',6);
else
    plot(p.SavedConditionIndex,p.Normalized,'o'); xlabel('Exact saved condition');
end
ylabel('sum(M .* W) / sum(abs(W))'); grid on; title('Diagnostic only: no condition merging');
files.Projections=fullfile(outputDir,'januaryDiagnosticProjections.png');
print(f,files.Projections,'-dpng','-r120'); clear cleanup
summary=meta;
summary.TrialCount=o.Behavior.TrialCount;
summary.Unnormalized=p.Unnormalized; summary.Normalized=p.Normalized;
summary.DataTrialSlices=cellfun(@(v) mat2str(v(:)'),o.Behavior.DataTrialSlices,'UniformOutput',false);
summary.TSTrials=cellfun(@(v) mat2str(v(:)'),o.Behavior.TSTrials,'UniformOutput',false);
files.Conditions=fullfile(outputDir,'januaryConditionProjections.csv'); writetable(summary,files.Conditions);
end
