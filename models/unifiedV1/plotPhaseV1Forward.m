function paths = plotPhaseV1Forward(base,caches,fComplex,outputDir)
% Geometry and identical unit perturbations, independent of fitted parameters.
codes = {'Columnar','FeatureSF','FeatureSFPhase'};
labels = {'Columnar','Feature-SF','Feature-SF+Phase'};
projection = zeros(3,2); pool = projection; relative = projection; canonicalDV = zeros(3,1);
for d = 1:3
    index = find(cellfun(@(c) c.fComplex==fComplex && strcmp(c.decoder,codes{d}),caches));
    assert(isscalar(index)); q = caches{index}.unitProjection;
    projection(d,:) = [q.T0 q.T90]; pool(d,:) = [q.poolT0 q.poolT90];
    relative(d,:) = [q.T0RelativeToVisual q.T90RelativeToVisual]; canonicalDV(d) = q.canonicalVisualDV;
    if d==1, spatialWeight = caches{index}.spatialWeight;
    else, assert(max(abs(caches{index}.spatialWeight-spatialWeight),[],'all')<1e-12); end
end
p = base.params; axisMM = ((1:p.nPixels)-(p.nPixels+1)/2)*p.mmPerPixel;
% Fixed canonical pre-normalization visual population profile, not an opto weight.
envelope = zeros(p.nPixels);
for v = 1:2
    density = fComplex*base.complex{v}+(1-fComplex)*mean(base.simple{v},5);
    envelope = envelope+mean(mean(density,4),3)/2;
end
envelope = envelope/max(envelope(:));
fig = figure('Color','w','Visible','off','Position',[40 40 1850 950]);
tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
colors = [.85 .2 .1;.1 .35 .85]; markers = {'o','^'}; angle = linspace(0,2*pi,361);
for t = 1:2
    ax = nexttile; imagesc(ax,axisMM,axisMM,envelope); axis(ax,'image'); axis(ax,'xy');
    colormap(ax,gray(256)); caxis(ax,[0 1]); hold(ax,'on'); colorbar(ax);
    plot(ax,2.5*cos(angle),2*sin(angle),'k-','LineWidth',1.3);
    candidate = base.columnGeometry.candidateLocationsMM{t}; sites = base.columnLocationsMM{t};
    scatter(ax,candidate(:,1),candidate(:,2),45,colors(t,:),markers{t},'LineWidth',1.1);
    scatter(ax,sites(:,1),sites(:,2),26,colors(t,:),markers{t},'filled');
    other = base.columnLocationsMM{3-t};
    scatter(ax,other(:,1),other(:,2),20,colors(3-t,:),markers{3-t});
    xlim(ax,[-2.7 2.7]); ylim(ax,[-2.2 2.2]); xlabel(ax,'Cortical x (mm)'); ylabel(ax,'Cortical y (mm)');
    title(ax,sprintf('T%d: 35 candidates (open), central 20 (filled)',90*(t-1)));
end
ax = nexttile; hold(ax,'on');
for t = 1:2
    candidate = base.columnGeometry.candidateLocationsMM{t}; sites = base.columnLocationsMM{t};
    plot(ax,sort(vecnorm(candidate,2,2)),(1:35)/35,':','Color',colors(t,:),'LineWidth',2);
    plot(ax,sort(vecnorm(sites,2,2)),(1:20)/20,'-','Color',colors(t,:),'LineWidth',1.5);
end
xlabel(ax,'Distance from visual center (mm)'); ylabel(ax,'Cumulative fraction');
legend(ax,{'T0 candidates','T0 selected','T90 candidates','T90 selected'},'Location','southeast');
title(ax,'Central selection; T0/T90 radial CDFs coincide');
ax = nexttile; bar(ax,projection); xticks(ax,1:3); xticklabels(ax,labels);
ylabel(ax,'Raw signed direct projection (DV numerator)');
legend(ax,{'T0','T90'},'Location','best'); title(ax,'Same unit perturbation; no fitted gOpto');
ax = nexttile; bar(ax,pool); xticks(ax,1:3); xticklabels(ax,labels);
ylabel(ax,'Mean unit normalization-pool contribution');
legend(ax,{'T0','T90'},'Location','best'); title(ax,'Identical population pool for every readout');
ax = nexttile; imagesc(ax,axisMM,axisMM,spatialWeight); axis(ax,'image'); axis(ax,'xy');
colormap(ax,parula(256)); caxis(ax,[0 1]); colorbar(ax); hold(ax,'on');
plot(ax,2.5*cos(angle),2*sin(angle),'w-','LineWidth',1.2);
sigmaMM = p.stimulusSigmaDegrees*p.pixelsPerDegree*p.mmPerPixel;
title(ax,sprintf('Common decoder spatial factor | sigma %.3g mm',sigmaMM));
xlabel(ax,'Cortical x (mm)'); ylabel(ax,'Cortical y (mm)');
ax = nexttile; bar(ax,relative); xticks(ax,1:3); xticklabels(ax,labels);
ylabel(ax,'Raw projection / canonical visual DV'); legend(ax,{'T0','T90'},'Location','best');
title(ax,'Relative diagnostic only; weights stay unrescaled');
ax = nexttile; bar(ax,canonicalDV); xticks(ax,1:3); xticklabels(ax,labels);
ylabel(ax,'Mean correct-signed canonical visual DV');
title(ax,{'Visual only: 100% contrast, gain 1','Measured projections; no ordering enforced'});
sgtitle(sprintf('Central column geometry and same-perturbation forward diagnostic | fComplex %.2f',fComplex));
paths = {fullfile(outputDir,'00-geometry-and-unit-perturbation.png'), ...
    fullfile(outputDir,'00-geometry-and-unit-perturbation.pdf')};
exportgraphics(fig,paths{1},'Resolution',180); exportgraphics(fig,paths{2},'ContentType','vector'); close(fig);
fprintf('Pre-fit geometry/forward figure: %s\n',paths{1});
end
