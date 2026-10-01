function [paths,maps] = plotUnifiedV1PowerClusters(result,encoder,cache)
% Four compact scientific summaries; spatial pooling is visualization only.
colors = [0.1 0.1 0.1;0.82 0.12 0.16;0.05 0.20 0.75];
conditionNames = {'Baseline','Con-Opto','Incon-Opto'};
paths = cell(4,2);

fig = figure('Color','w','Visible','off','Position',[100 100 1100 950]);
drawBox([.10 .85 .33 .085],{'Visual stimulus','effective contrast: visualGain \times contrast'},[.90 .94 1]);
drawBox([.57 .85 .33 .085],{'Optostimulation pattern','effective drive: gOpto \times template'},[1 .93 .86]);
drawBox([.23 .69 .54 .09],{'V1 population','orientation \times spatial frequency \times space'},[.93 .94 .96]);
arrow([.265 .39],[.85 .78]); arrow([.735 .61],[.85 .78]);
drawBox([.23 .53 .54 .10],{'Divisive normalization', ...
    '(visual energy + gOpto drive) / (visual pool + etaNorm gOpto opto pool + G50)'},[.91 .96 .92]);
arrow([.5 .5],[.69 .63]);
annotation(fig,'textbox',[.29 .47 .42 .04],'String','Perturbed V1 population', ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',13);
drawBox([.07 .34 .38 .09],{'Columnar decoder','Pool SF identity within orientation'},[.89 .94 1]);
drawBox([.55 .34 .38 .09],{'Feature-conjunction decoder','Frozen visual-task weights over orientation, SF and space'},[1 .92 .89]);
arrow([.40 .26],[.53 .43]); arrow([.60 .74],[.53 .43]);
drawBox([.30 .20 .40 .07],{'Decision variable (DV)'},[.95 .95 .96]);
arrow([.26 .40],[.34 .27]); arrow([.74 .60],[.34 .27]);
drawBox([.24 .075 .52 .075],{'Gaussian decision noise: sigma', ...
    'P(correct) = mean_{orientation} \Phi(signed DV / sigma)'},[.94 .94 1]);
arrow([.5 .5],[.20 .15]);
annotation(fig,'textbox',[.1 .005 .8 .05],'String', ...
    'Same encoder and perturbation mechanism; independent fitted parameters for each readout hypothesis', ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',11);
paths(1,:) = saveFigure(fig,result.outputDir,'01-model-architecture');

c = 2; contrast = 20;
q = result.fit.hypotheses(1).constrained.clusters(c).parameters;
a = (contrast*q.visualGain/100)^2;
shape = size(encoder.energy{1});
visual0 = (cache.energy{1}*a./(cache.pool{1}*a+encoder.params.G50)).^encoder.params.PowerN;
visual90 = (cache.energy{2}*a./(cache.pool{2}*a+encoder.params.G50)).^encoder.params.PowerN;
drive = q.gOpto*cache.drive{1};
ratio = (cache.pool{1}*a+q.etaNorm*q.gOpto*cache.drivePool{1}+encoder.params.G50) ...
    ./(cache.pool{1}*a+encoder.params.G50);
maps = struct('clusterID',c,'contrast',contrast,'parameters',q, ...
    'visual0',poolMap(reshape(visual0,shape)), ...
    'visual90',poolMap(reshape(visual90,shape)), ...
    'optoDrive',poolMap(reshape(drive,shape)), ...
    'normalizationLogRatio',poolMap(reshape(log10(ratio),shape)), ...
    'columnarWeights',poolMap(encoder.decoders.weights{1}), ...
    'featureWeights',poolMap(encoder.decoders.weights{2}));
fig = figure('Color','w','Visible','off','Position',[100 100 1250 750]);
tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
titles = {'Visual response: 0 deg','Visual response: 90 deg', ...
    'Opto drive: 0 deg target','Normalization: mean log10 denominator ratio', ...
    'Columnar weights: SF collapsed','Feature weights: visual-task structure'};
fields = {'visual0','visual90','optoDrive','normalizationLogRatio','columnarWeights','featureWeights'};
for k = 1:6
    ax = nexttile; z = maps.(fields{k});
    imagesc(ax,encoder.params.orientations,1:numel(encoder.params.spatialFrequencies),z);
    axis(ax,'xy'); yticks(ax,1:numel(encoder.params.spatialFrequencies));
    yticklabels(ax,string(encoder.params.spatialFrequencies));
    xlabel(ax,'Preferred orientation (deg)'); ylabel(ax,'SF (cycles/deg)');
    title(ax,titles{k},'FontSize',12); colorbar(ax);
    if k<=2
        caxis(ax,[0 max([maps.visual0(:);maps.visual90(:)])]);
    elseif k>=5
        limit = max(abs(z(:))); caxis(ax,[-limit limit]);
        colormap(ax,divergingMap());
    end
end
sgtitle(sprintf(['Actual spatially pooled tensors | cluster 2, 20%% contrast, primary Columnar calibration\n', ...
    'Weights are frozen visual-only weights; each weight panel has its own color scale']), 'FontSize',14);
paths(2,:) = saveFigure(fig,result.outputDir,'02-encoder-and-decoders');

fig = figure('Color','w','Visible','off','Position',[100 50 1200 1100]);
tiledlayout(fig,4,2,'TileSpacing','compact','Padding','compact');
labels = {'columnar','feature'};
for d = 1:2
    details = result.dense(c).([labels{d} 'Details']); x = result.dense(c).x;
    dv = zeros(3,numel(x)); normSignal = dv;
    for condition = 1:3
        dv(condition,:) = mean(details.correctSignedDV{condition},2)';
        normSignal(condition,:) = mean(details.normalizationMean{condition},2)';
    end
    ax = nexttile(d); hold(ax,'on');
    for condition = 1:3, plot(ax,x,dv(condition,:),'Color',colors(condition,:),'LineWidth',2); end
    yline(ax,0,':','HandleVisibility','off'); ylabel(ax,'Mean correct-signed DV');
    title(ax,result.fit.hypotheses(d).name); legend(ax,conditionNames,'Location','best');
    ax = nexttile(2+d); hold(ax,'on');
    for condition = 2:3
        plot(ax,x,dv(condition,:)-dv(1,:),'Color',colors(condition,:),'LineWidth',2);
    end
    yline(ax,0,':','HandleVisibility','off'); ylabel(ax,'Opto-induced change in DV');
    ax = nexttile(4+d); hold(ax,'on');
    for condition = 2:3
        strength = (normSignal(condition,:)+encoder.params.G50)./(normSignal(1,:)+encoder.params.G50);
        plot(ax,x,strength,'Color',colors(condition,:),'LineWidth',2);
    end
    ylabel(ax,'Mean denominator / baseline'); xlabel(ax,'Visual contrast (%)');
    ax = nexttile(6+d); hold(ax,'on');
    h = result.fit.hypotheses(d);
    ga = arrayfun(@(b) b.parameters.gOpto,h.constrained.clusters);
    gb = arrayfun(@(b) b.parameters.gOpto,h.joint.clusters);
    plot(ax,1:3,ga,'-o','Color',[.15 .4 .5],'LineWidth',2);
    plot(ax,1:3,gb,'--s','Color',[.65 .4 .15],'LineWidth',1.5);
    powerLabels = arrayfun(@(b) sprintf('C%d\n%.3g mW',b.clusterID,b.power.median),result.clusters,'UniformOutput',false);
    xticks(ax,1:3); xticklabels(ax,powerLabels); xlim(ax,[.8 3.2]);
    ylabel(ax,'Fitted effective gOpto'); legend(ax,{'A: constrained','B: joint'},'Location','best');
    xlabel(ax,'Power cluster and median delivered Ptotal');
end
sgtitle('Mechanism at power cluster 2; primary constrained fits. Drive across all three clusters.', 'FontSize',14);
paths(3,:) = saveFigure(fig,result.outputDir,'03-mechanism-and-drive');

fig = figure('Color','w','Visible','off','Position',[100 50 1350 1050]);
tiledlayout(fig,3,3,'TileSpacing','compact','Padding','compact');
markers = {'o','^','v'}; names = {'baseline','con','incon'};
for cluster = 1:3
    for model = 1:3
        ax = nexttile; hold(ax,'on');
        for condition = 1:3
            points = result.clusters(cluster).display.(names{condition});
            errorbar(ax,points.x,points.pctCorrect,points.sessionSEM,markers{condition}, ...
                'Color',colors(condition,:),'MarkerSize',5,'LineStyle','none','HandleVisibility','off');
        end
        if model<=2
            curves = result.dense(cluster).(labels{model});
            value = result.fit.hypotheses(model).constrained.clusters(cluster).totalNLL;
            name = result.fit.hypotheses(model).name;
        else
            curves = result.dense(cluster).weibull;
            value = result.clusters(cluster).weibull.nativeRescoredNLL;
            name = 'Saved Weibull reference';
        end
        lines = gobjects(1,3);
        for condition = 1:3
            lines(condition) = plot(ax,result.dense(cluster).x,curves(condition,:), ...
                'Color',colors(condition,:),'LineWidth',2);
        end
        xlim(ax,[0 max(result.dense(cluster).x)]); ylim(ax,[0 100]);
        title(ax,sprintf('%s | native NLL %.2f',name,value),'FontSize',11);
        xlabel(ax,'Visual contrast (%)');
        if model==1, ylabel(ax,sprintf('Power cluster %d\nPercent correct',cluster)); end
        if cluster==1 && model==1, legend(ax,lines,conditionNames,'Location','southeast'); end
        box(ax,'off');
    end
end
sgtitle({'Primary constrained fits | Merged nominal-count NLL', ...
    'Points: historical 5-point display bins. Fitting and Weibull rescoring: native session-level Merged contrasts.'},'FontSize',14);
paths(4,:) = saveFigure(fig,result.outputDir,'04-pooled-behavioral-fits');
for k = 1:4, fprintf('Figure: %s\n',paths{k,1}); end

    function drawBox(position,label,color)
        annotation(fig,'textbox',position,'String',label,'Interpreter','tex', ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontSize',13,'EdgeColor',[.35 .4 .45],'BackgroundColor',color,'LineWidth',1);
    end
    function arrow(x,y)
        annotation(fig,'arrow',x,y,'Color',[.3 .35 .4],'LineWidth',1.5,'HeadLength',8,'HeadWidth',8);
    end
end

function map = poolMap(tensor)
map = squeeze(mean(mean(tensor,1),2));
end

function colors = divergingMap()
blue = [.12 .25 .7]; white = [1 1 1]; red = [.75 .1 .1];
colors = [blue+(white-blue).*linspace(0,1,128)';white+(red-white).*linspace(0,1,128)'];
end

function paths = saveFigure(fig,outputDir,name)
paths = {fullfile(outputDir,[name '.png']),fullfile(outputDir,[name '.pdf'])};
exportgraphics(fig,paths{1},'Resolution',180);
exportgraphics(fig,paths{2},'ContentType','vector');
close(fig);
end
