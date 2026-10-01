function paths = plotPhaseV1(result,base,caches)
% Primary .70 figures and sensitivity summaries from actual fitted tensors.
assert(all(cellfun(@(b) isfield(b,'noiseParameterization') && ...
    strcmp(b.noiseParameterization,'sigmaRel-v1'),result.best)), ...
    'phaseV1:StaleCheckpoint','Raw-sigma checkpoints require recalibration before plotting.');
primary = find(cellfun(@(c) c.fComplex==result.config.PrimaryFComplex,caches));
col = primary(cellfun(@(c) strcmp(c.decoder,'Columnar'),caches(primary)));
sf = primary(cellfun(@(c) strcmp(c.decoder,'FeatureSF'),caches(primary)));
sharp = primary(cellfun(@(c) strcmp(c.decoder,'FeatureSFPhase'),caches(primary)));
assert(isscalar(col) && isscalar(sf) && isscalar(sharp)); chosen = [col sf sharp];
decoderNames = {'Columnar','Feature-SF','Feature-SF+Phase'};
decoderCodes = result.config.PrimaryDecoders;
decoderColors = [.10 .35 .70;.10 .60 .35;.80 .18 .16];
conditionColors = [.1 .1 .1;.85 .12 .16;.08 .20 .75];
conditions = {'baseline','con','incon'}; paths = cell(5,2);
p = base.params; fc = result.config.PrimaryFComplex;

fig = figure('Color','w','Visible','off','Position',[80 50 1250 1050]);
drawBox([.08 .88 .48 .065],{'Visual 0 / 90 deg','visualGain x canonical spatial Gabor'},[.9 .94 1]);
drawBox([.08 .76 .48 .065],{'Orientation x SF x space filters'},[.94 .94 .96]);
drawArrow([.32 .32],[.88 .825]);
drawBox([.04 .61 .26 .09],{'Simple-like: rectified linear','phases 0 / 90 / 180 / 270','mass per phase = (1-fComplex)/4'},[.9 .96 .92]);
drawBox([.35 .61 .25 .09],{'Complex-like','quadrature energy','mass = fComplex'},[.9 .96 .92]);
drawArrow([.22 .17],[.76 .70]); drawArrow([.42 .47],[.76 .70]);
drawBox([.67 .70 .29 .18],{'T0: 20 x 0-deg columns','T90: 20 x 90-deg columns', ...
    'Central 20 of 35 candidates per target','Distinct sites, matched radii','All SF, phases and classes; gOpto x unit pattern'},[1 .93 .85]);
drawBox([.28 .46 .48 .09],{'Combined V1 population','visual drive + gOpto x opto drive'},[.94 .94 .96]);
drawArrow([.17 .37],[.61 .55]); drawArrow([.47 .50],[.61 .55]); drawArrow([.81 .67],[.70 .55]);
drawBox([.28 .32 .48 .08],{'Divisive normalization','visual pool + etaNorm x gOpto x opto pool + G50'},[.92 .95 1]);
drawArrow([.52 .52],[.46 .40]);
drawBox([.02 .17 .30 .10],{'Columnar','All SF and simple phases','Same spatial weights'},[.9 .94 1]);
drawBox([.35 .17 .30 .10],{'Feature-SF','Task orientation x 2 cpd','All simple phases; same space'},[.9 .97 .92]);
drawBox([.68 .17 .30 .10],{'Feature-SF+Phase','Task orientation x 2 cpd','Simple phase 0; same space'},[1 .92 .9]);
drawArrow([.40 .17],[.32 .27]); drawArrow([.52 .50],[.32 .27]); drawArrow([.64 .83],[.32 .27]);
drawBox([.25 .035 .50 .08],{'DV -> Gaussian noise sigmaRaw -> P(correct)', ...
    'sigmaRaw = sigmaRel x |canonical visual DV|', ...
    'Four explicit visual/opto pairings; equal-orientation Merged PC'},[.94 .94 1]);
drawArrow([.17 .36],[.17 .115]); drawArrow([.50 .50],[.17 .115]); drawArrow([.83 .64],[.17 .115]);
paths(1,:) = saveFigure(fig,result.outputDir,'01-phase-architecture');

fig = figure('Color','w','Visible','off','Position',[20 20 1700 1700]);
tiledlayout(fig,6,4,'TileSpacing','compact','Padding','compact');
axisMM = ((1:p.nPixels)-(p.nPixels+1)/2)*p.mmPerPixel;
visual = cell(1,2);
for v = 1:2
    numerator = fc*base.complex{v}*.2^2+(1-fc)*mean(base.simple{v},5)*.2;
    denominator = fc*base.poolC{v}*.2^2+(1-fc)*base.poolS{v}*.2+p.G50;
    visual{v} = mean(mean(numerator./denominator,4),3);
end
visualLimit = max([visual{1}(:);visual{2}(:)]);
for v = 1:2
    ax = nexttile; spatial(ax,visual{v},sprintf('Visual %d deg: normalized population',90*(v-1)));
    caxis(ax,[0 visualLimit]);
end
for t = 1:2
    ax = nexttile; spatial(ax,base.optoMask{t},sprintf('T%d: central twenty sites',90*(t-1)));
    hold(ax,'on'); scatter(ax,base.columnLocationsMM{t}(:,1),base.columnLocationsMM{t}(:,2),9,'w','filled');
end
f = find(p.spatialFrequencies==2); o = find(p.orientations==0);
simpleLimit = max(base.simple{1}(:,:,f,o,:),[],'all');
for phase = 1:4
    ax = nexttile; spatial(ax,base.simple{1}(:,:,f,o,phase),sprintf('Simple phase %d: V0, 2 cpd',base.phases(phase)));
    caxis(ax,[0 simpleLimit]);
end
ax = nexttile; spatial(ax,base.complex{1}(:,:,f,o),'Complex quadrature energy: V0, 2 cpd');
for t = 1:2
    ax = nexttile; featureMap(ax,squeeze(mean(mean(base.drive{t},1),2)),sprintf('Unit T%d: orientation x SF',90*(t-1)));
end
ax = nexttile; hold(ax,'on');
project = zeros(3,2);
for d = 1:3
    project(d,:) = [caches{chosen(d)}.unitProjection.T0,caches{chosen(d)}.unitProjection.T90];
end
bar(ax,project); xticks(ax,1:3); xticklabels(ax,decoderNames);
ylabel(ax,'Raw unit-drive projection (no decoder rescaling)'); legend(ax,{'T0','T90'},'Location','best');
title(ax,sprintf('Shared unit pool mean: %.3g',caches{col}.unitProjection.poolT0),'FontSize',10);
limit = max(cellfun(@(c) max([abs(c.weightMaps.complex(:));abs(c.weightMaps.simple(:))]),caches(chosen)));
for d = 1:3
    weights = caches{chosen(d)}.weightMaps;
    maps = {weights.complex,weights.simple(:,:,1),weights.simple(:,:,2)};
    titles = {'complex: orientation x SF','simple phase 0: orientation x SF','simple phase 90: orientation x SF'};
    for k = 1:3
        ax = nexttile; featureMap(ax,maps{k},[decoderNames{d} ' | ' titles{k}]);
        caxis(ax,[-limit limit]); colormap(ax,diverging());
    end
    ax = nexttile; imagesc(ax,base.phases,1:4,squeeze(weights.simple(:,o,:))); axis(ax,'xy');
    xticks(ax,base.phases); yticks(ax,1:4); yticklabels(ax,string(p.spatialFrequencies));
    xlabel(ax,'Simple preferred phase (deg)'); ylabel(ax,'SF (cpd)'); colorbar(ax);
    title(ax,[decoderNames{d} ' | actual simple weights at orientation 0'],'FontSize',10);
    caxis(ax,[-limit limit]);
    colormap(ax,diverging());
end
sgtitle(sprintf('Actual encoder/readout tensors | fComplex %.2f | shared task-Gabor spatial envelope | common weight color scale',fc));
paths(2,:) = saveFigure(fig,result.outputDir,'02-actual-phase-tensors');

fig = figure('Color','w','Visible','off','Position',[80 50 1200 1050]);
tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
for c = 1:3
    data = result.clusters(c).data;
    for metric = 1:2
        ax = nexttile; hold(ax,'on');
        if metric==1
            use = data.valid(2,:) & data.valid(3,:);
            observed = data.y(2,use)-data.y(3,use);
            label = 'Biasing: Con - Incon (pp)';
        else
            use = all(data.valid,1);
            observed = mean(data.y(2:3,use),1)-data.y(1,use);
            label = 'Masking: (Con+Incon)/2 - Baseline (pp)';
        end
        for d = 1:3
            dense = result.dense{chosen(d)}(c); pc = dense.PC;
            if metric==1, predicted = pc(2,:)-pc(3,:);
            else, predicted = mean(pc(2:3,:),1)-pc(1,:); end
            plot(ax,dense.x,predicted,'Color',decoderColors(d,:),'LineWidth',2);
        end
        plot(ax,data.x(use),observed,'ko','MarkerFaceColor','w');
        yline(ax,0,':','HandleVisibility','off'); title(ax,sprintf('Power cluster %d',c));
        ylabel(ax,label); xlabel(ax,'Contrast (%)');
        if c==1 && metric==1, legend(ax,[decoderNames,{'Observed historical counts'}],'Location','best'); end
    end
end
sgtitle('Behavioral biasing and masking | primary fComplex = 0.70');
paths(3,:) = saveFigure(fig,result.outputDir,'03-biasing-and-masking');

fig = figure('Color','w','Visible','off','Position',[30 50 1800 1050]);
tiledlayout(fig,3,4,'TileSpacing','compact','Padding','compact');
markers = {'o','^','v'};
for c = 1:3
    data = result.clusters(c).data;
    for model = 1:4
        ax = nexttile; hold(ax,'on');
        x = result.dense{col}(c).x;
        if model<4
            prediction = result.dense{chosen(model)}(c).PC;
            titleText = decoderNames{model}; nll = sum(result.best{chosen(model)}.conditionNLL(c,:));
        else
            prediction = zeros(3,numel(x));
            for k = 1:3
                q = result.clusters(c).weibull.fit.(conditions{k}).params;
                prediction(k,:) = 100*(q(2)+(1-exp(-(x/q(3)).^q(4)))*(1-q(1)-q(2)));
            end
            titleText = 'Weibull MLE'; nll = result.clusters(c).weibull.NLL;
        end
        for k = 1:3
            plot(ax,x,prediction(k,:),'Color',conditionColors(k,:),'LineWidth',2);
        end
        for k = 1:3
            plot(ax,data.x(data.valid(k,:)),data.y(k,data.valid(k,:)),markers{k}, ...
                'Color',conditionColors(k,:),'MarkerFaceColor','w','HandleVisibility','off');
        end
        title(ax,sprintf('%s | NLL %.2f',titleText,nll),'FontSize',11);
        xlabel(ax,'Contrast (%)'); ylim(ax,[0 100]); xlim(ax,[0 max(x)]);
        if model==1, ylabel(ax,sprintf('Cluster %d | Ptotal mean %.3g mW\nPercent correct',c,result.clusters(c).metadata.Ptotal.mean)); end
        if c==1 && model==1, legend(ax,{'Baseline','Con-Opto','Incon-Opto'},'Location','southeast'); end
    end
end
sgtitle('Primary fComplex = 0.70 | displayed historical 5%-contrast bins are exactly the MLE observations');
paths(4,:) = saveFigure(fig,result.outputDir,'04-historical-aggregate-fits');

fig = figure('Color','w','Visible','off','Position',[80 50 1250 950]);
tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
ax = nexttile; hold(ax,'on');
for d = 1:3
    rows = strcmp(result.comparison.Decoder,decoderCodes{d});
    plot(ax,result.comparison.FComplex(rows),result.comparison.DeltaNLL(rows),'-o','Color',decoderColors(d,:),'LineWidth',2);
end
xline(ax,.7,':','Primary','HandleVisibility','off'); xline(ax,1,':','Boundary control','HandleVisibility','off');
ylabel(ax,'Delta NLL vs Weibull'); xlabel(ax,'fComplex'); legend(ax,decoderNames,'Location','best');
for metric = 1:2
    ax = nexttile; hold(ax,'on');
    for d = 1:3
        fractions = []; values = [];
        for j = 1:numel(caches)
            if ~strcmp(caches{j}.decoder,decoderCodes{d}), continue; end
            q = result.best{j}.parameters;
            prediction = predictPhaseV1(caches{j},20,struct('visualGain',q(2),'sigma',result.best{j}.sigmaRaw(2),'gOpto',q(8),'etaNorm',q(10)));
            fractions(end+1) = caches{j}.fComplex; %#ok<AGROW>
            if metric==1, values(end+1) = prediction(2)-prediction(3);
            else, values(end+1) = mean(prediction(2:3))-prediction(1); end %#ok<AGROW>
        end
        plot(ax,fractions,values,'-o','Color',decoderColors(d,:),'LineWidth',2);
    end
    xline(ax,.7,':','HandleVisibility','off'); xlabel(ax,'fComplex');
    if metric==1, ylabel(ax,'Cluster 2 biasing at 20% contrast (pp)');
    else, ylabel(ax,'Cluster 2 masking at 20% contrast (pp)'); end
end
ax = nexttile; hold(ax,'on');
for d = 1:3
    q = result.best{chosen(d)}.parameters; plot(ax,1:3,q(7:9),'-o','Color',decoderColors(d,:),'LineWidth',2);
end
xticks(ax,1:3); xlabel(ax,'Power cluster'); ylabel(ax,'gOpto: fitted effective drive of unit 20-column pattern');
title(ax,'Primary fComplex = 0.70'); legend(ax,decoderNames,'Location','best');
sgtitle('Complex-fraction sensitivity | 0.70 primary; 1.00 phase-invariant boundary control');
paths(5,:) = saveFigure(fig,result.outputDir,'05-fraction-sensitivity');
for j = 1:5, fprintf('Figure: %s\n',paths{j,1}); end

    function drawBox(position,label,color)
        annotation(fig,'textbox',position,'String',label,'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontSize',12,'BackgroundColor',color,'EdgeColor',[.3 .35 .4]);
    end
    function drawArrow(x,y)
        annotation(fig,'arrow',x,y,'LineWidth',1.4,'Color',[.3 .35 .4]);
    end
    function spatial(ax,z,titleText)
        imagesc(ax,axisMM,axisMM,z); axis(ax,'image'); axis(ax,'xy'); colorbar(ax);
        title(ax,titleText,'FontSize',10); xlabel(ax,'Cortical x (mm)'); ylabel(ax,'Cortical y (mm)');
    end
    function featureMap(ax,z,titleText)
        imagesc(ax,p.orientations,1:4,z); axis(ax,'xy'); colorbar(ax);
        yticks(ax,1:4); yticklabels(ax,string(p.spatialFrequencies));
        xlabel(ax,'Preferred orientation (deg)'); ylabel(ax,'SF (cpd)'); title(ax,titleText,'FontSize',10);
    end
end

function paths = saveFigure(fig,folder,name)
paths = {fullfile(folder,[name '.png']),fullfile(folder,[name '.pdf'])};
exportgraphics(fig,paths{1},'Resolution',180); exportgraphics(fig,paths{2},'ContentType','vector'); close(fig);
end

function map = diverging()
blue = [.1 .25 .7]; white = [1 1 1]; red = [.8 .1 .1];
map = [blue+(white-blue).*linspace(0,1,128)';white+(red-white).*linspace(0,1,128)'];
end
