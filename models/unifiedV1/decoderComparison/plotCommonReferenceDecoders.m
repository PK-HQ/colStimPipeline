function paths=plotCommonReferenceDecoders(result,outputDir,base)
% Actual measured count points vs unchanged model curves; no failure clipping.
colors=[.10 .35 .70;.10 .60 .35;.80 .18 .16]; conditions=[.1 .1 .1;.85 .12 .16;.08 .20 .75];
paths=cell(5,2);t=result.ObservationData;members=result.Memberships;
maxContrast=max(t.ContrastPercent);denseContrast=linspace(0,maxContrast,201);
curves=cell(3,3);orientation=cell(3,3);points=table();
[ok,memberIndex]=ismember(string(members.ObservationID),string(t.ObservationID));assert(all(ok));
for m=1:3
    fit=result.Fits{m};q=result.FrozenUpstream.FullFrozenParameters;
    cache=buildPhaseV1Cache(base,result.FrozenUpstream.FComplex,fit.Decoder);
    for c=1:3
        par=struct('visualGain',q(c),'gOpto',q(c+6),'etaNorm',q(10),'sigma',fit.sigmaRaw(c));
        [curves{m,c},orientation{m,c}]=predictPhaseV1(cache,denseContrast,par);
    end
end
for c=1:3
    % A source condition is shown once per panel even when several blocks use it.
    ids=unique(memberIndex(members.PowerCluster==c));d=t(ids,:);kind=string(d.Pattern);
    target=zeros(height(d),1);target(kind=="O90")=90;
    group=ones(height(d),1);opto=kind~="baseline";
    group(opto)=2+(target(opto)~=d.NominalVisualOrientation(opto));
    for k=1:3
        for x=unique(d.ContrastPercent(group==k))'
            use=group==k & d.ContrastPercent==x;
            n=sum(d.TrialCount(use));success=sum(d.CorrectCount(use));
            [lo,hi]=wilson(success,n);
            points=[points;table(c,k,x,success,n,100*success/n,100*lo,100*hi, ...
                'VariableNames',{'PowerCluster','Condition','ContrastPercent','CorrectCount','TrialCount','MeasuredPC','CI95Low','CI95High'})]; %#ok<AGROW>
        end
    end
end
writetable(points,fullfile(outputDir,'psychometricFigurePoints.csv'));
fig=figure('Visible','off','Color','w','Position',[50 50 1350 1050]);closeFig=onCleanup(@() close(fig));
for m=1:3
    for c=1:3
        subplot(3,3,(m-1)*3+c);hold on
        for k=1:3
            p=points(points.PowerCluster==c & points.Condition==k,:);
            errorbar(p.ContrastPercent,p.MeasuredPC,p.MeasuredPC-p.CI95Low,p.CI95High-p.MeasuredPC, ...
                'o','Color',conditions(k,:),'LineStyle','none','MarkerSize',4);
            plot(denseContrast,curves{m,c}(k,:),'-','Color',conditions(k,:),'LineWidth',1.4);
        end
        xlabel('Native contrast (%)');ylabel('Correct choices (%)');ylim([0 100]);grid on
        title(sprintf('%s - Cluster%d',result.Fits{m}.Decoder,c),'Interpreter','none');
        if m==1 && c==1,legend({'Baseline counts','Baseline model','Congruent counts','Congruent model','Incongruent counts','Incongruent model'},'Location','best');end
    end
end
paths(1,:)=exportFigure(fig,outputDir,'psychometricCurves');clear closeFig
% Cluster2: retain actual nominal visual x target identities; choice90 axis.
fig=figure('Visible','off','Color','w','Position',[50 50 1150 900]);closeFig=onCleanup(@() close(fig));
ids=unique(memberIndex(members.PowerCluster==2));d=t(ids,:);kind=string(d.Pattern);
for v=1:2
    visual=90*(v-1);
    for target=[0 90]
        subplot(2,2,2*(v-1)+1+target/90);hold on
        for k=1:2
            tag="baseline";if k==2,tag=string(sprintf('O%d',target));end
            for x=unique(d.ContrastPercent(kind==tag & d.NominalVisualOrientation==visual))'
                use=kind==tag & d.NominalVisualOrientation==visual & d.ContrastPercent==x;
                n=sum(d.TrialCount(use));success=sum(d.Choice90Count(use));[lo,hi]=wilson(success,n);
                style='ko';if k==2,style='ks';end
                errorbar(x,100*success/n,100*(success/n-lo),100*(hi-success/n),style,'MarkerFaceColor','w');
            end
            for m=1:3
                condition=1;if k==2,condition=2+(target~=visual);end
                pc=orientation{m,2}.orientationPC(condition,:,v);if visual==0,pc=100-pc;end
                style='--';if k==2,style='-';end
                plot(denseContrast,pc,style,'Color',colors(m,:),'LineWidth',1.5);
            end
        end
        xlabel('Native contrast (%)');ylabel('Choose90 (%)');ylim([0 100]);grid on
        title(sprintf('Cluster2: nominal V%d / O%d',visual,target));
    end
end
annotation(fig,'textbox',[.05 .965 .9 .025],'String', ...
    'Blue Columnar; green FeatureSF; red FeatureSFPhase. Dashed baseline; solid opto. Circles/squares: actual baseline/opto counts. C0 has no physical visual orientation.', ...
    'EdgeColor','none','FontSize',9);
paths(2,:)=exportFigure(fig,outputDir,'cluster2OrientationTargets');clear closeFig
fig=figure('Visible','off','Color','w','Position',[50 50 1100 550]);closeFig=onCleanup(@() close(fig));
for panel=1:2
    subplot(1,2,panel);hold on
    for c=1:3
        d=result.BlockEffects(result.BlockEffects.Decoder==string(result.Fits{1}.Decoder) & result.BlockEffects.PowerCluster==c,:);
        values=d.MeasuredBiasingPP;if panel==2,values=d.MeasuredMaskingPP;end
        errorbar(c,mean(values),std(values)/sqrt(numel(values)),'ko','MarkerFaceColor','k');
    end
    for m=1:3
        p=result.PowerEffects(result.PowerEffects.Decoder==string(result.Fits{m}.Decoder),:);
        value=p.PredictedBiasingPP;if panel==2,value=p.PredictedMaskingPP;end
        plot(p.PowerCluster,value,'s-','Color',colors(m,:),'LineWidth',1.6);
    end
    set(gca,'XTick',1:3);xlim([.7 3.3]);xlabel('Saved power cluster');grid on
    if panel==1,ylabel('Congruent - incongruent (pp)');title('Dose ordering and absolute bias magnitude');
    else,ylabel('Baseline - mean opto (pp)');title('Masking; data intervals are across-block SEM');end
end
paths(3,:)=exportFigure(fig,outputDir,'powerGeneralization');clear closeFig
fig=figure('Visible','off','Color','w','Position',[50 50 1350 500]);closeFig=onCleanup(@() close(fig));
maxResidual=max(abs(result.Predictions.ResidualCorrectPP));axisValues=unique(t.ContrastPercent)';
for m=1:3
    subplot(1,3,m);p=result.Predictions(result.Predictions.Decoder==string(result.Fits{m}.Decoder),:);
    a=nan(9,numel(axisValues));
    for c=1:3
        for k=1:3
            tags=["baseline","O0","O90"];
            for j=1:numel(axisValues)
                use=p.PowerCluster==c & string(p.Pattern)==tags(k) & p.ContrastPercent==axisValues(j);
                if any(use),a(3*(c-1)+k,j)=sum(p.TrialCount(use).*p.ResidualCorrectPP(use))/sum(p.TrialCount(use));end
            end
        end
    end
    h=imagesc(1:numel(axisValues),1:9,a);
    tick=1:2:numel(axisValues);set(gca,'XTick',tick,'XTickLabel',axisValues(tick));set(h,'AlphaData',isfinite(a));set(gca,'Color',[.85 .85 .85]);
    caxis([-max(1,maxResidual) max(1,maxResidual)]);colorbar; %#ok<CAXIS> R2018b API
    xlabel('Native contrast (%)');ylabel('C1 baseline/O0/O90; then C2; C3');title(result.Fits{m}.Decoder,'Interpreter','none');
end
paths(4,:)=exportFigure(fig,outputDir,'residualDiagnostics');clear closeFig
fig=figure('Visible','off','Color','w','Position',[50 50 1150 550]);closeFig=onCleanup(@() close(fig));
subplot(1,2,1);bar(result.Metrics.AIC-min(result.Metrics.AIC));
set(gca,'XTick',1:3,'XTickLabel',result.Metrics.Decoder,'XTickLabelRotation',20);ylabel('Delta AIC');title('Equal3-parameter families; conditional in-sample score');grid on
subplot(1,2,2);nll=zeros(3,3);
for m=1:3
    for c=1:3
        p=result.ComponentMetrics;use=p.Decoder==string(result.Fits{m}.Decoder) & p.PowerCluster==c & p.Condition=="all";
    nll(m,c)=p.NLL(use)/p.Trials(use);
    end
end
bar(nll);set(gca,'XTick',1:3,'XTickLabel',result.Metrics.Decoder,'XTickLabelRotation',20);
ylabel('NLL per actual trial');legend({'Cluster1','Cluster2','Cluster3'},'Location','best');grid on
paths(5,:)=exportFigure(fig,outputDir,'modelComparison');clear closeFig
end
function row=exportFigure(fig,folder,name)
set(fig,'PaperPositionMode','auto');row={fullfile(folder,[name '.png']),fullfile(folder,[name '.svg'])};
print(fig,row{1},'-dpng','-r300');print(fig,row{2},'-dsvg');
end
function [lo,hi]=wilson(k,n)
z=1.959963984540054;p=k/n;d=1+z*z/n;
center=(p+z*z/(2*n))/d;half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d;
lo=max(0,center-half);hi=min(1,center+half);
end
