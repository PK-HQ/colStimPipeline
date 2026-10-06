function files=plotJanuaryNeuralFit(result,outputDir)
%PLOTJANUARYNEURALFIT Required neural effects, ratios, surface and profiles.
u=result.Bootstrap.Summary; models=result.Fit.Models; colors=lines(4);
labels=cell(8,1); runLabel='R4';
if isfield(result,'TargetRunID') && strcmp(result.TargetRunID,'20240126R3'), runLabel='R3'; end
for k=1:8
    labels{k}=sprintf('V%d C%d %s (%sc%d/R2c%d)',u.VisualOrientation(k),u.Contrast(k), ...
        u.Target(k),runLabel,u.R4Condition(k),u.R2Condition(k));
end
files=cell(5,1);
fig=figure('Visible','off','Color','w','Position',[50 50 1250 650]); closeFig=onCleanup(@() close(fig));
subplot(2,1,1); hold on
errorbar(1:8,u.EmpiricalDelta,u.EmpiricalDelta-u.CI95Low,u.CI95High-u.EmpiricalDelta, ...
    'ko','MarkerFaceColor','k','LineWidth',1.3,'DisplayName','Empirical / bootstrap 95%');
for m=1:4
    plot((1:8)+(m-2.5)*.055,models(m).Prediction,'s','Color',colors(m,:), ...
        'MarkerFaceColor',colors(m,:),'DisplayName',char(models(m).Model));
end
plot([.5 8.5],[0 0],'k:','HandleVisibility','off');
set(gca,'XTick',1:8,'XTickLabel',labels,'XTickLabelRotation',30);
xlim([.5 8.5]); ylabel('Opto - R2 baseline (dF/F)');
titleText='Eight exact causal comparisons: fixed projections/calibration';
if strcmp(runLabel,'R3'), titleText='Legacy Cluster-1-calibration R3 sensitivity; supplementary only'; end
title(titleText); legend('Location','best'); grid on
subplot(2,1,2); hold on
for m=1:4
    residual=models(m).Prediction-u.EmpiricalDelta;
    plot(1:8,residual,'s-','Color',colors(m,:),'DisplayName',char(models(m).Model));
end
plot([.5 8.5],[0 0],'k:','HandleVisibility','off');
set(gca,'XTick',1:8,'XTickLabel',labels,'XTickLabelRotation',30);
xlim([.5 8.5]); ylabel('Model - empirical delta (dF/F)'); grid on
title('Signed residuals: inspect contrast and target structure');
files{1}=fullfile(outputDir,'januaryNeuralEffects.png'); print(fig,files{1},'-dpng','-r150'); clear closeFig

fig=figure('Visible','off','Color','w','Position',[50 50 1050 850]); closeFig=onCleanup(@() close(fig));
lims=januaryNeuralPlotLimits([u.EmpiricalDelta;u.CI95Low;u.CI95High;vertcat(models.Prediction)]);
for m=1:4
    subplot(2,2,m); hold on
    for k=1:8
        plot([u.CI95Low(k) u.CI95High(k)],[models(m).Prediction(k) models(m).Prediction(k)],'k-');
    end
    scatter(u.EmpiricalDelta,models(m).Prediction,60,u.Contrast,'filled');
    plot(lims,lims,'k--'); xlim(lims); ylim(lims); axis square; grid on
    xlabel('Empirical delta (dF/F)'); ylabel('Measured model delta (dF/F)');
    title(sprintf('%s: RMSE %.3g, signs %d/8',models(m).Model,result.Metrics.RMSE(m), ...
        round(8*result.Metrics.SignAgreementAll8(m))));
    set(gca,'CLim',[0 40]); colorbar;
end
files{2}=fullfile(outputDir,'januaryNeuralObservedPredicted.png'); print(fig,files{2},'-dpng','-r150'); clear closeFig

fig=figure('Visible','off','Color','w','Position',[50 50 1150 600]); closeFig=onCleanup(@() close(fig));
ratios=result.ContrastRatios; empirical=ratios(ratios.Model=="N0",:); hold on
errorbar(1:4,empirical.EmpiricalMagnitude40Over0, ...
    empirical.EmpiricalMagnitude40Over0-empirical.BootstrapRatioLow, ...
    empirical.BootstrapRatioHigh-empirical.EmpiricalMagnitude40Over0, ...
    'ko','MarkerFaceColor','k','DisplayName','Empirical / percentile 95%');
for m=1:4
    r=ratios(ratios.Model==models(m).Model,:);
    plot((1:4)+(m-2.5)*.05,r.ModelMagnitude40Over0,'s','Color',colors(m,:), ...
        'MarkerFaceColor',colors(m,:),'DisplayName',char(models(m).Model));
end
plot([.5 4.5],[1 1],'k:','HandleVisibility','off');
set(gca,'XTick',1:4,'XTickLabel',{'V0 T0','V0 T90','V90 T0','V90 T90'});
ylabel('|effect40| / |effect0|'); xlim([.5 4.5]); grid on; legend('Location','best');
title('Contrast amplification: ratio CIs can be unstable when low-contrast effect crosses zero');
files{3}=fullfile(outputDir,'januaryNeuralContrastRatios.png'); print(fig,files{3},'-dpng','-r150'); clear closeFig

fit=result.Fit; n0=fit.Models(1).Parameters; n3=fit.Models(4).Parameters;
fig=figure('Visible','off','Color','w','Position',[50 50 1150 500]); closeFig=onCleanup(@() close(fig));
for panel=1:2
    subplot(1,2,panel); hold on
    x=log1p(fit.GridGOpto1); y=fit.GridEtaNorm;
    excess=max(0,fit.GridObjective-fit.Models(4).Objective);
    contourf(x,y,log10(1+excess/max(result.Identifiability.Increment,realmin)),24,'LineStyle','none'); colorbar
    if min(excess(:))<=result.Identifiability.Increment && max(excess(:))>=result.Identifiability.Increment
        contour(x,y,excess,[1 1]*result.Identifiability.Increment,'k','LineWidth',1.2);
    end
    plot(log1p(n0(1)),n0(2),'wo','MarkerFaceColor','k','MarkerSize',8);
    plot(log1p(n3(1)),n3(2),'wp','MarkerFaceColor','r','MarkerSize',13);
    xlabel('log(1 + gOpto1) [existing optimizer coordinate]'); ylabel('etaNorm');
    if panel==1
        title('Entire allowed domain: color log10(1 + excess / contour increment)');
    else
        xlim(januaryNeuralPlotLimits(x,log1p(n3(1))));
        ylim(januaryNeuralPlotLimits(y,n3(2)));
        % Scalars, clipped to sampled domains; safe at either boundary.
        title('N3 neighborhood (same sampled surface); circle=N0, star=N3');
    end
end
files{4}=fullfile(outputDir,'januaryNeuralObjectiveSurface.png'); print(fig,files{4},'-dpng','-r150'); clear closeFig

fig=figure('Visible','off','Color','w','Position',[50 50 1100 500]); closeFig=onCleanup(@() close(fig));
subplot(1,2,1);
plot(log1p(fit.GProfile.gOpto1),fit.GProfile.Objective-fit.Models(4).Objective,'k.-'); hold on
plot(log1p(n3(1)),0,'rp','MarkerFaceColor','r');
[~,i0]=min(abs(fit.GProfile.gOpto1-n0(1)));
plot(log1p(n0(1)),fit.GProfile.Objective(i0)-fit.Models(4).Objective,'bo');
xl=xlim; plot(xl,[1 1]*result.Identifiability.Increment,'k:'); xlabel('log(1 + gOpto1)'); ylabel('Profile objective - N3 objective'); grid on
title('Gain profile: minimize over etaNorm');
subplot(1,2,2);
plot(fit.EtaProfile.etaNorm,fit.EtaProfile.Objective-fit.Models(4).Objective,'k.-'); hold on
plot(n3(2),0,'rp','MarkerFaceColor','r');
[~,i0]=min(abs(fit.EtaProfile.etaNorm-n0(2)));
plot(n0(2),fit.EtaProfile.Objective(i0)-fit.Models(4).Objective,'bo');
xl=xlim; plot(xl,[1 1]*result.Identifiability.Increment,'k:'); xlabel('etaNorm'); ylabel('Profile objective - N3 objective'); grid on
title('Normalization profile: minimize over gOpto1');
files{5}=fullfile(outputDir,'januaryNeuralProfiles.png'); print(fig,files{5},'-dpng','-r150'); clear closeFig
end
