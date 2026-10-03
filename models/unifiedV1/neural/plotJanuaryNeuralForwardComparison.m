function files = plotJanuaryNeuralForwardComparison(t,context,outputDir)
%PLOTJANUARYNEURALFORWARDCOMPARISON Display original units, separate donor cases.
files=struct; donors=unique(t.ParameterDonor,'stable');
f=figure('Visible','off','Color','w','Position',[100 100 1450 900]);
cleanup=onCleanup(@() close(f));
for k=1:numel(donors)
    q=t(t.ParameterDonor==donors(k),:);
    subplot(numel(donors),3,(k-1)*3+1); hold on;
    for ort=[0 90]
        rows=q.GaborOrt==ort;
        scatter(double(q.StimCon(rows)),q.NormalizedProjection(rows),30,'DisplayName',sprintf('%d deg data',ort));
    end
    xlabel('Saved contrast'); ylabel('Empirical signed dF/F projection'); grid on;
    title(char(donors(k)),'Interpreter','none'); legend('show','Location','best');
    subplot(numel(donors),3,(k-1)*3+2); hold on;
    for ort=[0 90]
        rows=find(q.GaborOrt==ort & q.VisualRepresentable);
        [~,order]=sort(double(q.StimCon(rows))); rows=rows(order);
        plot(double(q.StimCon(rows)),q.VisualOnlyCounterfactual(rows),'o--', ...
            'DisplayName',sprintf('%d deg visual-only',ort));
    end
    xlabel('Saved contrast'); ylabel('Model preferred90 minus preferred0'); grid on;
    title('Fixed visual component; unresolved active opto omitted'); legend('show','Location','best');
    subplot(numel(donors),3,(k-1)*3+3); hold on;
    for ort=[0 90]
        rows=q.GaborOrt==ort & q.VisualRepresentable;
        scatter(q.NormalizedProjection(rows),q.VisualOnlyCounterfactual(rows),30, ...
            'DisplayName',sprintf('%d deg',ort));
    end
    xlabel('Empirical signed projection'); ylabel('Fixed visual-only model'); grid on;
    title('Counterfactual comparison, different units'); legend('show','Location','best');
end
files.Comparison=fullfile(outputDir,'januaryFixedForwardComparison.png'); print(f,files.Comparison,'-dpng','-r120'); clear cleanup
f=figure('Visible','off','Color','w','Position',[100 100 1400 500]); cleanup=onCleanup(@() close(f));
for k=1:numel(donors)
    q=t(t.ParameterDonor==donors(k),:); subplot(1,numel(donors),k); hold on;
    plot(q.SavedConditionIndex,q.NormalizedProjection/max(abs(q.NormalizedProjection)),'o','DisplayName','Data / own max absolute');
    scale=max(abs(q.VisualOnlyCounterfactual));
    if scale>0, plot(q.SavedConditionIndex,q.VisualOnlyCounterfactual/scale,'x','DisplayName','Visual-only model / own max absolute'); end
    xlabel('Exact saved condition index'); ylabel('Display ratio only'); grid on; legend('show','Location','best');
    title(sprintf('%s: block %d, cluster %d',donors(k),context.BlockIndex,context.ClusterID),'Interpreter','none');
end
files.ConditionTrajectories=fullfile(outputDir,'januaryConditionTrajectories.png'); print(f,files.ConditionTrajectories,'-dpng','-r120'); clear cleanup
% No causal deltas until baseline and T0/T90 labels are established.
end
