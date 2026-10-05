function files=plotJanuaryArchitectureFeasibility(result,outputDir)
%PLOTJANUARYARCHITECTUREFEASIBILITY Parameter-domain signs; no empirical scaling.
s=result.Sweep; n=s.GridCount;
fig=figure('Visible','off','Color','w','Position',[50 50 1380 450]);
cleanup=onCleanup(@() close(fig));
maps={reshape(sum(s.SignedModulationRaw>0,2),n,n), ...
    reshape(s.BothAll4,n,n),reshape(s.CombinedBoth,n,n)};
titles={'Signed-positive condition count','All4: net negative AND signed positive', ...
    'Combined mean: net negative AND signed positive'};
symbols={'s','o','^','d'};
for p=1:3
    ax=subplot(1,3,p,'Parent',fig);
    imagesc(ax,s.GainAxis,s.EtaAxis,maps{p}); axis(ax,'xy'); hold(ax,'on');
    if p==1
        colormap(ax,parula(5)); caxis(ax,[-.5 4.5]);
        cb=colorbar(ax); cb.Ticks=0:4; cb.Label.String='Number of conditions';
    else
        colormap(ax,[.9 .9 .9;.1 .55 .35]); caxis(ax,[0 1]);
        cb=colorbar(ax); cb.Ticks=[0 1]; cb.TickLabels={'No','Yes'};
    end
    markers=gobjects(4,1);
    for m=1:4
        markers(m)=plot(ax,result.Overlay.gOpto1(m),result.Overlay.etaNorm(m), ...
            symbols{m},'MarkerSize',7,'MarkerEdgeColor','k','MarkerFaceColor','w','LineWidth',1.2);
    end
    xlim(ax,s.Bounds(:,1).'); ylim(ax,s.Bounds(:,2).');
    xlabel(ax,'gOpto1'); ylabel(ax,'etaNorm'); title(ax,titles{p});
    if p==1, legend(ax,markers,cellstr(result.Overlay.Model),'Location','northoutside','Orientation','horizontal'); end
end
annotation(fig,'textbox',[.02 .01 .96 .05],'String', ...
    sprintf('%dx%d uniform physical grid; strict signs; g=0 is zero effect. Net uses uncalibrated model units. No fitting.',n,n), ...
    'EdgeColor','none','HorizontalAlignment','center');
png=fullfile(outputDir,'januaryArchitectureFeasibility.png');
figFile=fullfile(outputDir,'januaryArchitectureFeasibility.fig');
print(fig,png,'-dpng','-r160'); savefig(fig,figFile);
files=struct('PNG',png,'FIG',figFile);
end
