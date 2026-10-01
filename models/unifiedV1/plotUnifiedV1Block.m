function plotUnifiedV1Block(block,filename)
f = figure('Visible','off','Position',[60 60 1300 740]);
cleanup = onCleanup(@() close(f)); %#ok<NASGU>
tiledlayout(2,3,'TileSpacing','compact');
names = {'baseline','congruent','incongruent'};
for c = 1:3
    x = block.data.xByCondition{c}; use = block.data.valid(c,:);
    nexttile;
    plot(x,block.data.y(c,use),'ko','MarkerFaceColor','k'); hold on;
    plot(x,block.prediction(c,use,1),'r-o');
    plot(x,block.prediction(c,use,2),'m-s');
    title(names{c}); xlabel('Native contrast (%)'); ylabel('Correct (%)'); ylim([0 100]); grid on;
    if c==1, legend('Observed','Columnar','Feature','Location','best'); end
end
for c = 1:3
    x = block.data.xByCondition{c}; use = block.data.valid(c,:);
    nexttile;
    plot(x,block.residuals(c,use,1),'r-o',x,block.residuals(c,use,2),'m-s');
    yline(0,':k'); xlabel('Native contrast (%)'); ylabel('Observed - predicted (pp)'); grid on;
end
sgtitle(sprintf(['Chip-L block %d | %s | NLL column %.2f, feature %.2f, Bill %.2f, Weibull %.2f\n', ...
    'Same gOpto %.4g, etaNorm %.4g, sigma %.4g; initial bounded shared-parameter fit'], ...
    block.blockIdx,block.sessionLabel,block.NLL,block.BillNLL,block.WeibullNLL, ...
    block.parameters.gOpto,block.parameters.etaNorm,block.parameters.sigma));
exportgraphics(f,filename,'Resolution',130);
end
