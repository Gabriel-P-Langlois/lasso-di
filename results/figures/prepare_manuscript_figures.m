% Export the saved accuracy figures as vector PDFs at manuscript size.
% From the repository root, run('results/figures/prepare_manuscript_figures.m')
figureDir = fileparts(mfilename('fullpath'));
outputDir = fullfile(figureDir,'manuscript');
if ~isfolder(outputDir), mkdir(outputDir); end

panels = dir(fullfile(figureDir,'fig*_spear*.fig'));
for k = 1:numel(panels)
    exportPanel(figureDir,outputDir,panels(k).name)
end

function exportPanel(figureDir,outputDir,filename)
[~,stem] = fileparts(filename);
fig = openfig(fullfile(figureDir,filename),'new','invisible');
cleanup = onCleanup(@() close(fig));

% Match the original panel sizes in PDF points.
width = 246;
if startsWith(stem,'fig3_')
    width = 242;
    if strcmp(stem,'fig3_sparse_spear474_1_2'), width = 245; end
end
height = 199;
fig.WindowStyle = 'normal';
fig.Units = 'points';
fig.Position = [50 50 width height];
fig.PaperUnits = 'points';
fig.PaperSize = [width height];
fig.PaperPosition = [0 0 width height];

ax = fig.CurrentAxes;
limits = [ax.XLim ax.YLim];
ax.XLim = limits(1:2);
ax.YLim = limits(3:4);
ax.FontUnits = 'points';
ax.FontSize = 6.5;
ax.Title.FontSize = 7;
ax.XLabel.FontSize = 8;
ax.YLabel.FontSize = 8;
set(findobj(ax,'Type','line'),'MarkerSize',3)
lgd = findobj(fig,'Type','legend');
lgd.FontSize = 7;
if isprop(lgd,'IconColumnWidth'), lgd.IconColumnWidth = 12; end

% Fit the axes to the labels, leaving two points at the page edges.
ax.Units = 'points';
ax.Position = [32 26 width-42 height-42];
drawnow
inset = ax.TightInset + 2;
ax.Position = [inset(1:2) width-inset(1)-inset(3) height-inset(2)-inset(4)];
print(fig,fullfile(outputDir,[stem '.pdf']),'-dpdf','-vector')
end
