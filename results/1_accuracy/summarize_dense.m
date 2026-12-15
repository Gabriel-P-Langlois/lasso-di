% Set name to the file stem to plot one saved accuracy run.
if startsWith(name,"dense_spear548")
    load(name+".mat",'t','t0','metrics')
else
    % Other examples supply the solutions in the workspace.
    accuracy_metrics
end
RGB = orderedcolors("gem");
ratio = t(t > 0)/t0;

f1 = figure(1); clf(f1)
loglog(ratio,metrics.homotopy.objective,'o',...
    'DisplayName','Algorithm 2 (homotopy)',...
    'MarkerFaceColor',RGB(2,:),'MarkerEdgeColor','k')
hold(gca,'on')
loglog(ratio,metrics.glmnet.objective,...
    'square','DisplayName','glmnet',...
    'MarkerFaceColor',RGB(1,:),'MarkerEdgeColor','k')
loglog(ratio,metrics.mlasso.objective,...
    'diamond','DisplayName','mlasso',...
    'MarkerFaceColor',RGB(4,:),'MarkerEdgeColor','k')
loglog(ratio,metrics.fista.objective,...
    '^','DisplayName','fista',...
    'MarkerFaceColor',RGB(3,:),'MarkerEdgeColor','k')

title('Relative error of the dual objective function w.r.t. Algorithm 1',...
    'interpreter','latex','fontsize',14)
xlabel('t/$||A^{\top}b||_{\infty}$','interpreter','latex','fontsize',14)
ylabel('Relative error in the dual objective','interpreter','latex','fontsize',14)
xlim([10^-3 1])
ylim([10^-19 10^0])
lgd = legend('Location','southeast');
fontsize(lgd,14,'points')
grid on
set(gca, 'xdir', 'reverse')
set(gca,'xminorgrid','on','yminorgrid','off')

f2 = figure(2); clf(f2)
loglog(ratio,metrics.homotopy.dual,...
    'o','DisplayName','Algorithm 2 (homotopy)',...
    'MarkerFaceColor',RGB(2,:),'MarkerEdgeColor','k')
hold(gca,'on')
loglog(ratio,metrics.glmnet.dual,...
    'square','DisplayName','glmnet',...
    'MarkerFaceColor',RGB(1,:),'MarkerEdgeColor','k')
loglog(ratio,metrics.mlasso.dual,...
    'diamond','DisplayName','mlasso',...
    'MarkerFaceColor',RGB(4,:),'MarkerEdgeColor','k')
loglog(ratio,metrics.fista.dual,...
    '^','DisplayName','fista',...
    'MarkerFaceColor',RGB(3,:),'MarkerEdgeColor','k')

% Customize the figure
title('Relative error of the dual solution obtained from Algorithm 1 vs X', ...
    'interpreter','latex','fontsize', 14)
xlabel('t/$||A^{\top}b||_{\infty}$','interpreter','latex','fontsize',14)
ylabel('$||p^{s}_{\mathrm{X}}(t,b) - p^{s}_{\mathrm{alg1}}(t,b)||_{\infty}/||p^{s}_{\mathrm{alg1}}(t,b)||_{\infty}$',...
    'interpreter','latex','fontsize',14)
xlim([10^-3 1])
ylim([10^-19 10^1])
lgd = legend('Location','southeast');
fontsize(lgd,14,'points')
grid on
set(gca, 'xdir', 'reverse')
set(gca,'xminorgrid','on','yminorgrid','off')


%%%%%%%%%%
% 3. Plot number of nonzero components
%%%%%%%%%%
f3 = figure(3); clf(f3)
semilogx(ratio,metrics.alg1.support,'o','DisplayName','Algorithm 1',...
    'MarkerFaceColor',RGB(2,:),'MarkerEdgeColor','k')
hold(gca,'on')
semilogx(ratio,metrics.glmnet.support,'square','DisplayName','glmnet',...
    'MarkerFaceColor',RGB(1,:),'MarkerEdgeColor','k')
semilogx(ratio,metrics.mlasso.support,'diamond','DisplayName','mlasso',...
    'MarkerFaceColor',RGB(4,:),'MarkerEdgeColor','k')
semilogx(ratio,metrics.fista.support,'^','DisplayName','fista',...
    'MarkerFaceColor',RGB(3,:),'MarkerEdgeColor','k')
title('Number of nonzero components of the primal solution $x_{\mathrm{X}}^{s}(t,b)$',...
    'interpreter','latex','fontsize',14)
xlabel('t/$||A^{\top}b||_{\infty}$','interpreter','latex','fontsize',14)
ylabel('Number of nonzero components','fontsize',14,'interpreter','latex')
xlim([10^-3 10^-1])
ylim('padded')
lgd = legend('Location','southeast');
fontsize(lgd,14,'points')
grid on
set(gca, 'xdir', 'reverse')
set(gca,'xminorgrid','on','yminorgrid','off')

for fig = [f1 f2 f3]
    fig.CurrentAxes.Toolbar.Visible = 'off';
end
figureDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'figures');
if ~isfolder(figureDir), mkdir(figureDir); end
exportgraphics(f1,fullfile(figureDir,"fig1_" + name + ".pdf"),"ContentType","vector")
exportgraphics(f2,fullfile(figureDir,"fig2_" + name + ".pdf"),"ContentType","vector")
exportgraphics(f3,fullfile(figureDir,"fig3_" + name + ".pdf"),"ContentType","vector")
savefig(f1,fullfile(figureDir,"fig1_" + name + ".fig"))
savefig(f2,fullfile(figureDir,"fig2_" + name + ".fig"))
savefig(f3,fullfile(figureDir,"fig3_" + name + ".fig"))
