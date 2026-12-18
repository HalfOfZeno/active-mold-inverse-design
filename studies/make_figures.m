function make_figures()
%MAKE_FIGURES Publication figures (IEEE single column 3.5 in, double 7.16 in) from saved results.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); fd = fullfile(here,'..','paper','figs');
if ~exist(fd,'dir'), mkdir(fd); end
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
    'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1);
P = default_params(); M = build_model(P);
X = 1e3*M.X; Y = 1e3*M.Y;

%% Fig 1: geometry, channels, regions, probes
f = newfig(3.5, 1.9);
img = double(M.mat); img(M.zone>0) = 3;
imagesc(X(1,:), Y(:,1), img); set(gca,'YDir','normal'); axis equal tight; hold on;
colormap(gca, [1 1 1; 0.93 0.62 0.30; 0.70 0.72 0.76; 0.15 0.45 0.85]); clim([-0.5 3.5]);
contour(X, Y, double(M.reg.fillet), [0.5 0.5], 'r-', 'LineWidth', 1);
for z = 1:M.nz
    text(1e3*M.chc(z,1)+5, 1e3*M.chc(z,2), sprintf('Z%d',z), 'FontWeight','bold', 'Color',[0 0.15 0.55]);
end
plot(X(M.probes), Y(M.probes), 'k+', 'MarkerSize', 5);
text(28, 12, 'thick', 'HorizontalAlignment','center'); text(92, 4, 'thin', 'HorizontalAlignment','center');
text(30, 48, 'riser', 'HorizontalAlignment','center'); text(118, 35, 'H13 mold', 'HorizontalAlignment','center');
xlabel('x (mm)'); ylabel('y (mm)');
save2(f, fd, 'fig_geometry');

%% Fig 2: verification V1 (Stefan) and V1b (mushy)
V1 = load(fullfile(rd,'V1_stefan.mat')); V1b = load(fullfile(rd,'V1b_mushy.mat'));
f = newfig(3.5, 1.6);
subplot(1,2,1); hold on; box on;
r = V1.res(end); plot(1e3*r.xc, r.Tex, 'k-');
for n = 1:numel(V1.res), id = 1:4:numel(V1.res(n).xc); plot(1e3*V1.res(n).xc(id), V1.res(n).T(id), '.', 'MarkerSize', 4); end
xlim([0 200]); xlabel('x (mm)'); ylabel('T (°C)'); title('(a) Pure Al, Neumann', 'FontWeight','normal');
subplot(1,2,2); hold on; box on;
r = V1b.res(end); plot(1e3*r.xc, r.Tex, 'k-');
for n = 1:numel(V1b.res), id = 1:4:numel(V1b.res(n).xc); plot(1e3*V1b.res(n).xc(id), V1b.res(n).T(id), '.', 'MarkerSize', 4); end
xlim([0 200]); xlabel('x (mm)'); title('(b) Mushy zone', 'FontWeight','normal');
legend({'exact','2 mm','1 mm','0.5 mm'}, 'Location','southeast', 'FontSize', 6, 'Box','off');
save2(f, fd, 'fig_verification');

%% Fig 3: S1 maps (SDAS and pore) passive vs Z2 cooling
S = load(fullfile(rd,'S1_baselines.mat')); S1 = S.S1;
pick = [find(strcmp({S1.name},'passive')), find(strcmp({S1.name},'coolZ2'))];
f = newfig(7.16, 2.6);
labs = {'(a) Passive: \lambda_2 (\mum)','(b) Z2 cooling: \lambda_2 (\mum)','(c) Passive: g_p (%)','(d) Z2 cooling: g_p (%)'};
fld = {'sdas','sdas','pore','pore'}; src = pick([1 2 1 2]);
lim = {[20 60],[20 60],[0 0.6],[0 0.6]};
for k = 1:4
    ax = subplot(2,2,k); s = S1(src(k)); V = s.(fld{k}); V(s.mat~=1) = NaN;
    h = imagesc(1e3*s.X(1,:), 1e3*s.Y(:,1), V); set(h,'AlphaData',~isnan(V)); set(gca,'YDir','normal');
    axis equal; xlim([-2 122]); ylim([-2 57]); clim(lim{k}); colormap(ax, turbo); c = colorbar; c.FontSize = 7;
    title(labs{k}, 'FontWeight','normal'); if k > 2, xlabel('x (mm)'); end; if mod(k,2)==1, ylabel('y (mm)'); end
end
save2(f, fd, 'fig_s1_maps');

%% Fig 4: S2 authority map (categorical axes)
T = readtable(fullfile(rd,'S2_thermal_lag.csv'));
D = unique(T.d_nom_mm); ON = unique(T.onset_s);
f = newfig(7.16, 2.0);
ttl = {'(a) Full cooling of Z2','(b) Full heating of Z2'}; md = [-1 1];
aH = P.h13.ks/(P.h13.rho*P.h13.cps);
for m = 1:2
    ax = subplot(1,2,m); A = nan(numel(D), numel(ON));
    for i = 1:numel(D), for j = 1:numel(ON)
        A(i,j) = T.dtf_pct(T.d_nom_mm==D(i) & T.onset_s==ON(j) & T.mode==md(m));
    end, end
    imagesc(1:numel(ON), 1:numel(D), A); set(gca,'YDir','normal','XTick',1:numel(ON),'XTickLabel',string(ON), ...
        'YTick',1:numel(D),'YTickLabel',compose('%d (%d)', D, round(arrayfun(@(d) mean(T.d_actual_mm(T.d_nom_mm==d)), D))));
    for i = 1:numel(D), for j = 1:numel(ON)
        text(j, i, sprintf('%+.1f', A(i,j)), 'HorizontalAlignment','center', 'FontSize', 7);
    end, end
    if m == 1, colormap(ax, flipud(parula)); else, colormap(ax, parula); end
    c = colorbar; c.Label.String = '\Delta t_f fillet (%)'; c.FontSize = 7;
    xlabel('Actuation onset relative to pour (s)'); if m==1, ylabel('Z2 standoff, nominal (actual) (mm)'); end
    title(ttl{m}, 'FontWeight','normal');
end
save2(f, fd, 'fig_s2_authority');

%% Fig 5: cyclic operation
Mp = load(fullfile(rd,'S5_multishot_passive.mat')); Mc = load(fullfile(rd,'S5_multishot_coolall.mat'));
f = newfig(3.5, 1.7);
subplot(1,2,1); hold on; box on;
plot(Mp.MS.T.shot, Mp.MS.T.TmoldStart_mean, 'o-', 'MarkerSize', 3);
plot(Mc.MS.T.shot, Mc.MS.T.TmoldStart_mean, 's-', 'MarkerSize', 3);
xlabel('Shot'); ylabel('Mean mold T at shot start (°C)');
legend({'passive','all cooling'}, 'Location','east', 'FontSize', 6, 'Box','off');
subplot(1,2,2); hold on; box on;
plot(Mp.MS.T.shot, Mp.MS.T.sdas_fillet, 'o-', 'MarkerSize', 3);
plot(Mc.MS.T.shot, Mc.MS.T.sdas_fillet, 's-', 'MarkerSize', 3);
xlabel('Shot'); ylabel('Fillet \lambda_2 (\mum)');
save2(f, fd, 'fig_multishot');
end

function f = newfig(w, h)
f = figure('Visible','off','Units','inches','Position',[1 1 w h],'Color','w');
end

function save2(f, fd, name)
exportgraphics(f, fullfile(fd, [name '.pdf']), 'ContentType','vector');
exportgraphics(f, fullfile(fd, [name '.png']), 'Resolution', 300);
close(f);
end
