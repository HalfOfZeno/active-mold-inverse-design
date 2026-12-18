%% DEMO_LIVE  Live demonstration of the MECE 670 active-mold solver and results.
%  Run section by section (Ctrl+Enter). Sections 1-6 and 9-10 run live in seconds
%  to a minute; sections 7-8 only load saved results. Nothing here writes into the
%  results used by the paper (except optional demo_anim.* in section 6).
%
%  Timing on the 6-core laptop: one casting = about 15 s on one core.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

%% 0  Setup: paths and folders
root = 'C:\Users\yoges\Documents\MECE670_ActiveMold';
addpath(fullfile(root,'src'), fullfile(root,'studies'), fullfile(root,'validation'));
rd = fullfile(root,'results');
close all; clc;

%% 1  The model: geometry, materials, channels
P = default_params();            % every parameter of the model lives in this struct
R = prepare_run(P);              % rasterised model + enthalpy tables + time step (built once)
M = R.M;
figure('Name','Model','Color','w');
imagesc(1e3*M.X(1,:), 1e3*M.Y(:,1), M.mat); set(gca,'YDir','normal'); axis equal tight;
colormap(gca, [1 1 1; 0.95 0.6 0.3; 0.6 0.6 0.6]); clim([-0.5 2.5]);
cb = colorbar; cb.Ticks = 0:2; cb.TickLabels = {'void / channel','A356','H13'};
xlabel('x (mm)'); ylabel('y (mm)'); title(sprintf('Stepped plate, %d alloy + %d mold cells, dt = %.1f ms', ...
    nnz(M.mat==1), nnz(M.mat==2), 1e3*R.par.dt));

%% 2  One passive casting (mold preheated to 300 C, no actuation)
act0 = struct('tw', [-P.tpre 0 P.tmax], 'u', zeros(4,2));   % 4 zones x 2 windows, all zero
tic; o0 = cast_run(R, act0); fprintf('passive run: %.1f s wall\n', toc);
Q0 = postprocess(o0, R);
demo_regions(Q0, 'Passive');
demo_maps(M, {o0.tf, o0.sdas, Q0.map.UTS}, {'t_f (s)','SDAS \lambda_2 (\mum)','UTS (MPa)'}, 'Passive mold');

%% 3  The optimised (knee) schedule from the Level-1 NSGA-II front
G = load(fullfile(rd,'S3_L1_result.mat'));
x = G.x(G.feas,:); f = G.raw(G.feas,1:2);
[~, xk] = pick_knee(x, f);
actK = struct('tw', [-P.tpre 0 P.tmax], 'u', reshape(xk(1:8), 4, 2));
disp('Knee schedule u (rows Z1..Z4; columns: pre-pour [-30,0] s, post-pour; + heat, - cool):');
disp(round(actK.u, 2));
oK = cast_run(R, actK); QK = postprocess(oK, R);
demo_regions(QK, 'Knee');
demo_maps(M, {100*(oK.sdas./o0.sdas - 1), QK.map.UTS - Q0.map.UTS, oK.pore - o0.pore}, ...
    {'\Delta SDAS (%)','\Delta UTS (MPa)','\Delta pore index (%)'}, 'Knee schedule vs passive', true);
fprintf('Actuation energy: %.3f kWh, %.1f g CO2e per casting\n', QK.kWh, 1e3*QK.CO2);

%% 4  Try your own schedule live (edit u and re-run this section)
u = zeros(4,2);
u(3,1) = -1;  u(4,1) = -1;       % e.g. full cooling of Z3, Z4 during the 30 s before the pour
u(2,2) = -0.5;                    % half cooling of Z2 (behind the fillet) after the pour
oU = cast_run(R, struct('tw', [-P.tpre 0 P.tmax], 'u', u)); QU = postprocess(oU, R);
demo_regions(QU, 'Custom');
demo_maps(M, {100*(oU.sdas./o0.sdas - 1), oU.pore - o0.pore}, {'\Delta SDAS (%)','\Delta pore index (%)'}, 'Custom schedule vs passive', true);

%% 5  Cooling curves at the probes (passive vs knee)
figure('Name','Cooling curves','Color','w'); hold on; c = lines(size(o0.probeT,1));
for p = 1:size(o0.probeT,1)
    plot(o0.probet, o0.probeT(p,:), '-', 'Color', c(p,:));
    plot(oK.probet, oK.probeT(p,:), '--', 'Color', c(p,:));
end
yline([P.al.TL P.al.TS], ':k', {'T_L','T_S'}); xlabel('t from pour (s)'); ylabel('T (°C)'); grid on;
title('Probe temperatures: solid = passive, dashed = knee');
if isfield(M,'probeNames'), legend(repelem(cellstr(M.probeNames(:)),2), 'Location','northeast'); end

%% 6  Animation: temperature and solid fraction over time (about 1-2 min per schedule)
A0 = animate_run(P, act0, 2);    % one frame every 2 s
AK = animate_run(P, actK, 2);
demo_player({A0, AK}, {'Passive','Knee'});                       % plays in a figure window
% render_animation({A0, AK}, {'Passive','Knee'}, fullfile(rd,'demo_anim'), 10);   % writes MP4 + GIF

%% 7  Heat soak and inter-shot regulation (saved results; live re-run is optional)
S = {'S5_multishot_passive','S5_multishot_knee','S5r_passive','S5r_knee','S7c_hybrid_multishot'};
figure('Name','Heat soak','Color','w');
subplot(1,2,1); hold on; subplot(1,2,2); hold on;
for k = 1:numel(S)
    fn = fullfile(rd,[S{k} '.mat']); if ~isfile(fn), continue, end
    D = load(fn); flds = fieldnames(D);
    for j = 1:numel(flds)
        MS = D.(flds{j}); if ~isstruct(MS) || ~isfield(MS,'shot'), continue, end
        sh = MS.shot; n = 1:numel(sh); nm = strrep([S{k} '_' flds{j}],'_','\_');
        subplot(1,2,1); plot(n, [sh.TmoldStart_mean], 'o-', 'DisplayName', nm);
        subplot(1,2,2); plot(n, [sh.sdas_fillet], 'o-', 'DisplayName', nm);
    end
end
subplot(1,2,1); xlabel('shot'); ylabel('mold T at shot start (°C)'); grid on;
subplot(1,2,2); xlabel('shot'); ylabel('fillet SDAS (\mum)'); grid on; yline(31.5,'--k','limit'); legend('Location','eastoutside');
% Live (about 2-3 min): MSr = multishot_reg(P, actK, struct('nShots',3));

%% 8  Inverse design results (saved): schedule heat-map and achieved-vs-target map
I = load(fullfile(rd,'S3b_inverse_fillet_L2.mat')); res = I.res;
figure('Name','Inverse T1','Color','w');
subplot(1,2,1); imagesc(res.u); clim([-1 1]); colormap(gca, flipud(redblue_cmap())); colorbar;
set(gca,'XTick',1:5,'XTickLabel',{'-30..0','0..15','15..40','40..80','80..'},'YTick',1:4,'YTickLabel',{'Z1','Z2','Z3','Z4'});
title(sprintf('u* (in band %.0f %%, %.0f kJ)', 100*res.reachable, res.Eact_kJ)); xlabel('window (s)');
subplot(1,2,2); imagesc(1e3*M.X(1,:), 1e3*M.Y(:,1), 100*res.relErr, 'AlphaData', ~isnan(res.relErr));
set(gca,'YDir','normal'); axis equal tight; clim([-10 10]); colormap(gca, redblue_cmap()); colorbar;
title('(\lambda_2 - \lambda_2^*)/\lambda_2^* (%)');

%% 9  Requirement front-end: property map -> SDAS ceilings (instant)
req = struct('region', {'fillet','thin','thick'}, 'UTSmin', {170, 168, 160}, 'Elmin', {8.5, 8.5, NaN});
[lamMax, info] = prop_limits(M, P, req);
demo_maps(M, {lamMax, o0.sdas - lamMax}, {'SDAS ceiling (\mum)','passive SDAS - ceiling (\mum)'}, 'Requirement map', [false true]);

%% 10  Paper figures and verification on demand
make_figures2({'pareto','sobol','envelope'});   % figures from saved results (skips missing data)
% val_stefan;            % V1: Neumann solution (pure Al), seconds
% val_mushy;             % V1b: three-region similarity solution
% test_kernel5;          % kernel5 bit-exactness and energy closure (about 1 min)
% web(fullfile(root,'explorer','index.html'), '-browser');   % interactive explorer (v1 data)

% local helper functions
function demo_regions(Q, name)
rg = {'fillet','thin','thick','part'};
fprintf('\n%-8s %8s %8s %8s %8s %8s\n', name, 't_f(s)', 'SDAS', 'UTS', 'El(%)', 'CSC');
for k = 1:numel(rg)
    if ~isfield(Q.region, rg{k}), continue, end
    r = Q.region.(rg{k});
    fprintf('%-8s %8.1f %8.1f %8.1f %8.2f %8.2f\n', rg{k}, r.tf, r.sdas, r.UTS, r.El, r.CSC);
end
end

function demo_maps(M, F, labels, ttl, diverging)
if nargin < 5, diverging = false; end
if isscalar(diverging), diverging = repmat(diverging, 1, numel(F)); end
figure('Name', ttl, 'Color','w'); n = numel(F); part = M.mat == 1;
for k = 1:n
    ax = subplot(n,1,k); Z = F{k}; Z(~part) = NaN;
    imagesc(1e3*M.X(1,:), 1e3*M.Y(:,1), Z, 'AlphaData', ~isnan(Z)); set(ax,'YDir','normal');
    axis(ax,'equal'); xlim(ax,[-2 122]); ylim(ax,[-2 57]); colorbar(ax);
    if diverging(k)
        m = max(abs(Z(:)),[],'omitnan'); if m > 0, clim(ax,[-m m]); end; colormap(ax, redblue_cmap());
    else
        colormap(ax, parula);
    end
    title(ax, labels{k}); if k == 1, sgtitle(ttl); end
end
end

function demo_player(As, names)
% Plays animate_run frames; images are created once and only their data change per frame.
f = figure('Name','Animation','Color','w'); n = numel(As); nF = min(cellfun(@(a) numel(a.t), As));
hT = gobjects(1,n); hS = gobjects(1,n); tt = gobjects(1,n);
for p = 1:n
    a = As{p}; X = 1e3*a.X(1,:); Y = 1e3*a.Y(:,1); m = a.mat == 1;
    ax = subplot(2,n,p); Tk = double(a.T(:,:,1));
    hT(p) = imagesc(ax, X, Y, Tk, 'AlphaData', ~isnan(Tk)); set(ax,'YDir','normal'); axis(ax,'equal','tight');
    clim(ax,[25 700]); colormap(ax, turbo); cb = colorbar(ax); cb.Label.String = 'T (°C)';
    tt(p) = title(ax, ''); hold(ax,'on'); contour(ax, X, Y, double(m), [0.5 0.5], 'k-');
    ax2 = subplot(2,n,n+p); fl = double(a.fl(:,:,1)); fl(~m) = NaN;
    hS(p) = imagesc(ax2, X, Y, 1-fl, 'AlphaData', ~isnan(fl)); set(ax2,'YDir','normal'); axis(ax2,'equal');
    xlim(ax2,[-2 122]); ylim(ax2,[-2 57]); clim(ax2,[0 1]); colormap(ax2, parula); cb2 = colorbar(ax2); cb2.Label.String = 'solid fraction';
end
for k = 1:nF
    if ~isvalid(f), return, end
    for p = 1:n
        a = As{p}; Tk = double(a.T(:,:,k)); fl = double(a.fl(:,:,k)); fl(a.mat~=1) = NaN;
        set(hT(p), 'CData', Tk); set(hS(p), 'CData', 1-fl, 'AlphaData', ~isnan(fl));
        tt(p).String = sprintf('%s   t = %+.0f s', names{p}, a.t(k));
    end
    drawnow limitrate; pause(0.03);
end
end

function c = redblue_cmap()
t = linspace(0,1,128)';
c = [[t; ones(128,1)], [t; flipud(t)], [ones(128,1); flipud(t)]];
end
