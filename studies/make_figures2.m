function make_figures2(which)
%MAKE_FIGURES2 Result figures for S3, S4, knuckle, hybrid, envelope, riserless (updated model).
%   which: cell of names among {'pareto','sobol','knuckle','hybrid','envelope','econ'};
%   each figure is skipped silently if its data are not available yet.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, which = {'pareto','sobol','knuckle','hybrid','envelope','econ'}; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); fd = fullfile(here,'..','paper','figs');
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
    'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1);
P = default_params();
for w = 1:numel(which)
  try
    switch which{w}
      case 'pareto'
        G = load(fullfile(rd,'S3_L1_result.mat')); r = G.raw(G.feas,:); x = G.x(G.feas,:);
        [r, ix] = sortrows(r, 2); x = x(ix,:); [ik, xk] = pick_knee(x, r(:,1:2));
        f = newfig(3.5, 2.6);
        subplot(2,1,1); hold on; box on;
        plot(r(:,2), r(:,1), 'o-', 'Color', [0.15 0.35 0.7], 'MarkerSize', 3, 'MarkerFaceColor', [0.15 0.35 0.7]);
        plot(r(ik,2), r(ik,1), 'p', 'MarkerSize', 10, 'MarkerFaceColor', [0.9 0.4 0.1], 'MarkerEdgeColor', 'k');
        if isfile(fullfile(rd,'S7_HYB_result.mat'))
            H = load(fullfile(rd,'S7_HYB_result.mat')); rh = sortrows(H.raw(H.feas,:), 2);
            plot(rh(:,2), rh(:,1), 's-', 'Color', [0.1 0.55 0.3], 'MarkerSize', 3);
            legend({'active (L1)','knee','hybrid'}, 'Box','off', 'Location','northeast');
        end
        if isfile(fullfile(rd,'S10_PUL_result.mat'))
            Pu = load(fullfile(rd,'S10_PUL_result.mat')); rp = sortrows(Pu.raw(Pu.feas,:), 2);
            plot(rp(:,2), rp(:,1), '^-', 'Color', [0.55 0.2 0.6], 'MarkerSize', 3);
        end
        xlabel('Actuation energy (kJ per casting)'); ylabel('J_1 (\mum)'); title('(a) Pareto front', 'FontWeight','normal');
        subplot(2,1,2);
        u = reshape(xk, 4, []);
        bar(categorical({'Z1','Z2','Z3','Z4'}), u', 'grouped'); box on; ylim([-1 1]); yline(0,'k-');
        ylabel('u (-)'); legend({'pre-pour (-30 to 0 s)','after pour'}, 'Box','off', 'Location','southwest');
        title('(b) Knee schedule', 'FontWeight','normal');
        save2(f, fd, 'fig_pareto');
      case 'sobol'
        S = load(fullfile(rd,'S4_sobol_knee_refined.mat')); S = S.S;
        nm = {'h_{liq}','h_{sol}','k_s','k_l','L','k_{H13}','T_{pour}','T_{mold,0}'};
        f = newfig(3.5, 2.0); hold on; box on;
        bh = bar(1:8, S.STi, 'grouped');
        for q = 1:3
            xe = bh(q).XEndPoints;
            errorbar(xe, S.STi(:,q), S.STi(:,q) - S.STi_ci(:,q,1), S.STi_ci(:,q,2) - S.STi(:,q), 'k.', 'MarkerSize', 1, 'CapSize', 2);
        end
        set(gca, 'XTick', 1:8, 'XTickLabel', nm); ylabel('S_T (share of thermal variance)');
        legend({sprintf('fillet SDAS (K_2: %.0f%% of total)', 100*S.SK2(1)), 't_{sol}', ...
            sprintf('pore index (K_2: %.0f%%)', 100*S.SK2(3))}, 'Box','off', 'Location','northeast');
        save2(f, fd, 'fig_sobol');
      case 'knuckle'
        K = load(fullfile(rd,'K1_knuckle_baselines.mat')); K = K.K; T2 = load(fullfile(rd,'K2_knuckle_requirements.mat'));
        M = K.M; X = 1e3*M.X; Y = 1e3*M.Y; part = M.reg.part;
        maps = {K.passive.sdas, K.coolall.sdas}; ttl = {'passive','all zones cooling'};
        fi = fullfile(rd,'S3b_inverse_K_knuckle_req_L2.mat');
        if isfile(fi), I = load(fi); maps{end+1} = I.res.lamAchieved; ttl{end+1} = 'inverse (active)'; end
        fh = fullfile(rd,'S3b_inverse_KH_knuckle_req_L2.mat');
        if isfile(fh), I = load(fh); maps{end+1} = I.res.lamAchieved; ttl{end+1} = 'inverse (hybrid)'; end
        n = numel(maps); f = newfig(3.5, 0.9*n + 0.2);
        for k = 1:n
            ex = maps{k}./T2.lamMax - 1; ex(~part) = NaN;
            subplot(n,1,k); hi = imagesc(X(1,:), Y(:,1), 100*ex); set(hi, 'AlphaData', ~isnan(ex));
            set(gca,'YDir','normal','Color',[0.85 0.86 0.88]); axis equal; xlim([-3 183]); ylim([-3 43]);
            colormap(gca, redblue()); clim([-40 40]); cb = colorbar; cb.Label.String = '\lambda_2/\lambda_{2,max}-1 (%)';
            meet = mean(maps{k}(part) <= T2.lamMax(part) | isnan(T2.lamMax(part)));
            title(sprintf('(%c) %s: %.0f %% meets', 'a'+k-1, ttl{k}, 100*meet), 'FontWeight','normal');
            ylabel('y (mm)'); if k == n, xlabel('x (mm)'); end
        end
        save2(f, fd, 'fig_knuckle');
      case 'envelope'
        E = load(fullfile(rd,'S8_envelope.mat')); E = E.E; rg = {'fillet','thick','thin'};
        f = newfig(3.5, 1.8); hold on; box on;
        for q = 1:3
            e = E(strcmp({E.region}, rg{q})); s0 = e(1).sdas0;
            lo1 = min([e([e.mode]==1 & [e.pore]==1).sdas]); hi1 = max([e([e.mode]==2 & [e.pore]==1).sdas]);
            lo0 = min([e([e.mode]==1 & [e.pore]==0).sdas]); hi0 = max([e([e.mode]==2 & [e.pore]==0).sdas]);
            plot([q q], [lo0 hi0], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8);
            plot([q q], [lo1 hi1], '-', 'Color', [0.15 0.35 0.7], 'LineWidth', 4);
            plot(q, s0, 'ko', 'MarkerFaceColor', 'w');
        end
        set(gca,'XTick',1:3,'XTickLabel',rg); xlim([0.5 3.5]); ylabel('reachable mean \lambda_2 (\mum)');
        legend({'without porosity constraint','with porosity constraint','passive'}, 'Box','off', 'Location','northwest');
        save2(f, fd, 'fig_envelope');
    end
  catch err
    fprintf('figure %s skipped: %s\n', which{w}, err.message);
  end
end
end

function c = redblue()
n = 128; t = linspace(0,1,n)';
c = [[t; ones(n,1)], [t; flipud(t)], [ones(n,1); flipud(t)]];
end

function f = newfig(w, h)
f = figure('Visible','off','Units','inches','Position',[1 1 w h],'Color','w');
end

function save2(f, fd, name)
exportgraphics(f, fullfile(fd, [name '.pdf']), 'ContentType','vector');
exportgraphics(f, fullfile(fd, [name '.png']), 'Resolution', 300);
close(f);
end
