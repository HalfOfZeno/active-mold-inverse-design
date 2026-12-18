function make_figures3(which)
%MAKE_FIGURES3 Remaining paper figures drawn in MATLAB from the saved results:
%   geometry, s1maps, regulation, hybrid, ident, props, annual, modes.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, which = {'geometry','s1maps','regulation','hybrid','ident','props','annual','modes'}; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); fd = fullfile(here,'..','paper','figs');
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
    'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1);
S1 = load(fullfile(rd,'S1_baselines.mat')); S1 = S1.S1;
mat = S1(1).mat; x = (-20:139) + 0.5; y = (-20:54) + 0.5; [X, Y] = meshgrid(x, y);
part = (mat == 1) & (Y < 25.5); sd0 = S1(1).sdas;
UTS = @(l) 293.5 - 36.0*log(l); EL = @(l) 181.4*l.^-0.88;
cP = [0.30 0.30 0.30]; cK = [0.12 0.35 0.65]; cC = [0.16 0.62 0.56]; cH = [0.85 0.51 0.17]; cB = [0.70 0.23 0.28];
for w = 1:numel(which)
  try
    switch which{w}
      case 'geometry'
        img = nan(size(mat)); img(mat == 2) = 1; img(mat == 1) = 2; img((mat == 0) & (Y < 45)) = 3;
        f = newfig(3.5, 1.8); hi = imagesc(x, y, img); set(hi, 'AlphaData', ~isnan(img)); hold on;
        set(gca, 'YDir', 'normal'); axis equal; xlim([-20 140]); ylim([-20 55]);
        colormap(gca, [0.72 0.74 0.77; 0.94 0.65 0.35; 0.12 0.35 0.65]); clim([0.5 3.5]);
        fil = (mat == 1) & (hypot(X - 60, Y - 8) < 8) & ~((X > 15) & (X < 45) & (Y > 25));
        contour(x, y, double(fil), [0.5 0.5], 'Color', [0.75 0.22 0.17], 'LineWidth', 1);
        pr = [30 40; 30 12; 61.5 9.5; 71 15; 90 4]; plot(pr(:,1), pr(:,2), 'k+', 'MarkerSize', 5);
        text(30, 48, 'riser', 'HorizontalAlignment', 'center'); text(5, 17, 'thick'); text(98, 11, 'thin');
        text(138, 38, 'H13 mold', 'HorizontalAlignment', 'right'); text(66, 0.5, 'fillet', 'Color', [0.75 0.22 0.17]);
        zc = [30 -13; 71 20; 90 -13; 105 21];
        for z = 1:4
            m = (mat == 0) & (Y < 45) & (abs(X - zc(z,1)) < 8) & (abs(Y - zc(z,2)) < 8);
            if any(m(:)), text(max(X(m)) + 1.5, mean(Y(m)) - 1.5, sprintf('Z%d', z), 'Color', cK, 'FontWeight', 'bold'); end
        end
        xlabel('x (mm)'); ylabel('y (mm)');
        save2(f, fd, 'fig_geometry');
      case 's1maps'
        f = newfig(7.16, 2.8); t = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        al = mat == 1; prt = al & ~((X > 15) & (X < 45) & (Y > 25)); nm = {'Passive', 'Z2 cooling'}; ix = [1 4];
        for j = 1:2
            ax = nexttile(t, j); mapplot(ax, x, y, S1(ix(j)).sdas, al, mat, parula, [22 56]);
            title(sprintf('(%c) %s: \\lambda_2 (\\mum)', 'a' + j - 1, nm{j}), 'FontWeight', 'normal');
            ax = nexttile(t, j + 2); mapplot(ax, x, y, S1(ix(j)).pore, prt, mat, flipud(hot(256)), [0 0.12]);
            title(sprintf('(%c) %s: pore index g_p (%%), riser excluded', 'c' + j - 1, nm{j}), 'FontWeight', 'normal');
            xlabel('x (mm)');
        end
        save2(f, fd, 'fig_s1_maps');
      case 'regulation'
        U = {loadT(rd, 'S5_multishot_passive.mat', 'MS'), loadT(rd, 'S5_multishot_knee.mat', 'MS'), ...
             loadT(rd, 'S5_multishot_coolall.mat', 'MS')};
        Hc = load(fullfile(rd, 'S7c_hybrid_multishot.mat'));
        U{4} = Hc.MSu.T;
        Rg = {loadT(rd, 'S5r_passive.mat', 'MS'), loadT(rd, 'S5r_knee.mat', 'MS'), Hc.MSr.T};
        cu = {cP, cK, cC, cH}; nu = {'Passive', 'Active knee', 'All cooling', 'Hybrid knee'};
        cr = {cP, cK, cH}; nr = {'Passive', 'Active knee', 'Hybrid knee'};
        vars = {'TmoldStart_mean', 'sdas_fillet', 'tCycle'};
        yl = {'Mold mean at shot start (\circC)', 'Fillet mean \lambda_2 (\mum)', 'Cycle time (s)'};
        f = newfig(7.16, 2.3); t = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        for v = 1:3
            nexttile(t); hold on; box on; grid on;
            for k = 1:4, T = U{k}; plot(T.shot, T.(vars{v}), 'o-', 'Color', cu{k}, 'MarkerSize', 3, 'MarkerFaceColor', cu{k}); end
            for k = 1:3
                T = Rg{k}; yy = [T.(vars{v}); repmat(T.(vars{v})(end), 7 - height(T), 1)];
                plot(1:7, yy, 's--', 'Color', cr{k}, 'MarkerSize', 3, 'MarkerFaceColor', 'w');
            end
            xlabel('Shot'); ylabel(yl{v}); xticks(1:7); xlim([0.7 7.3]);
            title(sprintf('(%c)', 'a' + v - 1), 'FontWeight', 'normal', 'HorizontalAlignment', 'left');
        end
        lg = legend([strcat(nu, ' (unregulated)'), strcat(nr, ' (regulated)')], 'NumColumns', 4, 'Box', 'off');
        lg.Layout.Tile = 'south';
        save2(f, fd, 'fig_regulation');
      case 'hybrid'
        H = load(fullfile(rd, 'S7_HYB_points.mat')); pts = H.pts; al = mat == 1;
        f = newfig(3.5, 4.4); t = tiledlayout(f, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = nexttile(t); mapplot(ax, x, y, sd0, al, mat, parula, [22 56]);
        title('(a) passive: \lambda_2 (\mum)', 'FontWeight', 'normal');
        ax = nexttile(t); mapplot(ax, x, y, 100*(pts(1).sdas./sd0 - 1), al, mat, redblue(), [-20 20]);
        title('(b) hybrid knee, 0.014 kWh: \Delta\lambda_2 vs passive (%)', 'FontWeight', 'normal');
        ax = nexttile(t); mapplot(ax, x, y, 100*(pts(2).sdas./sd0 - 1), al, mat, redblue(), [-20 20]);
        title('(c) hybrid, all limits met, 0.045 kWh: \Delta\lambda_2 (%)', 'FontWeight', 'normal'); xlabel('x (mm)');
        save2(f, fd, 'fig_hybrid_maps');
      case 'ident'
        I = load(fullfile(rd, 'S8_identifiability.mat'));
        f = newfig(7.16, 1.9); t = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        nexttile(t); semilogy(1:numel(I.sv), I.sv/I.sv(1), 'o-', 'Color', cK, 'MarkerSize', 3); hold on; grid on;
        yline(1e-2, '--', 'Color', [0.5 0.5 0.5]); xlabel('Singular value index'); ylabel('\sigma_i/\sigma_1');
        title(sprintf('(a) cell-SDAS Jacobian (rank_{eff} = %d)', I.effRank), 'FontWeight', 'normal');
        nexttile(t, [1 2]); imagesc(100*I.Jr); colormap(gca, flipud(hot(256))); colorbar;
        lab = cell(1, 20); for wi = 1:5, for z = 1:4, lab{(wi-1)*4 + z} = sprintf('Z%dW%d', z, wi); end, end
        set(gca, 'XTick', 1:20, 'XTickLabel', lab, 'XTickLabelRotation', 90, 'YTick', 1:3, 'YTickLabel', {'fillet', 'thick', 'thin'}, 'FontSize', 7);
        title('(b) region-mean SDAS change per unit actuation (%), W1 = pre-pour ... W5 = after 80 s', 'FontWeight', 'normal');
        save2(f, fd, 'fig_ident');
      case 'props'
        H = load(fullfile(rd, 'S7_HYB_points.mat')); pts = H.pts;
        f = newfig(7.16, 3.4); t = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = nexttile(t); mapplot(ax, x, y, UTS(sd0), part, mat, parula, [150 185]); ylim([-2 28]);
        title('(a) passive: \sigma_{UTS} (MPa)', 'FontWeight', 'normal');
        ax = nexttile(t); mapplot(ax, x, y, UTS(pts(2).sdas) - UTS(sd0), part, mat, redblue(), [-8 8]); ylim([-2 28]);
        title('(b) hybrid J_1=0: \Delta\sigma_{UTS} (MPa)', 'FontWeight', 'normal');
        ax = nexttile(t); mapplot(ax, x, y, EL(pts(2).sdas) - EL(sd0), part, mat, redblue(), [-1.6 1.6]); ylim([-2 28]);
        title('(c) hybrid J_1=0: \Delta e_f (% points)', 'FontWeight', 'normal');
        nexttile(t, [1 3]); hold on; box on;
        lab = {'Passive 1st', 'Passive periodic', 'Passive regulated', 'Knee 1st', 'Knee periodic', 'Knee regulated', 'Hybrid knee 1st', 'Hybrid J_1=0 1st', 'All cooling* 1st'};
        lam = [35.0 59.3 33.7 32.9 44.6 31.9 32.2 31.0 30.7]; col = [cP; cB; cP; cK; cB; cK; cH; cH; cC];
        u = UTS(lam); e = EL(lam); xx = 1:numel(lam);
        yyaxis left; bh = bar(xx - 0.2, u, 0.38, 'FaceColor', 'flat', 'EdgeColor', 'k'); bh.CData = col;
        ylim([130 180]); ylabel('Fillet \sigma_{UTS} (MPa), bars'); yline(UTS(31.5), 'k--', 'fillet limit (31.5 \mum)', 'LabelHorizontalAlignment', 'left', 'FontSize', 7);
        text(xx - 0.2, u + 0.6, compose('%.0f', u), 'HorizontalAlignment', 'center', 'FontSize', 6.5);
        yyaxis right; plot(xx + 0.2, e, 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 4); ylim([4 10]); ylabel('Fillet e_f (%), diamonds');
        text(xx + 0.2, e + 0.3, compose('%.1f', e), 'HorizontalAlignment', 'center', 'FontSize', 6.5);
        ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
        set(gca, 'XTick', xx, 'XTickLabel', lab, 'FontSize', 7);
        title('(d) fillet mean properties per strategy; *infeasible: thin-section pore index +30 %', 'FontWeight', 'normal');
        save2(f, fd, 'fig_props');
      case 'annual'
        Hh = 4800; tar = 0.445; EF = 0.4041;
        tc = [380 281 268]; E = [0 0.046 0.053]; lamA = [59.3 33.7 31.9];
        n = Hh*3600./tc; ea = E.*n;
        f = newfig(7.16, 2.2); t = tiledlayout(f, 1, 9, 'TileSpacing', 'loose', 'Padding', 'compact');
        nexttile(t, [1 4]); b = bar(1:3, n/1e3, 0.7, 'FaceColor', 'flat', 'EdgeColor', 'k'); b.CData = [cB; cP; cK]; box on;
        for i = 1:3
            text(i, n(i)/1e3 + 2, sprintf('%.1fk', n(i)/1e3), 'HorizontalAlignment', 'center', 'FontSize', 7);
            text(i, n(i)/2e3, sprintf('%.1f MWh\n%.1f t CO_2e\n%.0f MPa', ea(i)/1e3, ea(i)*EF/1e3, UTS(lamA(i))), ...
                'HorizontalAlignment', 'center', 'Color', 'w', 'FontSize', 6);
        end
        set(gca, 'XTick', 1:3, 'XTickLabel', {'Passive\newlineunregulated', 'Passive\newlineregulated', 'Knee\newlineregulated'}, 'XTickLabelRotation', 0, 'TickLabelInterpreter', 'tex'); xlim([0.45 3.55]); ylim([0 78]);
        ylabel('Castings per die-year (thousands)'); title('(a) one die, 4800 h per year', 'FontWeight', 'normal');
        be = @(tr, En, tu, tr_, cp) (En*tr + En*EF*cp/1000)/((tu - tr_)/3600);
        b0 = be(tar, 0.053, 380, 268, 0);
        rows = {'Tariff 0.22-0.67 AED/kWh', be(0.2225,0.053,380,268,0), be(0.6675,0.053,380,268,0);
                'Regulation energy \pm50 %', be(tar,0.0265,380,268,0), be(tar,0.0795,380,268,0);
                'Unregulated cycle \pm10 %', be(tar,0.053,342,268,0), be(tar,0.053,418,268,0);
                'Regulated cycle \pm10 %', be(tar,0.053,380,241,0), be(tar,0.053,380,295,0);
                'Carbon price 0-200 AED/t', be(tar,0.053,380,268,0), be(tar,0.053,380,268,200)};
        [~, o] = sort(abs(cell2mat(rows(:,3)) - cell2mat(rows(:,2)))); rows = rows(o,:);
        nexttile(t, [1 5]); hold on; box on;
        for i = 1:size(rows,1)
            lo = rows{i,2}; hi = rows{i,3};
            patch(b0 + [0 hi-b0 hi-b0 0], i + 0.27*[-1 -1 1 1], cB, 'EdgeColor', 'none');
            patch(b0 + [0 lo-b0 lo-b0 0], i + 0.27*[-1 -1 1 1], cK, 'EdgeColor', 'none');
            text(max(lo, hi) + 0.03, i, sprintf('%.2f-%.2f', min(lo, hi), max(lo, hi)), 'FontSize', 7);
        end
        xline(b0, 'k-'); set(gca, 'YTick', 1:size(rows,1), 'YTickLabel', rows(:,1)); xlim([0 2.6]); ylim([0.3 size(rows,1) + 0.7]);
        xlabel('Break-even die-hour cost (AED h^{-1})');
        title(sprintf('(b) regulation pays if a die-hour costs more than %.2f AED', b0), 'FontWeight', 'normal');
        save2(f, fd, 'fig_annual');
      case 'modes'
        I = load(fullfile(rd, 'S8_identifiability.mat')); [Uu, s, V] = svd(I.Jc, 'econ');
        idx = find(part(:)); lab = cell(1, 20); for wi = 1:5, for z = 1:4, lab{(wi-1)*4 + z} = sprintf('Z%dW%d', z, wi); end, end
        f = newfig(3.5, 3.3); t = tiledlayout(f, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        for m = 1:3
            sg = 1; if m == 1, sg = sign(sum(Uu(:,1))); end
            F = nan(size(part)); F(idx) = Uu(:,m)*sg; v = V(:,m)*sg; [~, top] = sort(abs(v), 'descend'); top = top(1:3);
            drv = strjoin(arrayfun(@(q) sprintf('%s %+.2f', lab{q}, v(q)), top', 'UniformOutput', false), ', ');
            ax = nexttile(t); mapplot(ax, x, y, F/max(abs(F(:)), [], 'omitnan'), part, mat, redblue(), [-1 1]); ylim([-2 28]);
            Fs = F; Fs(~part) = 0; W = conv2(double(part), ones(5)/25, 'same'); Zs = conv2(Fs, ones(5)/25, 'same')./max(W, 1e-9); Zs(~part) = NaN;
            [~, ip] = max(Zs(:)); [~, im] = min(Zs(:)); hold(ax, 'on');
            plot(ax, X(ip), Y(ip), '^', 'MarkerSize', 5, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k');
            if m > 1, plot(ax, X(im), Y(im), 'v', 'MarkerSize', 5, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k'); end
            title(sprintf('(%c) mode %d (\\sigma/\\sigma_1 = %.2f): %s', 'a' + m - 1, m, s(m,m)/s(1,1), drv), 'FontWeight', 'normal', 'FontSize', 7);
        end
        xlabel('x (mm)');
        save2(f, fd, 'fig_modes');
    end
    fprintf('figure %s done\n', which{w});
  catch err
    fprintf('figure %s FAILED: %s (line %d)\n', which{w}, err.message, err.stack(1).line);
  end
end
end

function T = loadT(rd, fn, var)
s = load(fullfile(rd, fn)); T = s.(var).T;
end

function mapplot(ax, x, y, Z, mask, mat, cmap, cl)
Z(~mask) = NaN; axes(ax); hi = imagesc(x, y, Z); set(hi, 'AlphaData', ~isnan(Z)); hold on;
contour(x, y, double(mat == 2), [0.5 0.5], 'Color', [0.6 0.6 0.6], 'LineWidth', 0.3);
set(gca, 'YDir', 'normal', 'Color', [0.91 0.91 0.92]); axis equal; xlim([-2 122]); ylim([-2 57]);
colormap(gca, cmap); clim(cl); colorbar; ylabel('y (mm)');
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
