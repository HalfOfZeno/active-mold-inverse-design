function T = s2_analyse(S, outdir)
%S2_ANALYSE Thermal-lag authority map from s2_case results (struct array S).
%   Authority = change in fillet-region mean local solidification time (and SDAS)
%   produced by full Z2 cooling/heating started at onset, relative to the
%   passive mold with the same channel standoff.
%   Diffusion time of the mold wall between channel and cavity: t_d = d^2/alpha_H13.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
P = default_params();
aH = P.h13.ks/(P.h13.rho*P.h13.cps);
d2 = [S.d2]; on = [S.onset]; md = [S.mode];
D = unique(d2); ON = unique(on(~isnan(on)));
dtf = nan(numel(D), numel(ON), 2); dsd = dtf;
rows = {};
for i = 1:numel(D)
    ref = S(d2==D(i) & isnan(on));
    for j = 1:numel(ON)
        for m = 1:2
            mode = 2*m-3;   % -1 cooling, +1 heating
            s = S(d2==D(i) & on==ON(j) & md==mode);
            dtf(i,j,m) = 100*(s.tf_fillet - ref.tf_fillet)/ref.tf_fillet;
            dsd(i,j,m) = 100*(s.sdas_fillet - ref.sdas_fillet)/ref.sdas_fillet;
            rows(end+1,:) = {1e3*D(i), 1e3*s.standoff, ON(j), mode, ref.tf_fillet, s.tf_fillet, ...
                dtf(i,j,m), dsd(i,j,m), s.tf_thick, s.Ny_min_part, s.Eact/1e3}; %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'d_nom_mm','d_actual_mm','onset_s','mode', ...
    'tf_fillet_ref_s','tf_fillet_s','dtf_pct','dSDAS_pct','tf_thick_s','Ny_min','E_act_kJ'});
writetable(T, fullfile(outdir,'S2_thermal_lag.csv'));

f = figure('Visible','off','Position',[100 100 1000 380]);
ttl = {'Full cooling of Z2','Full heating of Z2'};
for m = 1:2
    subplot(1,2,m);
    imagesc(ON, 1e3*D, dtf(:,:,m)); set(gca,'YDir','normal'); colorbar;
    hold on;
    for i = 1:numel(D)
        for j = 1:numel(ON)
            text(ON(j), 1e3*D(i), sprintf('%+.1f', dtf(i,j,m)), 'HorizontalAlignment','center','FontSize',8);
        end
    end
    td = (D.^2)/aH;   % diffusion time
    plot(max(-td, min(ON)-5), 1e3*D, 'w--o', 'LineWidth', 1.2);   % onset = -d^2/alpha (lead equal to diffusion time)
    xlim([min(ON)-7.5 max(ON)+7.5]);
    xlabel('Actuation onset relative to pour (s)'); ylabel('Z2 standoff d (mm)');
    title({ttl{m}, '\Delta t_f at fillet vs passive (%)'});
end
colormap(parula);
exportgraphics(f, fullfile(outdir,'S2_thermal_lag_map.png'), 'Resolution', 200);
save(fullfile(outdir,'S2_thermal_lag.mat'), 'S', 'T', 'dtf', 'dsd', 'D', 'ON');
end
