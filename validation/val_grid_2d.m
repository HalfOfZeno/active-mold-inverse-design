function val_grid_2d(dx)
%VAL_GRID_2D  V3 (updated model): grid convergence of the plate at spacing dx (m) for the
%   passive mold and Z2 cooling. Grids 1 / 0.5 / 0.25 mm keep every geometry line on a
%   cell face. Region means of t_f, SDAS, Ny*, pore fraction and CSC are
%   saved so convergence of the defect metrics, and of their response to actuation, can be
%   checked. Saves results/V3v2_dx<mm>.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src'));
P = default_params(); P.dx = dx;
R = prepare_run(P);
acts = {struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2)), ...
        struct('tw',[-P.tpre 0 P.tmax],'u',[0 0; 0 -1; 0 0; 0 0])};
names = {'passive','coolZ2'};
M = R.M; reg = M.reg; fn = fieldnames(reg);
for n = 1:2
    o = cast_run(R, acts{n}); Q = postprocess(o, R);
    S.(names{n}).tSolidAll = o.tSolidAll; S.(names{n}).closure = o.closure; S.(names{n}).wall = o.wall;
    for k = 1:numel(fn)
        m = reg.(fn{k});
        S.(names{n}).(fn{k}) = struct('tf', mean(o.tf(m),'omitnan'), 'sdas', mean(o.sdas(m),'omitnan'), ...
            'NyStar', mean(o.NyStar(m),'omitnan'), 'pore', mean(o.pore(m),'omitnan'), ...
            'CSC', mean(Q.map.CSC(m),'omitnan'), 'area', nnz(m)*dx^2);
    end
    S.(names{n}).pore_p99 = prctile(o.pore(reg.part),99);
    S.(names{n}).kWh = Q.kWh;
end
S.dx = dx; S.names = fn;
save(fullfile(here,'..','results',sprintf('V3v2_dx%.2fmm.mat',dx*1e3)),'S');
end
