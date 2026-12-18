%S7_SCREEN Passive-lever screening (hybrid design, S7a): full factorial of
%   die coat (thin-section coat factor 1 / 0.5 = insulating; fillet coat factor 1 / 2 =
%   thin conductive coat), copper-alloy insert at the fillet (off / on), second riser at
%   the thin-section end (off / on), and three actuation schedules (passive, Z2 cooling
%   from pour, all-zone cooling from pour). 48 runs. Saves results/S7a_screen.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); f = fullfile(rd,'S7a_screen.mat');
t0 = tic; while ~isfile(fullfile(here,'..','src','kernel5_verified.txt'))   % levers need kernel5
    if toc(t0) > 1800, error('kernel5 not verified'); end, pause(20); end
P0 = default_params();
acts = {struct('tw',[-P0.tpre 0 P0.tmax],'u',zeros(4,2)), ...
        struct('tw',[-P0.tpre 0 P0.tmax],'u',[0 0; 0 -1; 0 0; 0 0]), ...
        struct('tw',[-P0.tpre 0 P0.tmax],'u',[zeros(4,1) -ones(4,1)])};
actName = {'passive','coolZ2','coolall'};
rows = {};
for cth = [1 0.5], for cfi = [1 2], for ins = [0 1], for r2 = [0 1]
    P = P0; P.coat.thin = cth; P.coat.fillet = cfi; P.ins.on = logical(ins);
    if r2, P.geo.riser2 = [100 116 8 55]*1e-3; end
    R = prepare_run(P);
    for a = 1:3
        o = cast_run(R, acts{a}); Q = postprocess(o, R); r = Q.region;
        rows(end+1,:) = {cth, cfi, ins, r2, actName{a}, o.tSolidAll, Q.tCycle, r.fillet.tf, ...
            r.fillet.sdas, r.thick.sdas, r.thin.sdas, r.fillet.UTS, r.part.pore, r.fillet.pore, ...
            r.thin.pore, r.thick.pore, r.fillet.CSC, Q.kWh, Q.massRiser, Q.kWhMelt, Q.yield, o.complete}; %#ok<AGROW>
    end
end, end, end, end
T = cell2table(rows, 'VariableNames', {'coatThin','coatFillet','insert','riser2','act','tSol','tCycle', ...
    'tfFillet','sdasFillet','sdasThick','sdasThin','utsFillet','porePart','poreFillet','poreThin', ...
    'poreThick','cscFillet','kWh','massRiser','kWhMelt','yield','complete'});
save(f, 'T'); writetable(T, fullfile(rd,'S7a_screen.csv'));
