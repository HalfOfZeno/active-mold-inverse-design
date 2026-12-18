function run_v2_aux()
%RUN_V2_AUX Serial v2 re-runs that do not need a pool (submit with 'Pool', 0):
%   V3 grids 1 / 0.5 mm, S1 baselines, S2 thermal-lag map, S5 multishot (passive, all-cool),
%   then the 0.25 mm V3 grid (longest). Every step is skipped if its file exists.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
addpath(fullfile(here,'..','validation'));
rd = fullfile(here,'..','results'); logf = fullfile(rd,'run_v2_aux_log.txt');
say = @(m) logline(logf, m);
P = default_params();
say('aux start (v2 model)');
for dx = [1e-3 0.5e-3]
    if ~isfile(fullfile(rd,sprintf('V3v2_dx%.2fmm.mat',dx*1e3))), val_grid_2d(dx); say(sprintf('V3 dx %.2f mm done', dx*1e3)); end
end
if ~isfile(fullfile(rd,'S1_baselines.mat'))
    nm = {'passive','hotmold','coolall','coolZ2'};
    for k = 1:4, S1(k) = s1_case(nm{k}); end %#ok<AGROW>
    save(fullfile(rd,'S1_baselines.mat'), 'S1', '-v7.3'); say('S1 done');
end
if ~isfile(fullfile(rd,'S2_thermal_lag.mat'))
    D = [6 10 15 20 30]*1e-3; ON = [-30 -15 0 10 20]; S = [];
    for i = 1:numel(D)
        S = [S, s2_case(D(i), NaN, 0)]; %#ok<AGROW>
        for j = 1:numel(ON), for md = [-1 1], S = [S, s2_case(D(i), ON(j), md)]; end, end %#ok<AGROW>
    end
    s2_analyse(S, rd); say('S2 done');
end
cases = {'passive', zeros(4,2); 'coolall', [zeros(4,1) -ones(4,1)]};
for k = 1:2
    f = fullfile(rd, sprintf('S5_multishot_%s.mat', cases{k,1}));
    if ~isfile(f)
        MS = multishot(P, struct('tw',[-P.tpre 0 P.tmax],'u',cases{k,2}), 15, 1); save(f,'MS');
        say(sprintf('S5 %s done (%d shots)', cases{k,1}, MS.nShots));
    end
end
if ~isfile(fullfile(rd,'V3v2_dx0.25mm.mat')), say('V3 0.25 mm start'); val_grid_2d(0.25e-3); say('V3 0.25 mm done'); end
say('aux end');
end

function logline(f, m)
fid = fopen(f, 'a'); fprintf(fid, '%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid);
end
