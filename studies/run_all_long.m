function run_all_long(stages, L2pop, L2gen, sobolN)
%RUN_ALL_LONG Overnight pipeline (submit with batch(@run_all_long,0,{stages},'Pool',5)).
%   Every stage is checkpointed and skipped if its result file already exists,
%   so the pipeline can be stopped and resubmitted at any point.
%   Stages: 'L1' GA level 1 | 'L2' GA level 2 | 'INV' inverse targets T1-T3 |
%           'SOBOL' Sobol/Monte Carlo on the L2 knee schedule | 'MS' cyclic steady state
%   Stages run in the order given. Inverse runs at Level 2 (20 variables); its
%   warm start and the Sobol / multi-shot schedule use the best available knee
%   (L2 if finished, otherwise the L1 knee expanded to the five L2 windows).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stages = {'L1','INV','MS','KNU','SOBOL','L2'}; end
if nargin < 2, L2pop = 60; end      % v2: reduced Level-2 GA (deadline)
if nargin < 3, L2gen = 20; end
if nargin < 4, sobolN = 64; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results');
logf = fullfile(rd,'run_all_long_log.txt');
say = @(m) logline(logf, m);
P = default_params();
say(sprintf('pipeline start: %s', strjoin(stages,',')));

for st = 1:numel(stages)
    switch stages{st}
        case 'L1'
            if ~isfile(fullfile(rd,'S3_L1_result.mat'))
                say('L1 GA start'); opt_run(1, 60, 40, 'L1'); say('L1 GA done');
            end
        case 'L2'
            if ~isfile(fullfile(rd,'S3_L2_result.mat'))
                say(sprintf('L2 GA start (pop %d, gen %d)', L2pop, L2gen)); opt_run(2, L2pop, L2gen, 'L2'); say('L2 GA done');
            end
        case 'INV'
            [knee2, ~] = best_knee(rd);
            C = opt_setup(P, 2); T = inverse_targets(C);
            for t = 1:numel(T)
                if isfile(fullfile(rd, sprintf('S3b_inverse_%s_L2.mat', T(t).name))), continue, end
                o = struct('maxIter', 20);
                if ~isempty(knee2), o.u0 = knee2; end
                say(sprintf('inverse %s L2 start', T(t).name));
                inverse_design(T(t), 2, o);
                say(sprintf('inverse %s L2 done', T(t).name));
            end
        case 'SOBOL'
            [knee2, tag] = best_knee(rd);
            if isempty(knee2), say('sobol skipped: no knee'); continue, end
            act = struct('tw', [-P.tpre 0 15 40 80 P.tmax], 'u', reshape(knee2, 4, []));
            if ~isfile(fullfile(rd,'S4_sobol_knee.mat')), sobol_setup(sobolN, act, 'knee'); end
            say(sprintf('sobol start (N = %d, knee from %s)', sobolN, tag)); sobol_eval('knee', 60); sobol_analyse('knee'); say('sobol done');
        case 'KNU'
            if ~isfile(fullfile(rd,'S3b_inverse_K_knuckle_req_L2.mat'))
                say('knuckle case start'); case_knuckle('all'); say('knuckle case done');
            end
        case 'MS'
            [knee2, tag] = best_knee(rd);
            f = fullfile(rd, 'S5_multishot_knee.mat');
            if ~isempty(knee2) && ~isfile(f)
                say(sprintf('multishot knee (%s) start', tag));
                MS = multishot(P, struct('tw', [-P.tpre 0 15 40 80 P.tmax], 'u', reshape(knee2, 4, [])), 15, 1);
                MS.kneeSource = tag; save(f, 'MS');
                say(sprintf('multishot knee done (%d shots)', MS.nShots));
            end
    end
end
say('pipeline end');
end

function [k2, tag] = best_knee(rd)
%BEST_KNEE Knee schedule as a 20-element Level-2 vector (L2 front if available,
%   else the L1 knee expanded: pre-pour window kept, post-pour value repeated).
k2 = []; tag = '';
f2 = fullfile(rd,'S3_L2_result.mat'); f1 = fullfile(rd,'S3_L1_result.mat');
if isfile(f2)
    G = load(f2); [~, k2] = pick_knee(feas_x(G), feas_f(G)); tag = 'L2';
elseif isfile(f1)
    G = load(f1); [~, k1] = pick_knee(feas_x(G), feas_f(G));
    u1 = reshape(k1, 4, 2); u2 = [u1(:,1), repmat(u1(:,2), 1, 4)];
    k2 = u2(:)'; tag = 'L1-expanded';
end
end

function x = feas_x(G)
% knee is picked among feasible front points only (unpenalised objectives)
if isfield(G,'feas') && any(G.feas), x = G.x(G.feas,:); else, x = G.x; end
end

function f = feas_f(G)
if isfield(G,'feas') && any(G.feas), f = G.raw(G.feas,1:2); else, f = G.fval; end
end

function tw = opt_setup_tw(P, level)
if level == 1, tw = [-P.tpre 0 P.tmax]; else, tw = [-P.tpre 0 15 40 80 P.tmax]; end
end

function logline(f, m)
fid = fopen(f, 'a'); fprintf(fid, '%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid);
end
