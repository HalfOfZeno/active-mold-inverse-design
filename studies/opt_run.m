function opt_run(level, popSize, maxGen, tag)
%OPT_RUN Multi-objective optimisation of the zone x window actuation (study S3).
%   level 1: 2 windows [-30,0],[0,end] -> 8 variables
%   level 2: 5 windows [-30,0],[0,15],[15,40],[40,80],[80,end] -> 20 variables
%   Runs gamultiobj (controlled-elitist NSGA-II) with parallel evaluation,
%   checkpointing the population every generation so a run can be resumed
%   (if results/S3_<tag>_ckpt.mat exists it is used as the initial population).
%   Run inside a batch job:  batch(@opt_run, 0, {1, 80, 40, 'L1'}, 'Pool', 5)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src')); addpath(here);
outdir = fullfile(here,'..','results');
P = default_params();
C = opt_setup(P, level);
nv = C.nz*C.nw;

ckpt = fullfile(outdir, sprintf('S3_%s_ckpt.mat', tag));
gen0 = 0; genLeft = maxGen;
if isfile(ckpt)
    L = load(ckpt); gen0 = L.gen; genLeft = max(maxGen - gen0, 1);   % only the remaining generations
end
opts = optimoptions('gamultiobj', 'PopulationSize', popSize, 'MaxGenerations', genLeft, ...
    'UseParallel', true, 'Display', 'iter', 'FunctionTolerance', 1e-4, ...
    'MaxStallGenerations', 15, 'OutputFcn', @(o,s,f) save_ckpt(o,s,f,ckpt,C,gen0));
if isfile(ckpt)
    opts.InitialPopulationMatrix = L.pop;
    fprintf('Resuming from checkpoint (generation %d, %d remaining)\n', gen0, genLeft);
else
    % seed: passive, all-cool, Z2-cool, and random
    seed = zeros(3, nv);
    seed(2,:) = -1;
    u = zeros(C.nz, C.nw); u(2,:) = -1; seed(3,:) = u(:)';
    opts.InitialPopulationMatrix = seed;
end
lb = -ones(1,nv); ub = ones(1,nv);
tic;
[x, fval, exitflag, output, pop, scores] = gamultiobj(@(x) opt_objective(x, C), nv, ...
    [], [], [], [], lb, ub, [], opts);
wall = toc;
% feasibility audit of the final front: unpenalised objectives + violation
nf = size(x,1); raw = nan(nf,3);
parfor i = 1:nf, raw(i,:) = opt_eval_raw(x(i,:), C); end
feas = raw(:,3) == 0;
save(fullfile(outdir, sprintf('S3_%s_result.mat', tag)), 'x', 'fval', 'exitflag', ...
    'output', 'pop', 'scores', 'C', 'wall', 'level', 'popSize', 'maxGen', 'raw', 'feas');
end

function [state, options, changed] = save_ckpt(options, state, flag, ckpt, C, gen0)
changed = false;
if any(strcmp(flag, {'iter','done'}))
    pop = state.Population; scores = state.Score; gen = gen0 + state.Generation; %#ok<NASGU>
    save(ckpt, 'pop', 'scores', 'gen', 'C');
end
end
