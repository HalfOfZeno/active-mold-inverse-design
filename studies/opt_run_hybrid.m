function opt_run_hybrid(level, popSize, maxGen, tag, Pfix)
%OPT_RUN_HYBRID S7b: multi-objective optimisation of actuation + passive levers (die-coat
%   factors of fillet / thin / thick in [0.3, 2], copper insert radius in [0, 15] mm) for a
%   fixed riser configuration Pfix (default baseline). Objectives, limit map and porosity
%   constraint are those of the baseline passive mold (opt_setup on default_params).
%   Checkpoint / result files: results/S7_<tag>_ckpt.mat, results/S7_<tag>_result.mat.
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
C = opt_setup(P, level);                    % baseline references
if nargin >= 5 && ~isempty(Pfix), C.P = Pfix; end
Mf = build_model(C.P); C.nz = Mf.nz;               % riserless variant adds the gate heater Z5
nAct = C.nz*C.nw; nv = nAct + 6;                   % + coat x3, insert radius, Z2 standoff, Z2 angle

ckpt = fullfile(outdir, sprintf('S7_%s_ckpt.mat', tag));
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
    pas = [1 1 1 0 10e-3 0];                    % baseline mold levers (Z2 at 10 mm, 45 deg)
    seed = zeros(5, nv); seed(:, nAct+1:end) = repmat(pas, 5, 1);
    seed(2,1:nAct) = -1;
    u = zeros(C.nz, C.nw); u(2,:) = -1; seed(3,1:nAct) = u(:)';
    seed(4,nAct+1:end) = [2 0.5 1 12e-3 6e-3 0]; % conductive fillet coat, insulated thin, insert, close Z2
    seed(5,1:nAct) = u(:)'; seed(5,nAct+1:end) = [2 0.5 1 12e-3 6e-3 0];
    opts.InitialPopulationMatrix = seed;
end
lb = [-ones(1,nAct), 0.3 0.3 0.3 0     4e-3  -30];
ub = [ ones(1,nAct), 2   2   2   15e-3 14e-3  30];
tic;
[x, fval, exitflag, output, pop, scores] = gamultiobj(@(x) opt_hybrid_objective(x, C), nv, ...
    [], [], [], [], lb, ub, [], opts);
wall = toc;
% feasibility audit of the final front: unpenalised objectives + violation
nf = size(x,1); raw = nan(nf,3);
parfor i = 1:nf, raw(i,:) = opt_hybrid_raw(x(i,:), C); end
feas = raw(:,3) == 0;
save(fullfile(outdir, sprintf('S7_%s_result.mat', tag)), 'x', 'fval', 'exitflag', ...
    'output', 'pop', 'scores', 'C', 'wall', 'level', 'popSize', 'maxGen', 'raw', 'feas');
end

function [state, options, changed] = save_ckpt(options, state, flag, ckpt, C, gen0)
changed = false;
if any(strcmp(flag, {'iter','done'}))
    pop = state.Population; scores = state.Score; gen = gen0 + state.Generation; %#ok<NASGU>
    save(ckpt, 'pop', 'scores', 'gen', 'C');
end
end
