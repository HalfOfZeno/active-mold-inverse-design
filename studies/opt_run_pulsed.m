function opt_run_pulsed(popSize, maxGen, tag)
%OPT_RUN_PULSED S10: multi-objective optimisation of pulsed (bang-bang) schedules: per zone a
%   mode (cool / idle / heat), a switch-on time in [-30, 120] s and a duration in [0, 150] s
%   (12 variables). Same objectives, limit map and porosity constraint as S3 (baseline mold).
%   Files: results/S10_<tag>_ckpt.mat, results/S10_<tag>_result.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src')); addpath(here);
outdir = fullfile(here,'..','results');
P = default_params(); C = opt_setup(P, 1); nz = C.nz; nv = 3*nz;
ckpt = fullfile(outdir, sprintf('S10_%s_ckpt.mat', tag));
gen0 = 0; genLeft = maxGen;
if isfile(ckpt), L = load(ckpt); gen0 = L.gen; genLeft = max(maxGen - gen0, 1); end
opts = optimoptions('gamultiobj', 'PopulationSize', popSize, 'MaxGenerations', genLeft, ...
    'UseParallel', true, 'Display', 'iter', 'FunctionTolerance', 1e-4, ...
    'MaxStallGenerations', 15, 'OutputFcn', @(o,s,f) save_ckpt(o,s,f,ckpt,C,gen0));
if isfile(ckpt)
    opts.InitialPopulationMatrix = L.pop;
else
    seed = [zeros(1,nz), zeros(1,nz), zeros(1,nz);              % passive
            -ones(1,nz), -30*ones(1,nz), 150*ones(1,nz);         % all cooling throughout
            0 -1 0 0, -30*ones(1,nz), 40*ones(1,nz)];            % Z2 cooling burst -30..+10 s
    opts.InitialPopulationMatrix = seed;
end
lb = [-ones(1,nz), -30*ones(1,nz), zeros(1,nz)];
ub = [ ones(1,nz), 120*ones(1,nz), 150*ones(1,nz)];
fit = @(x) pen(opt_pulsed_raw(x, C), C);
tic; [x, fval, exitflag, output, pop, scores] = gamultiobj(fit, nv, [], [], [], [], lb, ub, [], opts); wall = toc;
nf = size(x,1); raw = nan(nf,3);
parfor i = 1:nf, raw(i,:) = opt_pulsed_raw(x(i,:), C); end
feas = raw(:,3) == 0;
save(fullfile(outdir, sprintf('S10_%s_result.mat', tag)), 'x', 'fval', 'exitflag', 'output', ...
    'pop', 'scores', 'C', 'wall', 'popSize', 'maxGen', 'raw', 'feas');
end

function F = pen(J, C)
F = [J(1) + C.penalty*J(3), J(2) + C.penalty*J(3)];
end

function [state, options, changed] = save_ckpt(options, state, flag, ckpt, C, gen0)
changed = false;
if any(strcmp(flag, {'iter','done'}))
    pop = state.Population; scores = state.Score; gen = gen0 + state.Generation; %#ok<NASGU>
    save(ckpt, 'pop', 'scores', 'gen', 'C');
end
end
