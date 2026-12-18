function res = inverse_design(tgt, level, opt)
%INVERSE_DESIGN Inverse microstructure solver (F1): compute the zone x window
%   heating/cooling schedule u that produces a prescribed SDAS map.
%
%   min_u  || W (lambda2(u) - lambda2*) ./ lambda2* ||^2 + gamma ||u||^2 + mu * c_pore(u)^2
%   s.t.   -1 <= u <= 1
%
%   Solved with lsqnonlin (trust-region-reflective, Coleman & Li). The Jacobian
%   is formed by forward finite differences with all n+1 forward solves run in
%   parallel (one per worker), so one Jacobian costs ceil((n+1)/workers) solver
%   wall times. Tikhonov term gamma*||u||^2 regularises the ill-posed inverse
%   heat-conduction problem and doubles as an energy proxy.
%
%   tgt   : struct  .name  .lam (target SDAS map, um, NaN = no target)  .w (weights)
%   level : 1 (8 variables) or 2 (20 variables)
%   opt   : .gamma (default 1e-3) .mu (porosity penalty weight, default 1e3, comparable to the misfit)
%           .oneSided (false): if true, tgt.lam is an upper limit (requirement
%             map from prop_limits) and only exceedance is penalised:
%             r = sqrt(w) max(0, (lambda2 - lambda2*)/lambda2*)
%           .P (parameter struct, default default_params(); e.g. another part)
%           .tag (string added to file names, default '')
%           .u0 (warm start, e.g. GA knee point) .h (FD step, 0.05) .maxIter (25)
%           .tol (reachability tolerance on |relative SDAS error|, default 0.02)
%   res   : u*, achieved SDAS map, relative residual map, reachability fraction,
%           energy, porosity, iteration history. Checkpointed every evaluation.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
outdir = fullfile(here,'..','results');
if isfield(opt,'P'), P = opt.P; else, P = default_params(); end
if ~isfield(opt,'oneSided'), opt.oneSided = false; end
if ~isfield(opt,'tag'), opt.tag = ''; end
if isfield(opt,'Pref')                           % hybrid: references from the baseline mold,
    C = opt_setup(opt.Pref, level);              % forward model with the passive levers
    C.R = prepare_run(P); C.P = P;
else
    C = opt_setup(P, level);                     % model, windows, passive porosity
end
if isfield(opt,'Einit') && ~isempty(opt.Einit), C.R.Einit = opt.Einit; end   % cycle-aware: periodic start state
nv = C.nz*C.nw;
if ~isfield(opt,'gamma'),   opt.gamma = 1e-3; end
if ~isfield(opt,'mu'),      opt.mu = 1e3; end   % v2: scaled to the misfit
if ~isfield(opt,'u0'),      opt.u0 = zeros(1,nv); end
if ~isfield(opt,'h'),       opt.h = 0.05; end
if ~isfield(opt,'maxIter'), opt.maxIter = 25; end
if ~isfield(opt,'tol'),     opt.tol = 0.02; end
sel = ~isnan(tgt.lam) & C.part;                  % target cells
w = tgt.w(sel);
ck = fullfile(outdir, sprintf('S3b_inverse%s_%s_L%d_ckpt.mat', opt.tag, tgt.name, level));
hist = struct('x',{},'F',{},'J1',{},'E',{},'pore',{});
if isfile(ck), L = load(ck); hist = L.hist; [~,ib] = min([hist.F]); opt.u0 = hist(ib).x; end

pool = gcp('nocreate');
if isempty(pool)
    try, pool = gcp; catch, pool = []; end      % serial Jacobian if no pool can be started
end
fun = @(x) resid(x);
o = optimoptions('lsqnonlin','Algorithm','trust-region-reflective', ...
    'SpecifyObjectiveGradient',true,'MaxIterations',opt.maxIter, ...
    'FunctionTolerance',1e-6,'StepTolerance',1e-4,'Display','iter');
tic;
[x, resnorm, ~, exitflag, output] = lsqnonlin(fun, opt.u0, -ones(1,nv), ones(1,nv), o);
wall = toc;

% final evaluation and reachability analysis
[r0, aux] = forward(x);
lamAch = aux.o.sdas;
relErr = nan(size(lamAch)); relErr(sel) = (lamAch(sel) - tgt.lam(sel))./tgt.lam(sel);
if opt.oneSided, relErrEval = max(relErr(sel), 0); else, relErrEval = relErr(sel); end
res.name = tgt.name; res.level = level; res.u = reshape(x, C.nz, C.nw); res.tw = C.tw;
res.lamTarget = tgt.lam; res.lamAchieved = lamAch; res.relErr = relErr;
res.reachable = mean(abs(relErrEval) <= opt.tol);      % one-sided: share of cells meeting the limit (within tol)
res.rmsRelErr = sqrt(mean(relErrEval.^2));
res.oneSided = opt.oneSided;
res.Q = postprocess(aux.o, C.R);
res.Eact_kJ = aux.o.Eact/1e3; res.pore_mean = res.Q.pore_part_mean; res.pore_p99 = res.Q.pore_part_p99;
res.viol = aux.viol; res.feasible = aux.viol == 0;
res.passive = C.passive; res.resnorm = resnorm; res.exitflag = exitflag; res.output = output;
res.wall = wall; res.hist = hist; res.opt = opt; res.r0norm = norm(r0);
save(fullfile(outdir, sprintf('S3b_inverse%s_%s_L%d.mat', opt.tag, tgt.name, level)), 'res');

    % nested: residual and Jacobian
    function [r, J] = resid(x)
        if nargout < 2
            r = forward(x); return
        end
        % parallel forward-difference Jacobian (step pointed inward at bounds)
        h = opt.h*ones(1,nv); h(x + h > 1) = -opt.h;
        X = [x; repmat(x,nv,1) + diag(h)];
        Rm = cell(nv+1,1);
        if isempty(pool)
            for m = 1:nv+1, Rm{m} = forward_remote(X(m,:), C, tgt.lam, sel, w, opt); end
        else
            F = parallel.FevalFuture.empty;
            for m = 1:nv+1, F(m) = parfeval(pool, @forward_remote, 1, X(m,:), C, tgt.lam, sel, w, opt); end
            for m = 1:nv+1, [j, rr] = fetchNext(F); Rm{j} = rr; end
        end
        r = Rm{1};
        J = zeros(numel(r), nv);
        for m = 1:nv, J(:,m) = (Rm{m+1} - r)/h(m); end
        log_eval(x, r);
    end

    function [r, aux] = forward(x)
        [r, aux] = forward_remote(x, C, tgt.lam, sel, w, opt);
        log_eval(x, r, aux);
    end

    function log_eval(x, r, aux)
        e.x = x; e.F = sum(r.^2); e.J1 = NaN; e.E = NaN; e.pore = NaN;
        if nargin > 2, e.E = aux.o.Eact/1e3; e.pore = aux.poreMean; end
        hist(end+1) = e; %#ok<SETNU>
        save(ck, 'hist');
    end
end

function [r, aux] = forward_remote(x, C, lam, sel, w, opt)
%FORWARD_REMOTE residual vector for one schedule (runs on a worker).
u = reshape(x, C.nz, []);
o = cast_run(C.R, struct('tw', C.tw, 'u', u));
rl = (o.sdas(sel) - lam(sel))./lam(sel);
if opt.oneSided, rl = max(rl, 0); end
rl = sqrt(w).*rl;
rl(isnan(rl)) = 1;                               % unsolidified cell -> large residual
gp = o.pore(C.part); gp(isnan(gp)) = 0;
cp = pore_viol(o, C);                            % same region-averaged constraint as the GA
r = [rl(:); sqrt(opt.gamma)*x(:); sqrt(opt.mu)*cp];
aux.o = o; aux.poreMean = mean(gp); aux.viol = cp;
end
