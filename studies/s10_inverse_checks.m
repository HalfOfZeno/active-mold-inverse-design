function s10_inverse_checks(stages)
%S10_INVERSE_CHECKS Verification of the inverse microstructure solver.
%   'MT'   manufactured-target test: the SDAS map of a known schedule u* (reachable
%          by construction) is given to the solver from u0 = 0 with the porosity
%          penalty off (mu = 0) and negligible regularization; the solver must
%          recover the map (in-band fraction -> 1). The distance between the
%          recovered u and u* shows the non-uniqueness implied by the rank deficit.
%   'MS1','MS2' multistart for target T1 (fillet) from a cooling start and a random start.
%   'KMS1' multistart for the active knuckle requirement map from a cooling start.
%   Each stage is skipped if its result exists; checkpoints resume interrupted runs.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stages = {'MT','MS1','MS2','KMS1'}; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); lg = fullfile(rd,'s10_log.txt');
say = @(m) logline(lg, m);
P = default_params(); C = opt_setup(P, 2); T = inverse_targets(C); nv = C.nz*C.nw;
for s = 1:numel(stages)
  try
    switch stages{s}
      case 'MT'
        f = fullfile(rd,'S10_manufactured.mat'); if isfile(f), continue, end
        say('MT start'); rng(7); ustar = 0.6*(2*rand(1,nv)-1);
        o = cast_run(C.R, struct('tw', C.tw, 'u', reshape(ustar, C.nz, C.nw)));
        lam = nan(size(o.sdas)); lam(C.part) = o.sdas(C.part);
        tgt = struct('name','manufactured','lam',lam,'w',T(1).w);
        res = inverse_design(tgt, 2, struct('tag','_MT','mu',0,'gamma',1e-6,'maxIter',25));
        du = res.u(:)' - ustar;
        D = struct('ustar',ustar,'ustarViol',pore_viol(o, C),'reach',res.reachable, ...
            'rms',res.rmsRelErr,'maxAbsErr',max(abs(res.relErr(C.part)),[],'omitnan'), ...
            'uDist',norm(du)/norm(ustar),'uMaxDiff',max(abs(du)),'iters',res.output.iterations);
        save(f,'D','res'); say(sprintf('MT done: in band %.3f, rms %.4f, max %.4f, |du|/|u*| %.2f', D.reach, D.rms, D.maxAbsErr, D.uDist));
      case {'MS1','MS2'}
        f = fullfile(rd, sprintf('S3b_inverse_%s_fillet_L2.mat', stages{s})); if isfile(f), continue, end
        if strcmp(stages{s},'MS1'), u0 = -0.5*ones(1,nv); else, rng(11); u0 = 0.5*(2*rand(1,nv)-1); end
        say([stages{s} ' start']);
        res = inverse_design(T(1), 2, struct('tag',['_' stages{s}],'u0',u0,'maxIter',25));
        say(sprintf('%s done: in band %.3f, rms %.4f, fillet %.2f um, E %.0f kJ, viol %.4f', stages{s}, ...
            res.reachable, res.rmsRelErr, mean(res.lamAchieved(C.R.M.reg.fillet),'omitnan'), res.Eact_kJ, res.viol));
      case 'KMS1'
        f = fullfile(rd,'S3b_inverse_KMS1_knuckle_req_L2.mat'); if isfile(f), continue, end
        Pk = default_params(); Pk.geo.part = 'knuckle'; Pk.tmax = 700; Rk = prepare_run(Pk); Mk = Rk.M;
        K = load(fullfile(rd,'K2_knuckle_requirements.mat'));
        tgt.name = 'knuckle_req'; tgt.lam = K.lamMax;
        tgt.w = zeros(size(Mk.mat)); tgt.w(Mk.reg.part) = 1; tgt.w(Mk.reg.fillet) = 3;
        say('KMS1 start');
        res = inverse_design(tgt, 2, struct('P',Pk,'oneSided',true,'tag','_KMS1','maxIter',20,'gamma',1e-3,'u0',-0.5*ones(1,nv)));
        say(sprintf('KMS1 done: meets %.3f, E %.0f kJ, viol %.4f', res.reachable, res.Eact_kJ, res.viol));
    end
  catch err
    say(sprintf('%s FAILED: %s (%s:%d)', stages{s}, err.message, err.stack(1).name, err.stack(1).line));
  end
end
end

function logline(f, m)
fid = fopen(f,'a'); fprintf(fid,'%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid); disp(m);
end
