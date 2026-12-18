%TEST_KERNEL4 Checks of the production kernel and of the new physics options.
%   T1  kernel4_mex with the v2 options off reproduces kernel3_mex (and therefore
%       kernel2_mex, verified bit-exact earlier) on a passive and an actuated case.
%   T2  kernel2_mex reproduces the cell-loop reference kernel (cast_kernel, v1) on the
%       same 2D cases, including the pre-pour (alloy-inactive) window.
%   T3  v2 model: energy closure, complete solidification, thermostat holds the heated
%       bore wall at or below Twmax.
%   Writes src/kernel4_verified.txt only if all tests pass (enables v4mex in cast_run).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); src = fullfile(here,'..','src');
addpath(src); cd(src);
flag = fullfile(src,'kernel4_verified.txt'); if isfile(flag), delete(flag); end
dm = dir(fullfile(src,'cast_kernel4_mex.mexw64')); ds = dir(fullfile(src,'cast_kernel4.m'));
if isempty(dm) || dm.datenum < ds.datenum, run(fullfile(src,'build_mex4.m')); end
acts = {struct('tw',[-30 0 400],'u',zeros(4,2)), ...
        struct('tw',[-30 0 15 40 80 400],'u',[-1 1 -0.5 0 0.3; 0.5 -1 -1 0 0; 0 0.7 -0.2 1 0; 1 -0.3 0 0 -1])};
ok = true; msg = '';

% legacy (v1) parameter set
P1 = default_params();
P1.al = struct('type','scheil','rho',2500,'ks',150,'kl',66,'cps',960,'cpl',1160, ...
               'L',425e3,'Tf',660.5,'TL',614,'TE',577,'kp',0.13);
P1 = rmfield(P1,{'hConv','emis'}); P1.endLoss = false; P1.act = rmfield(P1.act,{'Twmax','dTw'});
R1 = prepare_run(P1); al = R1.M.mat==1;
rel = @(a,b) max(abs(a(:)-b(:)),[],'omitnan')/max(abs(b(:)),[],'omitnan');
for n = 1:numel(acts)
    o3 = cast_run(R1, acts{n}, 'v3mex'); o4 = cast_run(R1, acts{n}, 'v4mex');
    d = [rel(o4.T,o3.T), rel(o4.tf(al),o3.tf(al)), rel(o4.Ny(al),o3.Ny(al)), abs(o4.Eact-o3.Eact)/max(o3.Eact,1)];
    msg = [msg sprintf('T1 case %d (v4 vs v3, v2 options off): rel diffs T %.1e tf %.1e Ny %.1e E %.1e\n', n, d)]; %#ok<AGROW>
    ok = ok && all(d < 1e-9);
end
% T2: kernel2 vs cell-loop reference
P1s = P1; P1s.tmax = 20; P1s.Tstop = inf; R1s = prepare_run(P1s);   % short window: interpreted fallback is slow
for n = 1:numel(acts)
    o2 = cast_run(R1s, acts{n}, 'v2mex');
    try, o1 = cast_run(R1s, acts{n}, 'v1mex'); ref = 'v1mex';
    catch, o1 = cast_run(R1s, acts{n}, 'v1'); ref = 'v1'; end
    d = [rel(o2.T,o1.T), rel(o2.tL(al),o1.tL(al)), 0, abs(o2.Eact-o1.Eact)/max(o1.Eact,1)];
    msg = [msg sprintf('T2 case %d, 0-20 s (v2mex vs %s cell loop): rel diffs T %.1e tL %.1e - %.0f E %.1e\n', n, ref, d)]; %#ok<AGROW>
    ok = ok && all(d < 1e-9);
end
% T3: v2 model
P = default_params(); R = prepare_run(P); al = R.M.mat==1;
for n = 1:numel(acts)
    o = cast_run(R, acts{n}, 'v4mex');
    msg = [msg sprintf('T3 case %d (v2 model): closure %.1e, complete %d, tsol %.1f s\n', n, o.closure, o.complete, o.tSolidAll)]; %#ok<AGROW>
    ok = ok && abs(o.closure) < 1e-9 && o.complete;
end
% thermostat: Z2 at full heat for the whole run, stop 60 s after pour
P3 = P; P3.tmax = 60; P3.Tstop = inf; R3 = prepare_run(P3);
o = cast_run(R3, struct('tw',[-30 60],'u',[0;1;0;0]), 'v4mex');
wall = false(size(R3.M.mat)); wall(R3.L.idxM(R3.L.bzC(R3.L.bzZ==2) - R3.L.nA)) = true;
Tw = max(o.T(wall));
msg = [msg sprintf('T3 thermostat: max Z2 bore-wall T at 60 s = %.1f C (limit %.0f)\n', Tw, P.act.Twmax)];
ok = ok && Tw <= P.act.Twmax + 1;
fprintf('%s', msg);
if ok
    fid = fopen(flag,'w'); fprintf(fid,'kernel4 verified %s\n%s', datestr(now), msg); fclose(fid);
    fprintf('kernel4 VERIFIED -> enabled\n');
else
    fprintf('kernel4 NOT verified\n');
end
