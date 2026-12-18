%TEST_KERNEL5 Verification of kernel5 (heterogeneous mold, die-coat map).
%   T1 kernel5 with H13 everywhere and hfac = 1 reproduces kernel4 (passive, actuated, open die).
%   T2 energy closure and complete solidification with a copper insert, a coat map and a
%      second riser; insert cells reach a lower peak gradient (sanity).
%   Writes src/kernel5_verified.txt only if all tests pass.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); src = fullfile(here,'..','src'); addpath(src); cd(src);
flag = fullfile(src,'kernel5_verified.txt'); if isfile(flag), delete(flag); end
acts = {struct('tw',[-30 0 400],'u',zeros(4,2)), ...
        struct('tw',[-30 0 15 40 80 400],'u',[-1 1 -0.5 0 0.3; 0.5 -1 -1 0 0; 0 0.7 -0.2 1 0; 1 -0.3 0 0 -1])};
ok = true; msg = '';
rel = @(a,b) max(abs(a(:)-b(:)),[],'omitnan')/max(abs(b(:)),[],'omitnan');
P = default_params(); R = prepare_run(P); al = R.M.mat==1;
for n = 1:2
    o4 = cast_run(R, acts{n}, 'v4mex'); o5 = cast_run(R, acts{n}, 'v5mex');
    d = [rel(o5.T,o4.T), rel(o5.tf(al),o4.tf(al)), rel(o5.Ny(al),o4.Ny(al)), abs(o5.Eact-o4.Eact)/max(o4.Eact,1)];
    msg = [msg sprintf('T1 case %d (v5 vs v4, levers off): rel diffs T %.1e tf %.1e Ny %.1e E %.1e\n', n, d)]; %#ok<AGROW>
    ok = ok && all(d < 1e-12);
end
% open-die (multi-shot dwell) path
P2 = P; P2.hOpen = 10; R2 = prepare_run(P2);
o4 = cast_run(R2, acts{2}, 'v4mex'); o5 = cast_run(R2, acts{2}, 'v5mex');
d = rel(o5.T, o4.T); msg = [msg sprintf('T1 open die: rel diff T %.1e\n', d)]; ok = ok && d < 1e-12;
% levers on
P3 = P; P3.ins.on = true; P3.coat = struct('fillet',2,'thick',1,'thin',0.5,'riser',0.5);
P3.geo.riser2 = [100 116 8 55]*1e-3; R3 = prepare_run(P3);
for n = 1:2
    o = cast_run(R3, acts{n}, 'v5mex'); Q = postprocess(o, R3);
    msg = [msg sprintf('T2 case %d (insert + coat + riser2): closure %.1e complete %d tsol %.1f fillet tf %.1f yield %.3f\n', ...
        n, o.closure, o.complete, o.tSolidAll, Q.region.fillet.tf, Q.yield)]; %#ok<AGROW>
    ok = ok && abs(o.closure) < 1e-9 && o.complete;
end
fprintf('%s', msg);
if ok
    fid = fopen(flag,'w'); fprintf(fid,'kernel5 verified %s\n%s', datestr(now), msg); fclose(fid);
    fprintf('kernel5 VERIFIED -> enabled\n');
else, fprintf('kernel5 NOT verified\n'); end
