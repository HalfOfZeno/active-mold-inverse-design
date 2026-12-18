%TEST_KERNEL3 Build cast_kernel3_mex and verify it reproduces cast_kernel2_mex exactly
%   (all shared outputs) on a passive and an actuated case. Writes
%   src/kernel3_verified.txt only if verification passes, which enables it in cast_run.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); src = fullfile(here,'..','src');
addpath(src); cd(src);
flag = fullfile(src,'kernel3_verified.txt'); if isfile(flag), delete(flag); end
dm = dir(fullfile(src,'cast_kernel3_mex.mexw64')); ds = dir(fullfile(src,'cast_kernel3.m'));
if isempty(dm) || dm.datenum < ds.datenum
    run(fullfile(src,'build_mex3.m'));      % rebuild only if the MEX is older than the source
end
P = default_params(); R = prepare_run(P); al = R.M.mat==1;
acts = {struct('tw',[-30 0 400],'u',zeros(4,2)), ...
        struct('tw',[-30 0 15 40 80 400],'u',[-1 1 -0.5 0 0.3; 0.5 -1 -1 0 0; 0 0.7 -0.2 1 0; 1 -0.3 0 0 -1])};
ok = true; msg = '';
for n = 1:numel(acts)
    o2 = cast_run(R, acts{n}, 'v2mex'); o3 = cast_run(R, acts{n}, 'v3mex');
    d = [max(abs(o2.T(:)-o3.T(:)),[],'omitnan'), max(abs(o2.tf(al)-o3.tf(al))), ...
         max(abs(o2.Ny(al)-o3.Ny(al))), abs(o2.Eact-o3.Eact)];
    nanCSC = mean(isnan(o3.tF60(al)) | isnan(o3.tF10(al)) | isnan(o3.tF01(al)));
    msg = [msg sprintf('case %d: max diffs T %.1e, tf %.1e, Ny %.1e, E %.1e | CSC-missing fraction %.3f | %.1f s\n', ...
        n, d, nanCSC, o3.wall)]; %#ok<AGROW>
    ok = ok && all(d == 0) && nanCSC == 0;
end
% hOpen > 0 must change only pre-pour mold behaviour (sanity check, not equality)
P2 = P; P2.hOpen = 35; R2 = prepare_run(P2); o4 = cast_run(R2, acts{1}, 'v3mex');
msg = [msg sprintf('hOpen=35 sanity: closure %.1e, tSolid %.2f vs %.2f s\n', o4.closure, o4.tSolidAll, o2.tSolidAll)];
ok = ok && abs(o4.closure) < 1e-9;
fprintf('%s', msg);
if ok
    fid = fopen(flag,'w'); fprintf(fid,'kernel3 verified %s\n%s', datestr(now), msg); fclose(fid);
    fprintf('kernel3 VERIFIED -> enabled\n');
else
    fprintf('kernel3 NOT verified -> cast_run keeps kernel2\n');
end
