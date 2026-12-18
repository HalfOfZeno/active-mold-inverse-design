%FINAL_VERIFY Fresh re-run of the verification tests before submission (standalone, logged).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = 'C:\Users\yoges\Documents\MECE670_ActiveMold';
addpath(fullfile(here,'src'), fullfile(here,'studies'), fullfile(here,'validation')); cd(fullfile(here,'validation'));
diary(fullfile(here,'results','final_verify_log.txt')); diary on
fprintf('==== final_verify %s ====\n', datestr(now));
try, val_stefan; fprintf('val_stefan OK\n'); catch e, fprintf('val_stefan FAILED: %s\n', e.message); end
try, val_mushy; fprintf('val_mushy OK\n'); catch e, fprintf('val_mushy FAILED: %s\n', e.message); end
try, test_kernel5; fprintf('test_kernel5 OK\n'); catch e, fprintf('test_kernel5 FAILED: %s\n', e.message); end
% energy closure and reproducibility of the production kernel on the passive and knee cases
P = default_params(); R = prepare_run(P);
G = load(fullfile(here,'results','S3_L1_result.mat')); [~, xk] = pick_knee(G.x(G.feas,:), G.raw(G.feas,1:2));
for c = {'passive','knee'}
    if strcmp(c{1},'passive'), u = zeros(4,2); else, u = reshape(xk(1:8),4,2); end
    a = struct('tw',[-P.tpre 0 P.tmax],'u',u);
    o1 = cast_run(R, a); o2 = cast_run(R, a);
    fprintf('%s: closure %.3e, repeat max|dtf| %.3e s, complete %d, method %s, tSolidAll %.3f s\n', c{1}, o1.closure, max(abs(o1.tf(:)-o2.tf(:)),[],'omitnan'), o1.complete, o1.method, o1.tSolidAll);
end
fprintf('==== done %s ====\n', datestr(now)); diary off
