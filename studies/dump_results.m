function dump_results()
%DUMP_RESULTS Write a short text summary of all finished results (used while writing the paper).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); f = fopen(fullfile(rd,'RESULTS_SUMMARY.txt'),'w');
pr = @(varargin) fprintf(f, varargin{:});
% L1 GA
if isfile(fullfile(rd,'S3_L1_result.mat'))
    G = load(fullfile(rd,'S3_L1_result.mat')); r = G.raw(G.feas,:); x = G.x(G.feas,:);
    [r, ix] = sortrows(r, 2); x = x(ix,:);
    pr('== S3 L1 GA: %d front points, %d feasible, wall %.0f s\n', numel(G.feas), nnz(G.feas), G.wall);
    for i = 1:size(r,1), pr('  J1 %.3f  E %.1f kJ  viol %.3f  u = %s\n', r(i,1), r(i,2), r(i,3), mat2str(round(x(i,:),2))); end
    [ik, xk] = pick_knee(x, r(:,1:2)); pr('  knee: J1 %.3f E %.1f u %s\n', r(ik,1), r(ik,2), mat2str(round(xk,2)));
    % knee first-shot fields
    P = default_params(); R = prepare_run(P); C = opt_setup(P, 1);
    o = cast_run(R, struct('tw', C.tw, 'u', reshape(xk,4,[]))); Q = postprocess(o, R); q = Q.region;
    pr('  knee fields: tsol %.1f fillet sdas %.2f thick %.2f thin %.2f UTS fil %.1f El fil %.2f pore part %.4f thin %.4f CSC fil %.3f kWh %.4f\n', ...
        o.tSolidAll, q.fillet.sdas, q.thick.sdas, q.thin.sdas, q.fillet.UTS, q.fillet.El, q.part.pore, q.thin.pore, q.fillet.CSC, Q.kWh);
end
% inverse
d = dir(fullfile(rd,'S3b_inverse*_L2.mat'));
for k = 1:numel(d)
    I = load(fullfile(rd,d(k).name)); s = I.res; q = s.Q.region;
    pr('== %s: reach %.3f rms %.4f E %.1f kJ viol %.4f iters %d | sdas fil %.2f thick %.2f thin %.2f | pore part %.4f thin %.4f | u %s\n', ...
        d(k).name, s.reachable, s.rmsRelErr, s.Eact_kJ, s.viol, s.output.iterations, q.fillet.sdas, q.thick.sdas, q.thin.sdas, ...
        q.part.pore, q.thin.pore, mat2str(round(s.u,2)));
end
% Sobol
fi = fullfile(rd,'S4_sobol_knee_indices.mat');
if ~isfile(fi) && isfile(fullfile(rd,'S4_sobol_knee.mat')), try, sobol_analyse('knee', 500); catch, end, end
if isfile(fi)
    S = load(fi); S = S.S; nm = {'hliq','hsol','ks','kl','L','kH13','Tpour','Tmold0','K2'};
    pr('== Sobol (outputs: %s)\n', strjoin(string(S.outNames), ', '));
    for i = 1:numel(nm), pr('  %-7s S1 %s  ST %s\n', nm{i}, mat2str(round(S.Si(i,:),3)), mat2str(round(S.STi(i,:),3))); end
    pr('  MC mean %s std %s (2N = %d)\n', mat2str(round(S.mean,3)), mat2str(round(S.std,3)), 2*size(S.fA,1));
    for j = 1:3, pr('  %s: P5 %.3f P95 %.3f\n', S.outNames{j}, prctile([S.fA(:,j); S.fB(:,j)],5), prctile([S.fA(:,j); S.fB(:,j)],95)); end
end
% multishot
for nm = {'passive','coolall','knee'}
    fm = fullfile(rd, ['S5_multishot_' nm{1} '.mat']);
    if isfile(fm), M = load(fm); T = M.MS.T; pr('== S5 %s: shots %d, start T %s, sdas fil %s, cycle %s\n', nm{1}, height(T), ...
        mat2str(round(T.TmoldStart_mean',0)), mat2str(round(T.sdas_fillet',1)), mat2str(round(T.tCycle',0))); end
    fr = fullfile(rd, ['S5r_' nm{1} '.mat']);
    if isfile(fr), M = load(fr); T = M.MS.T; pr('== S5r %s: start T %s, tRec %s, kWhRec %s, sdas fil %s, UTS fil %s, cycle %s, kWh %s\n', nm{1}, ...
        mat2str(round(T.TmoldStart_mean',1)), mat2str(T.tRec'), mat2str(round(T.kWhRec',4)), mat2str(round(T.sdas_fillet',2)), ...
        mat2str(round(T.UTS_fillet',1)), mat2str(round(T.tCycle',0)), mat2str(round(T.kWh',4))); end
end
% knuckle
if isfile(fullfile(rd,'K1_knuckle_baselines.mat'))
    K = load(fullfile(rd,'K1_knuckle_baselines.mat')); K = K.K; T2 = load(fullfile(rd,'K2_knuckle_requirements.mat'));
    m = K.M.reg.part;
    for c0 = {'passive','coolall'}
        k = K.(c0{1}); okc = mean(k.sdas(m) <= T2.lamMax(m) | isnan(T2.lamMax(m)));
        pr('== K1 %s: tsol %.1f meet %.3f | fil %.2f tipf %.2f thick %.2f thin %.2f tip %.2f | pore %.4f | kWh %.4f\n', c0{1}, k.tSolidAll, okc, ...
            k.region.fillet.sdas, k.region.tipfillet.sdas, k.region.thick.sdas, k.region.thin.sdas, k.region.tip.sdas, k.poreMean, k.kWh);
    end
    for k = 1:numel(T2.info), pr('  req %-9s lamMax %.2f\n', T2.info(k).region, T2.info(k).lamMax); end
end
fclose(f);
end
