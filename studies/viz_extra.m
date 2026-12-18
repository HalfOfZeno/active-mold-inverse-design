%VIZ_EXTRA Solidification-order and feeding maps for the final presentation (passive, L1 knee,
%   hybrid design meeting every limit, best riserless design). Saves results/VIZ_order.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = 'C:\Users\yoges\Documents\MECE670_ActiveMold';
addpath(fullfile(here,'src'), fullfile(here,'studies')); cd(fullfile(here,'studies')); rd = fullfile(here,'results');
P = default_params(); C = opt_setup(P, 1);
G = load(fullfile(rd,'S3_L1_result.mat')); [~, xk] = pick_knee(G.x(G.feas,:), G.raw(G.feas,1:2));
H = load(fullfile(rd,'S7_HYB_points.mat')); xh = H.pts(2).x; HC = load(fullfile(rd,'S7_HYB_result.mat'),'C'); H.C = HC.C;
RL = load(fullfile(rd,'S7_RL_result.mat')); [~, ib] = min(RL.raw(:,3)); xr = RL.x(ib,:);
cases = {'passive','knee','hybrid','riserless'}; V = struct();
for k = 1:4
    switch cases{k}
        case 'passive', R = C.R; act = struct('tw', C.tw, 'u', zeros(4,2));
        case 'knee',    R = C.R; act = struct('tw', C.tw, 'u', reshape(xk(1:8),4,2));
        case 'hybrid',  [R, nA] = hybrid_model(xh, H.C); act = struct('tw', H.C.tw, 'u', reshape(xh(1:nA), H.C.nz, H.C.nw));
        case 'riserless', [R, nA] = hybrid_model(xr, RL.C); act = struct('tw', RL.C.tw, 'u', reshape(xr(1:nA), RL.C.nz, RL.C.nw));
    end
    o = cast_run(R, act); [unfed, iso] = feeding_check(o.tE, R.M);
    V.(cases{k}) = struct('tE', o.tE, 'tL', o.tL, 'sdas', o.sdas, 'mat', R.M.mat, 'X', R.M.X, 'Y', R.M.Y, 'part', R.M.reg.part, 'riser', R.M.reg.riser, 'unfed', unfed, 'iso', iso, 'tSolidAll', o.tSolidAll);
    fprintf('%s: tSolidAll %.1f s, unfed %.4f\n', cases{k}, o.tSolidAll, unfed);
end
save(fullfile(rd,'VIZ_order.mat'), '-struct', 'V', '-v7');
