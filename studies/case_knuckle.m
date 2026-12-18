function case_knuckle(stage)
%CASE_KNUCKLE Representative-part case study (boss - tapered arm - boss section of an
%   A356 steering-knuckle / control-arm type casting).
%   1) baselines: passive mold, all zones cooling;
%   2) a representative property-requirement set converted to an SDAS-limit map
%      (prop_limits) and solved with the one-sided inverse solver at Level 2.
%   The requirement values are illustrative of a fatigue-critical suspension part,
%   not taken from a specific drawing. Checkpointed; safe to re-run.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stage = 'all'; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results');
P = default_params(); P.geo.part = 'knuckle'; P.tmax = 700;   % thicker boss: allow longer solidification
hyb = strcmp(stage,'hybrid');
if hyb   % S7: copper insert behind the root fillet, conductive fillet coat, insulated arm
    P.ins.on = true; P.ins.r = 12e-3; P.coat = struct('fillet',2,'thin',0.5,'thick',1,'riser',1);
    if isfile(fullfile(rd,'S7_HYB_result.mat'))      % take the levers of the plate hybrid knee
        G = load(fullfile(rd,'S7_HYB_result.mat')); xf = G.x(G.feas,:);
        [~, xk] = pick_knee(xf, G.raw(G.feas,1:2)); nAct = G.C.nz*G.C.nw;
        P.coat.fillet = xk(nAct+1); P.coat.thin = xk(nAct+2); P.coat.thick = xk(nAct+3);
        P.ins.on = xk(nAct+4) >= 2e-3; P.ins.r = max(xk(nAct+4), 2e-3);
    end
end
R = prepare_run(P); M = R.M;
f0 = fullfile(rd,'K1_knuckle_baselines.mat');
if ~isfile(f0)
    a0 = struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2));
    ac = struct('tw',[-P.tpre 0 P.tmax],'u',[zeros(4,1) -ones(4,1)]);
    o0 = cast_run(R, a0); Q0 = postprocess(o0, R);
    oc = cast_run(R, ac); Qc = postprocess(oc, R);
    K.passive = pack(o0, Q0); K.coolall = pack(oc, Qc); K.M = M; K.P = P;
    save(f0, 'K', '-v7.3');
end
% representative requirement set (MPa, %)
%   fatigue-critical root fillet and arm: strength + ductility; bearing boss: strength only
req = struct('region', {'fillet','tipfillet','thin','thick','tip'}, ...
             'UTSmin', {168, 169, 171, 158, 169}, ...
             'Elmin',  {8.5, 8.5, 9.0, NaN, 8.5});
[lamMax, info] = prop_limits(M, P, req);
save(fullfile(rd,'K2_knuckle_requirements.mat'), 'req', 'info', 'lamMax');
if strcmp(stage,'baseline'), return, end
tgt.name = 'knuckle_req'; tgt.lam = lamMax;
tgt.w = zeros(size(M.mat)); tgt.w(M.reg.part) = 1; tgt.w(M.reg.fillet) = 3;
tag = '_K'; if hyb, tag = '_KH'; end
opt = struct('P', P, 'oneSided', true, 'tag', tag, 'maxIter', 20, 'gamma', 1e-3);
if hyb   % hybrid: baseline references (limits, porosity) stay those of the plain H13 mold
    opt.Pref = default_params(); opt.Pref.geo.part = 'knuckle'; opt.Pref.tmax = 700;
end
if ~isfile(fullfile(rd, ['S3b_inverse' tag '_knuckle_req_L2.mat']))
    res = inverse_design(tgt, 2, opt); %#ok<NASGU>
end
end

function S = pack(o, Q)
S.tf = o.tf; S.sdas = o.sdas; S.pore = o.pore; S.Ny = o.Ny; S.tE = o.tE;
S.UTS = Q.map.UTS; S.El = Q.map.El; S.CSC = Q.map.CSC;
S.region = Q.region; S.tSolidAll = o.tSolidAll; S.kWh = Q.kWh; S.CO2 = Q.CO2;
S.tCycle = Q.tCycle; S.poreMean = Q.pore_part_mean; S.poreP99 = Q.pore_part_p99;
S.probeT = o.probeT; S.probet = o.probet;
end
