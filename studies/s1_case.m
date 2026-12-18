function S = s1_case(name)
%S1_CASE Baseline thermal strategies (study S1). Returns full fields for maps.
%   'passive'  : mold preheated to 300 C, no actuation
%   'hotmold'  : mold preheated to 400 C, no actuation
%   'coolall'  : 300 C mold, all four channels at full cooling from pour
%   'coolZ2'   : 300 C mold, only Z2 (behind fillet) at full cooling from pour
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src'));
P = default_params();
u = zeros(4,2);
switch name
    case 'passive'
    case 'hotmold', P.Tmold0 = 400;
    case 'coolall', u(:,2) = -1;
    case 'coolZ2',  u(2,2) = -1;
    otherwise, error('unknown case');
end
R = prepare_run(P);
o = cast_run(R, struct('tw',[-P.tpre 0 P.tmax],'u',u));
reg = R.M.reg;
S.name = name; S.P = P;
S.X = R.M.X; S.Y = R.M.Y; S.mat = R.M.mat;
S.tf = o.tf; S.sdas = o.sdas; S.Ny = o.Ny; S.Tdot = o.Tdot; S.G = o.G;
S.probeT = o.probeT; S.probet = o.probet;
S.tSolidAll = o.tSolidAll; S.Eact = o.Eact; S.closure = o.closure;
fn = fieldnames(reg);
for k = 1:numel(fn)
    S.tf_mean.(fn{k}) = mean(o.tf(reg.(fn{k})),'omitnan');
    S.sdas_mean.(fn{k}) = mean(o.sdas(reg.(fn{k})),'omitnan');
end
S.Ny_min_part = min(o.Ny(reg.part));
S.Ny_p5_part  = prctile(o.Ny(reg.part), 5);
S.NyStar = o.NyStar; S.pore = o.pore;
gp = o.pore(reg.part); S.pore_mean = mean(gp,'omitnan'); S.pore_p99 = prctile(gp,99); S.pore_max = max(gp);
S.Q = postprocess(o, R);                    % properties, CSC, kWh, CO2, cycle time, region means
S.CSC = S.Q.map.CSC; S.tL = o.tL; S.tE = o.tE;
end
