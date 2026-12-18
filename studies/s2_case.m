function S = s2_case(d2, onset, mode)
%S2_CASE One run of the thermal-lag authority study.
%   d2    : standoff of channel Z2 (behind the fillet) in m; Z1, Z3, Z4 stay at 10 mm, idle
%   onset : actuation start time relative to pour (s); NaN = passive reference
%   mode  : -1 full cooling, +1 full heating of Z2 from onset until the end
%   Returns fillet-region solidification metrics.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src'));
P = default_params();
P.geo.d = [10e-3 d2 10e-3 10e-3];
R = prepare_run(P);
u = zeros(4,2);
if isnan(onset)
    tw = [-P.tpre 0 P.tmax];
else
    tw = [-P.tpre onset P.tmax];
    if onset <= -P.tpre, tw = [-P.tpre -P.tpre+1e-9 P.tmax]; end
    u(2,2) = mode;
end
o = cast_run(R, struct('tw',tw,'u',u));
reg = R.M.reg;
S.d2 = d2; S.onset = onset; S.mode = mode;
S.standoff = R.M.standoff(2);
S.tf_fillet = mean(o.tf(reg.fillet),'omitnan');
S.tf_thick  = mean(o.tf(reg.thick),'omitnan');
S.tf_thin   = mean(o.tf(reg.thin),'omitnan');
S.sdas_fillet = mean(o.sdas(reg.fillet),'omitnan');
S.Ny_min_part = min(o.Ny(reg.part));
gp = o.pore(reg.part); S.pore_mean = mean(gp,'omitnan'); S.pore_p99 = prctile(gp,99);
S.tSolidAll = o.tSolidAll; S.Eact = o.Eact; S.closure = o.closure; S.wall = o.wall;
end
