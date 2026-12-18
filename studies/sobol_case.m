function r = sobol_case(x, act)
%SOBOL_CASE One thermal run of the Sobol design with inputs x (first 8 = thermal).
%   Returns compact per-cell data so SDAS and porosity can be recomputed for any K2.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
P = default_params();
P.hliq = x(1); P.hsol = x(2); P.al.ks = x(3); P.al.kl = x(4); P.al.L = x(5);
P.h13.ks = x(6); P.h13.kl = x(6); P.Tpour = x(7); P.Tmold0 = x(8);
R = prepare_run(P);
o = cast_run(R, act);
reg = R.M.reg;
r.tf_fillet = o.tf(reg.fillet);
r.tf_part = o.tf(reg.part); r.G_part = o.G(reg.part); r.Tdot_part = o.Tdot(reg.part);
r.tSolidAll = o.tSolidAll; r.Eact = o.Eact; r.complete = o.complete;
end
