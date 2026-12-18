function F = opt_objective(x, C)
%OPT_OBJECTIVE Two objectives for gamultiobj (study S3).
%   x : actuation vector, reshaped to u = [nz x nw] (zone-major), values in [-1,1]
%   C : context struct from opt_setup (R, tw, limit map, weights, Niyama data)
%   F(1) = J1: weighted RMS of one-sided SDAS exceedance over the limit map (um)
%               + penalty if the porosity-risk constraint is violated
%   F(2) = J2: actuation electrical energy per casting (kJ)
%   Porosity constraint (v2): region-averaged predicted pore fractions (part, fillet,
%   thin, thick) no more than C.poreTol above passive (see pore_viol.m).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
u = reshape(x, C.nz, []);
o = cast_run(C.R, struct('tw', C.tw, 'u', u));
part = C.part;
ex = max(0, o.sdas(part) - C.lim(part));
ex(isnan(ex)) = 0;
J1 = sqrt(sum(C.w(part).*ex.^2)/sum(C.w(part)));
viol = pore_viol(o, C);
% constraint domination by a large static penalty on BOTH objectives: any violation of
% 0.1 % relative costs ~1 um, so infeasible points are dominated by the feasible passive
% point (J1 ~ 1.5 um, J2 = 0); fronts are additionally filtered for feasibility (pick_knee)
F = [J1 + C.penalty*viol, o.Eact/1e3 + C.penalty*viol];
end
