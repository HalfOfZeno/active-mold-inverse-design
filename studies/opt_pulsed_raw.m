function J = opt_pulsed_raw(x, C)
%OPT_PULSED_RAW Unpenalised [J1 (um), J2 (kJ), viol] of a pulsed (bang-bang) schedule.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
act = pulsed_schedule(x, C.nz, C.P.tpre, C.P.tmax);
o = cast_run(C.R, act);
part = C.part;
ex = max(0, o.sdas(part) - C.lim(part)); ex(isnan(ex)) = 0;
J = [sqrt(sum(C.w(part).*ex.^2)/sum(C.w(part))), o.Eact/1e3, pore_viol(o, C)];
end
