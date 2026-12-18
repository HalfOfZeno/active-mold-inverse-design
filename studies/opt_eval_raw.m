function J = opt_eval_raw(x, C)
%OPT_EVAL_RAW Unpenalised objectives and constraint violation of one schedule:
%   J = [J1 (um), J2 (kJ), viol (0 = feasible)]. Used to filter GA fronts.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
u = reshape(x, C.nz, []);
o = cast_run(C.R, struct('tw', C.tw, 'u', u));
part = C.part;
ex = max(0, o.sdas(part) - C.lim(part)); ex(isnan(ex)) = 0;
J = [sqrt(sum(C.w(part).*ex.^2)/sum(C.w(part))), o.Eact/1e3, pore_viol(o, C)];
end
