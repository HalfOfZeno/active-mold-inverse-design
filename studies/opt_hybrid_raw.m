function J = opt_hybrid_raw(x, C)
%OPT_HYBRID_RAW Unpenalised [J1 (um), J2 (kJ), viol] of a hybrid design vector.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
[R, nAct] = hybrid_model(x, C);
u = reshape(x(1:nAct), C.nz, []);
% geometric admissibility: the relocated Z2 bore must not cut the cavity and must keep a
% >= 3 mm steel wall (pressure / thermal fatigue); otherwise the design is infeasible
if nnz(R.M.reg.part) ~= nnz(C.part) || R.M.standoff(2) < 3e-3
    J = [10, 0, 1 + max(0, 3e-3 - R.M.standoff(2))*1e3]; return
end
o = cast_run(R, struct('tw', C.tw, 'u', u));
part = C.part & R.M.reg.part;
ex = max(0, o.sdas(part) - C.lim(part)); ex(isnan(ex)) = 0;
J = [sqrt(sum(C.w(part).*ex.^2)/sum(C.w(part))), o.Eact/1e3, pore_viol(o, C)];
end
