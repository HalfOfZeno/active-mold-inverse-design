function F = opt_hybrid_objective(x, C)
%OPT_HYBRID_OBJECTIVE S7b fitness: same objectives, limit map and porosity constraint as
%   opt_objective (all referenced to the baseline passive mold), for a hybrid design vector.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
J = opt_hybrid_raw(x, C);
F = [J(1) + C.penalty*J(3), J(2) + C.penalty*J(3)];
end
