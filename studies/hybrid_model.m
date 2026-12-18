function [R, nAct] = hybrid_model(x, C)
%HYBRID_MODEL Build the run model for a hybrid passive + active design vector
%   x = [u(1:nz*nw), coatFillet, coatThin, coatThick, rIns, d2, th2] (S7b). d2 / th2 (optional):
%   standoff (m) and angular offset (deg) of the fillet channel Z2 (channel placement). The passive levers are
%   the die-coat factors of the fillet, thin and thick regions and the radius of a copper-
%   alloy insert around the fillet (insert absent if rIns < 2 mm). C.P carries the fixed
%   riser configuration.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
nAct = C.nz*C.nw;
P = C.P;
P.coat.fillet = x(nAct+1); P.coat.thin = x(nAct+2); P.coat.thick = x(nAct+3);
rIns = x(nAct+4); P.ins.on = rIns >= 2e-3; P.ins.r = rIns;
if numel(x) >= nAct+6
    d = P.geo.d; if isscalar(d), d = d*ones(1, C.nz); end
    d(2) = x(nAct+5); P.geo.d = d; P.geo.th2 = x(nAct+6);
end
R = prepare_run(P);
end
