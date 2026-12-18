function v = pore_viol(o, C)
%PORE_VIOL Relative violation of the v2 porosity constraint (0 if feasible).
%   v = sum_r max(0, gbar_r/gbar_r0 - (1 + tol)) over the regions C.poreRegs, where gbar
%   is the region-averaged predicted pore fraction. Region averages over physically sized
%   regions are used instead of cell-wise percentiles, which are not grid-convergent.
%   An incompletely solidified casting adds 1.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
v = 0;
for k = 1:numel(C.poreRegs)
    g = mean(o.pore(C.reg.(C.poreRegs{k})), 'omitnan');
    if isnan(g), g = inf; end
    v = v + max(0, g/C.poreReg0(k) - (1 + C.poreTol));
end
if ~o.complete, v = v + 1; end
end
