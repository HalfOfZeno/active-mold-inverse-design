function [unfed, isoMap, b] = feeding_check(tE, M)
%FEEDING_CHECK Feeding-path connectivity (isolated-liquid / hot-spot criterion).
%   A cell can be fed while it solidifies only if, at its solidification time tE(i), it is
%   still connected through liquid to the feeder (riser or gate top), i.e. if there is a
%   path from the cell to the feeder along which every cell solidifies no earlier than
%   tE(i). With b(i) the largest achievable minimum tE along any path from the feeder
%   (widest-path / bottleneck value, by iterative relaxation over the 4-neighbour alloy
%   graph), cell i is cut off ("unfed") if b(i) < tE(i). Unfed cells freeze inside
%   isolated liquid pockets, where solidification shrinkage cannot be compensated.
%   unfed : unfed volume fraction of the part (riser/gate excluded)
%   isoMap: logical map of unfed cells
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
al = M.mat == 1; [ny, nx] = size(al);
T = tE; T(~al) = -inf;
% feeder source: riser/gate cells in the top row of the alloy (free, sleeved surface)
src = M.reg.riser & al; rows = find(any(src,2)); src(1:rows(end)-1,:) = false;
b = -inf(ny, nx); b(src) = T(src);
for it = 1:5*(ny + nx)
    nb = -inf(ny, nx);
    nb(:,2:end) = max(nb(:,2:end), b(:,1:end-1)); nb(:,1:end-1) = max(nb(:,1:end-1), b(:,2:end));
    nb(2:end,:) = max(nb(2:end,:), b(1:end-1,:)); nb(1:end-1,:) = max(nb(1:end-1,:), b(2:end,:));
    bn = max(b, min(T, nb)); bn(~al) = -inf;
    if isequal(bn, b), break, end
    b = bn;
end
isoMap = al & M.reg.part & (b < T - 1e-9);
unfed = nnz(isoMap)/nnz(M.reg.part);
end
