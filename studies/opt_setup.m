function C = opt_setup(P, level)
%OPT_SETUP Context for the S3 optimisation: model, windows, SDAS limit map,
%   weights and passive Niyama reference.
%   Limit map (spec section 9): passive local SDAS scaled by a region factor:
%     fillet : P.opt.limFillet (tighter, default 0.90 -> 10 % finer than passive; S2 shows ~10-13 % is the physical ceiling at d <= 10 mm)
%     thick, thin : P.opt.limBulk (1.00 -> no coarsening beyond passive)
%   Weights: fillet P.opt.wFillet, rest 1.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 2, level = 1; end
if ~isfield(P,'opt')
    P.opt = struct('limFillet',0.90,'limBulk',1.0,'wFillet',3,'NyCrit',0.10,'penalty',1e3,'poreTol',0.10);
end
if ~isfield(P.opt,'poreTol'), P.opt.poreTol = 0.10; end
R = prepare_run(P);
switch level
    case 1, tw = [-P.tpre 0 P.tmax];
    case 2, tw = [-P.tpre 0 15 40 80 P.tmax];
    otherwise, error('level must be 1 or 2');
end
o0 = cast_run(R, struct('tw', tw, 'u', zeros(4, numel(tw)-1)));
reg = R.M.reg;
lim = o0.sdas*P.opt.limBulk;
lim(reg.fillet) = o0.sdas(reg.fillet)*P.opt.limFillet;
w = ones(size(lim)); w(reg.fillet) = P.opt.wFillet;
C.R = R; C.tw = tw; C.nz = R.M.nz; C.nw = numel(tw)-1;
C.lim = lim; C.w = w; C.part = reg.part;
C.NyCrit = P.opt.NyCrit; C.penalty = P.opt.penalty;
gp0 = o0.pore(reg.part); gp0(isnan(gp0)) = 0;
C.poreMean0 = mean(gp0); C.pore99_0 = prctile(gp0, 99);          % reported only (not grid-robust)
% v2 porosity constraint: region-averaged pore fractions over physically
% sized regions (part, fillet, thin, thick) may not exceed the passive values by more than poreTol
C.poreRegs = {'part','fillet','thin','thick'}; C.poreTol = P.opt.poreTol;
C.poreReg0 = cellfun(@(r) mean(o0.pore(reg.(r)),'omitnan'), C.poreRegs);
C.reg = reg;
C.passive = struct('sdas', o0.sdas, 'tf', o0.tf, 'Ny', o0.Ny, 'pore', o0.pore, 'tSolidAll', o0.tSolidAll);
C.P = P;
end
