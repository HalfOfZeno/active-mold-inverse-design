function T = inverse_targets(C)
%INVERSE_TARGETS Prescribed SDAS maps for the inverse solver study (S3b),
%   defined relative to the passive-mold SDAS field so that they are meaningful
%   for any SDAS constant K2.
%   T1 'fillet'  : fillet 10 % finer than passive; elsewhere keep passive SDAS
%                  (spatially selective refinement)
%   T2 'uniform' : whole part 7 % finer than passive (global refinement)
%   T3 'graded'  : fillet 10 % finer, thin section as passive, thick section
%                  5 % coarser than passive (exercises heating)
%   T4 'homogeneous' : one SDAS value over the whole part (midpoint of the passive
%                  thin- and thick-section means), i.e. homogeneous properties across thick and thin
%                  sections; requires heating the thin section and cooling the thick one
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
reg = C.R.M.reg; lam0 = C.passive.sdas;
mk = @(f, t, th) apply(lam0, reg, f, t, th);
T(1) = struct('name','fillet',  'lam', mk(0.90, 1.00, 1.00), 'w', wts(reg));
T(2) = struct('name','uniform', 'lam', mk(0.93, 0.93, 0.93), 'w', wts(reg));
T(3) = struct('name','graded',  'lam', mk(0.90, 1.00, 1.05), 'w', wts(reg));
lamU = nan(size(lam0)); med = 0.5*(mean(lam0(reg.thin),'omitnan') + mean(lam0(reg.thick),'omitnan')); lamU(reg.part) = med;
w4 = zeros(size(reg.part)); w4(reg.part) = 1;                 % equal weights: homogeneity everywhere
T(4) = struct('name','homogeneous', 'lam', lamU, 'w', w4);
end

function lam = apply(lam0, reg, fFil, fThin, fThick)
lam = nan(size(lam0));
lam(reg.thick)  = fThick*lam0(reg.thick);
lam(reg.thin)   = fThin*lam0(reg.thin);
lam(reg.fillet) = fFil*lam0(reg.fillet);
end

function w = wts(reg)
w = zeros(size(reg.part)); w(reg.part) = 1; w(reg.fillet) = 3;
end
