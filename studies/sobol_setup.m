function D = sobol_setup(N, act, tag)
%SOBOL_SETUP Saltelli design for variance-based global sensitivity (F5).
%   k = 9 inputs (uniform): h_liq, h_sol, k_s, k_l, L, k_H13, T_pour, T_mold0, K2.
%   Matrices A, B (N x k) from a scrambled Sobol sequence (2k dimensions);
%   AB_i = A with column i taken from B (Saltelli et al. 2010).
%   K2 only scales SDAS after the thermal solution, so the AB_K2 rows reuse the
%   thermal runs of A (no extra simulations): N*(k+1) = 10N thermal runs.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
P = default_params();
names = {'hliq','hsol','ks','kl','L','kH13','Tpour','Tmold0','K2'};
nom   = [P.hliq, P.hsol, P.al.ks, P.al.kl, P.al.L, P.h13.ks, P.Tpour, P.Tmold0, P.sdas.K2];
lo    = [0.7*nom(1:2), 0.9*nom(3:4), 389e3, 0.9*nom(6), 680, 280,  9.3];
hi    = [1.3*nom(1:2), 1.1*nom(3:4), 425e3, 1.1*nom(6), 720, 320, 13.3];
k = numel(names);
rng(2026); ss = scramble(sobolset(2*k,'Skip',1e3), 'MatousekAffineOwen');
X = net(ss, N);
A = lo + (hi-lo).*X(:,1:k);  B = lo + (hi-lo).*X(:,k+1:end);
% thermal run list: A (N), B (N), AB_i for i = 1..8 (8N)
runs = [A; B];
for i = 1:k-1
    ABi = A; ABi(:,i) = B(:,i); runs = [runs; ABi]; %#ok<AGROW>
end
D.names = names; D.nom = nom; D.lo = lo; D.hi = hi; D.k = k; D.N = N;
D.A = A; D.B = B; D.runs = runs; D.act = act; D.tag = tag;
D.done = false(size(runs,1),1);
D.res = cell(size(runs,1),1);
here2 = fullfile(here,'..','results'); save(fullfile(here2, sprintf('S4_sobol_%s.mat',tag)), 'D');
end
