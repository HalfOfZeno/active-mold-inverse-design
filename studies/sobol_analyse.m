function S = sobol_analyse(tag, nBoot)
%SOBOL_ANALYSE First-order (Saltelli 2010) and total (Jansen) Sobol indices with
%   bootstrap 95 % intervals, for: fillet mean SDAS, last-cell solidification time,
%   and part-mean predicted pore fraction.
%     S_i  = mean( f_B (f_ABi - f_A) ) / V
%     ST_i = mean( (f_A - f_ABi).^2 ) / (2V),   V = var([f_A; f_B])
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 2, nBoot = 500; end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
L = load(fullfile(here,'..','results', sprintf('S4_sobol_%s.mat',tag))); D = L.D;
P = default_params(); N = D.N; k = D.k;
assert(all(D.done), 'design not complete');
% outputs for each "matrix" row given thermal run r and K2
Y = @(r, K2) [mean(K2*r.tf_fillet.^(1/3),'omitnan'), r.tSolidAll, pore_mean(r, K2, P)];
iA = 1:N; iB = N+(1:N);
fA = zeros(N,3); fB = zeros(N,3); fAB = zeros(N,3,k);
for n = 1:N
    fA(n,:) = Y(D.res{iA(n)}, D.A(n,9));
    fB(n,:) = Y(D.res{iB(n)}, D.B(n,9));
    for i = 1:k-1
        fAB(n,:,i) = Y(D.res{2*N + (i-1)*N + n}, D.A(n,9));
    end
    fAB(n,:,k) = Y(D.res{iA(n)}, D.B(n,9));      % K2 from B, thermal run of A
end
outNames = {'SDAS_fillet_um','t_solid_s','pore_mean_pct'};
S.names = D.names; S.outNames = outNames;
[S.Si, S.STi] = indices(fA, fB, fAB);
Sb = zeros([size(S.Si) nBoot]); STb = Sb;
rng(1);
for b = 1:nBoot
    id = randi(N, N, 1);
    [Sb(:,:,b), STb(:,:,b)] = indices(fA(id,:), fB(id,:), fAB(id,:,:));
end
S.Si_ci = prctile(Sb, [2.5 97.5], 3); S.STi_ci = prctile(STb, [2.5 97.5], 3);
S.mean = mean([fA; fB]); S.std = std([fA; fB]);
S.fA = fA; S.fB = fB;
save(fullfile(here,'..','results', sprintf('S4_sobol_%s_indices.mat',tag)), 'S');
end

function [Si, STi] = indices(fA, fB, fAB)
V = var([fA; fB]);
k = size(fAB,3); Si = zeros(k, size(fA,2)); STi = Si;
for i = 1:k
    Si(i,:)  = mean(fB.*(fAB(:,:,i) - fA)) ./ V;
    STi(i,:) = mean((fA - fAB(:,:,i)).^2) ./ (2*V);
end
end

function gp = pore_mean(r, K2, P)
l2 = K2*r.tf_part.^(1/3);
Ns = r.G_part.*(l2*1e-6).*sqrt(P.ny.dPcr./(P.ny.mu*P.ny.beta*P.ny.dTf*r.Tdot_part));
g = nan(size(Ns));
a = Ns <= 1.43; g(a) = -2.068*log10(Ns(a)) + 3.160;
b = Ns > 1.43 & Ns <= 18; g(b) = 4.024*Ns(b).^(-0.9786);
c = Ns > 18; g(c) = 7.771*Ns(c).^(-1.206);
gp = mean(min(g, P.ny.betaP), 'omitnan');
end
