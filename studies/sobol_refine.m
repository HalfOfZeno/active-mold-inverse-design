function S = sobol_refine(tag)
%SOBOL_REFINE Variance decomposition that treats K2 exactly.
%   K2 enters only after the thermal solution and is independent of the 8 thermal inputs,
%   so (i) the Saltelli/Jansen indices of the 8 thermal inputs are computed for the
%   outputs at nominal K2, and (ii) the K2 share of the total variance is obtained by
%   integrating each of the 2N thermal runs over a 41-point K2 grid (uniform on its range):
%       V = Var_{K2,theta}(Y),  S_K2 = Var_{K2}( E_theta[Y | K2] ) / V,
%       S_theta_total = E_{K2}( Var_theta[Y | K2] ) / V  (thermal inputs together).
%   Outputs: fillet mean SDAS (um), last-cell solidification time (s), part-mean pore (%).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
L = load(fullfile(here,'..','results', sprintf('S4_sobol_%s.mat',tag))); D = L.D;
P = default_params(); N = D.N; k = D.k; K2n = P.sdas.K2;
Y = @(r, K2) [mean(K2*r.tf_fillet.^(1/3),'omitnan'), r.tSolidAll, pore_mean(r, K2, P)];
fA = zeros(N,3); fB = fA; fAB = zeros(N,3,k-1);
for n = 1:N
    fA(n,:) = Y(D.res{n}, K2n); fB(n,:) = Y(D.res{N+n}, K2n);
    for i = 1:k-1, fAB(n,:,i) = Y(D.res{2*N + (i-1)*N + n}, K2n); end
end
V = var([fA; fB]);
S.Si = zeros(k-1,3); S.STi = S.Si;
for i = 1:k-1
    S.Si(i,:)  = mean(fB.*(fAB(:,:,i) - fA))./V;
    S.STi(i,:) = mean((fA - fAB(:,:,i)).^2)./(2*V);
end
rng(1); nb = 500; Sb = zeros(k-1,3,nb); STb = Sb;
for bb = 1:nb
    id = randi(N, N, 1); Vb = var([fA(id,:); fB(id,:)]);
    for i = 1:k-1
        Sb(i,:,bb)  = mean(fB(id,:).*(fAB(id,:,i) - fA(id,:)))./Vb;
        STb(i,:,bb) = mean((fA(id,:) - fAB(id,:,i)).^2)./(2*Vb);
    end
end
S.Si_ci = prctile(Sb,[2.5 97.5],3); S.STi_ci = prctile(STb,[2.5 97.5],3);
% K2 integration
K2g = linspace(D.lo(9), D.hi(9), 41); runs = [D.res(1:N); D.res(N+(1:N))];
Yg = zeros(2*N, numel(K2g), 3);
for n = 1:2*N, for j = 1:numel(K2g), Yg(n,j,:) = Y(runs{n}, K2g(j)); end, end
for q = 1:3
    y = Yg(:,:,q); Vt = var(y(:), 1);
    S.SK2(q) = var(mean(y,1), 1)/Vt;          % first-order K2 share
    S.Stheta(q) = mean(var(y, 1, 1))/Vt;      % total share of the thermal inputs
    S.Vt(q) = Vt; S.mean(q) = mean(y(:)); S.std(q) = sqrt(Vt);
    S.P5(q) = prctile(y(:),5); S.P95(q) = prctile(y(:),95);
end
S.names = D.names(1:k-1); S.outNames = {'SDAS_fillet_um','t_solid_s','pore_mean_pct'};
save(fullfile(here,'..','results', sprintf('S4_sobol_%s_refined.mat',tag)), 'S');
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
