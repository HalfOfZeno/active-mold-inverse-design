function [sdas, pore, NyStar] = pore_from_fields(tf, G, Tdot, P)
%PORE_FROM_FIELDS SDAS, dimensionless Niyama and predicted pore fraction (%) from
%   local t_f (s), G (K/m) and cooling rate (K/s); same relations as cast_run.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
sdas = P.sdas.K2*tf.^P.sdas.c;
NyStar = G.*(sdas*1e-6).*sqrt(P.ny.dPcr./(P.ny.mu*P.ny.beta*P.ny.dTf*Tdot));
pore = nan(size(NyStar));
a = NyStar <= 1.43;               pore(a) = -2.068*log10(NyStar(a)) + 3.160;
b = NyStar > 1.43 & NyStar <= 18; pore(b) = 4.024*NyStar(b).^(-0.9786);
c = NyStar > 18;                  pore(c) = 7.771*NyStar(c).^(-1.206);
pore = min(pore, P.ny.betaP);
end
