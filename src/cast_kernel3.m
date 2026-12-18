function [E, T, tL, tE, tNyHi, tNyLo, GNy, Eheat, Ecool, Eamb, Ph, Pt, nrec, tEnd, sdone, tF60, tF10, tF01] = ...
    cast_kernel3(E, nA, tabT, tabFl, tabK, par, ...
                 fMMa, fMMb, fMMG, fAAa, fAAb, fAMa, fAMb, ...
                 btA, btN, beM, beG, bzC, bzZ, bzN, nbr, tw, u, probes, hOpen) %#codegen
%CAST_KERNEL3 = cast_kernel2 + liquid-fraction crossing recorders (f_l = 0.6, 0.1, 0.01)
%   for the Clyne-Davies hot-tearing index. Physics identical to cast_kernel2 when hOpen = 0.
%   hOpen > 0 (multi-shot only): while the die is open (t < 0) the cavity-side mold faces
%   lose heat to ambient, Q = dx (Tamb - T)/(1/hOpen + dx/(2k)), instead of being adiabatic.
%CAST_KERNEL2 Face-list version of the explicit FV enthalpy solver (same physics
%   as cast_kernel / cast_solve). Active cells are stored as one vector:
%   1..nA = A356 cells, nA+1..Na = H13 cells.
%   Speed-ups (exact, not approximations):
%     * mold-mold face conductances are constant (k_H13 const) -> precomputed
%     * mold ambient-face conductances constant -> precomputed
%     * mold T(E) is linear -> no table lookup
%     * only alloy-involving faces recompute G from k(T) each step
%   Faces:  q = G (T_b - T_a),  net_a += q, net_b -= q
%     AA : G = 1/(r_a + r_b),            r = 1/(2k)
%     AM : G = 1/(r_a + r_m + R_c/dx),   R_c = 1/(hliq(1-f_s) + hsol f_s)
%   nbr  : [nA x 4] alloy neighbour indices (W E S N), 0 if not alloy (Niyama gradient)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

Na = numel(E);
nz = size(u,1); nw = size(u,2); np = numel(probes);
dx = par.dx; dt = par.dt; c = dt/dx^2; NE = par.NE;
E0a = par.E0a; dEa = par.dEa;
rm = 0.5/par.km; Tlom = par.Tlom; rhocm = par.rhocm;

T = zeros(Na,1); r = zeros(nA,1); fl = zeros(nA,1); net = zeros(Na,1); Told = zeros(nA,1);
tL = nan(nA,1); tE = nan(nA,1); tNyHi = nan(nA,1); tNyLo = nan(nA,1); GNy = nan(nA,1);
Eheat = zeros(nz,1); Ecool = zeros(nz,1); Eamb = 0;
nrecMax = floor(par.nsteps/par.recEvery) + 1;
Ph = nan(np, nrecMax); Pt = nan(1, nrecMax); nrec = 0;
done = false(nA,1); nSolid = 0; tLast = -inf;
tF60 = nan(nA,1); tF10 = nan(nA,1); tF01 = nan(nA,1); flOld = ones(nA,1);

t = par.t0;
[T, fl, r] = lookup_alloy(E, nA, tabT, tabFl, tabK, E0a, dEa, NE, T, fl, r); T = mold_T(E, nA, Na, Tlom, rhocm, T);
sdone = 0;
nMM = numel(fMMa); nAA = numel(fAAa); nAM = numel(fAMa);
nbt = numel(btA); nbe = numel(beM); nbz = numel(bzC);
Gz = zeros(nz,1); qz = zeros(nz,1);

for s = 1:par.nsteps
    alloyOn = t >= 0;
    iw = 0;
    for w = 1:nw
        if t >= tw(w) && t < tw(w+1), iw = w; end
    end
    for n = 1:Na, net(n) = 0; end

    % mold-mold faces (constant G)
    for f = 1:nMM
        a = fMMa(f); b = fMMb(f);
        q = fMMG(f)*(T(b) - T(a));
        net(a) = net(a) + q; net(b) = net(b) - q;
    end
    if alloyOn
        % alloy-alloy faces
        for f = 1:nAA
            a = fAAa(f); b = fAAb(f);
            q = (T(b) - T(a))/(r(a) + r(b));
            net(a) = net(a) + q; net(b) = net(b) - q;
        end
        % alloy-mold contact faces
        for f = 1:nAM
            a = fAMa(f); b = fAMb(f);
            fs = 1 - fl(a);
            Rc = 1/(par.hliq*(1-fs) + par.hsol*fs);
            q = (T(b) - T(a))/(r(a) + rm + Rc/dx);
            net(a) = net(a) + q; net(b) = net(b) - q;
        end
        % alloy free/sleeve faces
        for f = 1:nbt
            a = btA(f);
            Q = btN(f)*dx*(par.Tamb - T(a))/(1/par.hTop + dx*r(a));
            net(a) = net(a) + Q; Eamb = Eamb + Q*dt;
        end
    end
    % open-die cavity faces (multi-shot dwell); inactive when hOpen = 0
    if ~alloyOn && hOpen > 0
        for f = 1:nAM
            b = fAMb(f);
            Q = dx*(par.Tamb - T(b))/(1/hOpen + dx*rm);
            net(b) = net(b) + Q; Eamb = Eamb + Q*dt;
        end
    end
    % mold ambient faces (constant G)
    for f = 1:nbe
        a = beM(f);
        Q = beG(f)*(par.Tamb - T(a));
        net(a) = net(a) + Q; Eamb = Eamb + Q*dt;
    end
    % actuator channel faces
    if iw > 0
        for z = 1:nz
            uz = u(z,iw);
            if uz > 0
                qz(z) = uz*par.qmax*dx; Gz(z) = 0;
            elseif uz < 0
                qz(z) = 0; Gz(z) = dx/(1/(-uz*par.hcmax) + dx*rm);
            else
                qz(z) = 0; Gz(z) = 0;
            end
        end
        for f = 1:nbz
            a = bzC(f); z = bzZ(f);
            if qz(z) > 0
                Q = bzN(f)*qz(z);
                net(a) = net(a) + Q; Eheat(z) = Eheat(z) + Q*dt;
            elseif Gz(z) > 0
                Q = bzN(f)*Gz(z)*(par.Tc - T(a));
                net(a) = net(a) + Q; Ecool(z) = Ecool(z) - Q*dt;
            end
        end
    end

    % update
    if alloyOn
        for n = 1:nA, E(n) = E(n) + c*net(n); end
    end
    for n = nA+1:Na, E(n) = E(n) + c*net(n); end
    t = t + dt;
    for n = 1:nA, Told(n) = T(n); flOld(n) = fl(n); end
    [T, fl, r] = lookup_alloy(E, nA, tabT, tabFl, tabK, E0a, dEa, NE, T, fl, r); T = mold_T(E, nA, Na, Tlom, rhocm, T);

    % recorders
    if t > 0
        for n = 1:nA
            if done(n), continue, end
            Tn = T(n); dTs = max(Told(n) - Tn, eps);
            if isnan(tL(n)) && Tn < par.TL
                tL(n) = t - dt*(par.TL - Tn)/dTs;
            end
            if isnan(tNyHi(n)) && Tn < par.Tny + par.dTny
                tNyHi(n) = t - dt*((par.Tny + par.dTny) - Tn)/dTs;
            end
            if isnan(tNyLo(n)) && Tn < par.Tny - par.dTny
                tNyLo(n) = t - dt*((par.Tny - par.dTny) - Tn)/dTs;
                GNy(n) = grad_at(T, nbr, n, dx);
            end
            fn = fl(n); dfl = max(flOld(n) - fn, eps);
            if isnan(tF60(n)) && fn < 0.6,  tF60(n) = t - dt*(0.6  - fn)/dfl; end
            if isnan(tF10(n)) && fn < 0.1,  tF10(n) = t - dt*(0.1  - fn)/dfl; end
            if isnan(tF01(n)) && fn < 0.01, tF01(n) = t - dt*(0.01 - fn)/dfl; end
            if E(n) <= par.Esol
                tE(n) = t; done(n) = true; nSolid = nSolid + 1; tLast = t;
            end
        end
    end
    if mod(s, par.recEvery) == 0 && nrec < nrecMax
        nrec = nrec + 1;
        for p = 1:np, Ph(p,nrec) = T(probes(p)); end
        Pt(nrec) = t;
    end
    sdone = s;
    if par.stopFlag > 0 && nSolid == nA && t >= tLast + par.Tstop
        break
    end
end
tEnd = t;

end

%
function [T, fl, r] = lookup_alloy(E, nA, tabT, tabFl, tabK, E0a, dEa, NE, T, fl, r)
for m = 1:nA
    x = (E(m) - E0a)/dEa;
    i0 = floor(x);
    if i0 < 0, i0 = 0; end
    if i0 > NE-2, i0 = NE-2; end
    ff = x - i0;
    if ff < 0, ff = 0; end
    if ff > 1, ff = 1; end
    T(m)  = tabT(i0+1)*(1-ff)  + tabT(i0+2)*ff;
    fl(m) = tabFl(i0+1)*(1-ff) + tabFl(i0+2)*ff;
    r(m)  = 0.5/(tabK(i0+1)*(1-ff) + tabK(i0+2)*ff);
end
end

function T = mold_T(E, nA, Na, Tlom, rhocm, T)
for m = nA+1:Na
    T(m) = Tlom + E(m)/rhocm;
end
end

function g = grad_at(T, nbr, m, dx)
gx = 0; gy = 0;
iW = nbr(m,1); iE = nbr(m,2); iS = nbr(m,3); iN = nbr(m,4);
if iW > 0 && iE > 0, gx = (T(iE) - T(iW))/(2*dx);
elseif iE > 0,       gx = (T(iE) - T(m))/dx;
elseif iW > 0,       gx = (T(m) - T(iW))/dx; end
if iS > 0 && iN > 0, gy = (T(iN) - T(iS))/(2*dx);
elseif iN > 0,       gy = (T(iN) - T(m))/dx;
elseif iS > 0,       gy = (T(m) - T(iS))/dx; end
g = sqrt(gx*gx + gy*gy);
end
