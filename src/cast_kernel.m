function [E, T, tL, tE, tNyHi, tNyLo, GNy, Eheat, Ecool, Eamb, Ph, Pt, nrec, tEnd, sdone] = ...
    cast_kernel(E, mat, nExt, nTop, nZ, tabT, tabFl, tabK, tabE0, tabdE, par, tw, u, probes) %#codegen
%CAST_KERNEL Time loop of the explicit FV enthalpy solver, written as scalar
%   loops so MATLAB Coder can compile it to C (MEX). Same physics as
%   cast_solve.m (reference implementation):
%     interior face  G = 1/(1/(2k_i) + 1/(2k_j) + R_c/dx),  Q = G (T_j - T_i)
%     R_c = 1/h_int, h_int = hliq (1-f_s) + hsol f_s  on alloy-mold faces
%     convective face Q = dx (T_inf - T)/(1/h + dx/(2k)) ; heater face Q = q'' dx
%     E <- E + dt/dx^2 * sum(Q)
%   Pour model: for t < 0 the alloy cells are inactive (empty cavity, mold
%   faces adiabatic) so the actuators can pre-condition the mold.
%
%   par fields: dx dt t0 nsteps hliq hsol Tamb hExt hTop qmax hcmax Tc
%               TL Tny dTny Esol stopFlag Tstop recEvery alloyId NE
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

[ny, nx] = size(E);
nz = size(nZ,3);
nw = size(u,2);
np = numel(probes);
dx = par.dx; dt = par.dt; c = dt/dx^2;
aId = par.alloyId; NE = par.NE;

T  = zeros(ny,nx); fl = zeros(ny,nx); k = ones(ny,nx);
net = zeros(ny,nx);
tL = nan(ny,nx); tE = nan(ny,nx); tNyHi = nan(ny,nx); tNyLo = nan(ny,nx); GNy = nan(ny,nx);
Eheat = zeros(nz,1); Ecool = zeros(nz,1); Eamb = 0;
nrecMax = floor(par.nsteps/par.recEvery) + 1;
Ph = nan(np, nrecMax); Pt = nan(1, nrecMax); nrec = 0;

nAl = 0;
for j = 1:nx, for i = 1:ny, if mat(i,j) == aId, nAl = nAl + 1; end, end, end
nSolid = 0; tLast = -inf;

t = par.t0;
[T, fl, k] = lookup_all(E, mat, tabT, tabFl, tabK, tabE0, tabdE, NE, T, fl, k);
sdone = 0;
for s = 1:par.nsteps
    alloyOn = t >= 0;
    % actuation window
    iw = 0;
    for w = 1:nw
        if t >= tw(w) && t < tw(w+1), iw = w; end
    end

    for j = 1:nx, for i = 1:ny, net(i,j) = 0; end, end

    % east faces
    for j = 1:nx-1
        for i = 1:ny
            a = mat(i,j); b = mat(i,j+1);
            if a == 0 || b == 0, continue, end
            isA = a == aId; isB = b == aId;
            if ~alloyOn && (isA || isB), continue, end
            Rc = 0;
            if isA ~= isB
                if isA, fs = 1 - fl(i,j); else, fs = 1 - fl(i,j+1); end
                Rc = 1/(par.hliq*(1-fs) + par.hsol*fs);
            end
            G = 1/(0.5/k(i,j) + 0.5/k(i,j+1) + Rc/dx);
            q = G*(T(i,j+1) - T(i,j));
            net(i,j) = net(i,j) + q; net(i,j+1) = net(i,j+1) - q;
        end
    end
    % north faces
    for j = 1:nx
        for i = 1:ny-1
            a = mat(i,j); b = mat(i+1,j);
            if a == 0 || b == 0, continue, end
            isA = a == aId; isB = b == aId;
            if ~alloyOn && (isA || isB), continue, end
            Rc = 0;
            if isA ~= isB
                if isA, fs = 1 - fl(i,j); else, fs = 1 - fl(i+1,j); end
                Rc = 1/(par.hliq*(1-fs) + par.hsol*fs);
            end
            G = 1/(0.5/k(i,j) + 0.5/k(i+1,j) + Rc/dx);
            q = G*(T(i+1,j) - T(i,j));
            net(i,j) = net(i,j) + q; net(i+1,j) = net(i+1,j) - q;
        end
    end
    % boundary faces
    for j = 1:nx
        for i = 1:ny
            m = mat(i,j);
            if m == 0, continue, end
            if m == aId && ~alloyOn, continue, end
            if nExt(i,j) > 0
                Q = nExt(i,j)*dx*(par.Tamb - T(i,j))/(1/par.hExt + dx/(2*k(i,j)));
                net(i,j) = net(i,j) + Q; Eamb = Eamb + Q*dt;
            end
            if nTop(i,j) > 0
                Q = nTop(i,j)*dx*(par.Tamb - T(i,j))/(1/par.hTop + dx/(2*k(i,j)));
                net(i,j) = net(i,j) + Q; Eamb = Eamb + Q*dt;
            end
            if iw > 0
                for z = 1:nz
                    nf = nZ(i,j,z);
                    if nf == 0, continue, end
                    uz = u(z,iw);
                    if uz > 0
                        Q = uz*par.qmax*dx*nf;
                        net(i,j) = net(i,j) + Q; Eheat(z) = Eheat(z) + Q*dt;
                    elseif uz < 0
                        h = -uz*par.hcmax;
                        Q = nf*dx*(par.Tc - T(i,j))/(1/h + dx/(2*k(i,j)));
                        net(i,j) = net(i,j) + Q; Ecool(z) = Ecool(z) - Q*dt;
                    end
                end
            end
        end
    end

    % update
    for j = 1:nx
        for i = 1:ny
            m = mat(i,j);
            if m == 0, continue, end
            if m == aId && ~alloyOn, continue, end
            E(i,j) = E(i,j) + c*net(i,j);
        end
    end
    t = t + dt;
    % keep previous T for crossing interpolation
    Tp = T;
    [T, fl, k] = lookup_all(E, mat, tabT, tabFl, tabK, tabE0, tabdE, NE, T, fl, k);

    % recorders
    if t > 0
        for j = 1:nx
            for i = 1:ny
                if mat(i,j) ~= aId, continue, end
                Tn = T(i,j); To = Tp(i,j); dTs = max(To - Tn, eps);
                if isnan(tL(i,j)) && Tn < par.TL
                    tL(i,j) = t - dt*(par.TL - Tn)/dTs;
                end
                if isnan(tNyHi(i,j)) && Tn < par.Tny + par.dTny
                    tNyHi(i,j) = t - dt*((par.Tny + par.dTny) - Tn)/dTs;
                end
                if isnan(tNyLo(i,j)) && Tn < par.Tny - par.dTny
                    tNyLo(i,j) = t - dt*((par.Tny - par.dTny) - Tn)/dTs;
                    GNy(i,j) = grad_at(T, mat, aId, i, j, dx);
                end
                if isnan(tE(i,j)) && E(i,j) <= par.Esol
                    tE(i,j) = t; nSolid = nSolid + 1; tLast = t;
                end
            end
        end
    end

    % probes
    if mod(s, par.recEvery) == 0 && nrec < nrecMax
        nrec = nrec + 1;
        for p = 1:np, Ph(p,nrec) = T(probes(p)); end
        Pt(nrec) = t;
    end
    sdone = s;
    if par.stopFlag > 0 && nSolid == nAl && t >= tLast + par.Tstop
        break
    end
end
tEnd = t;

end

%
function [T, fl, k] = lookup_all(E, mat, tabT, tabFl, tabK, tabE0, tabdE, NE, T, fl, k)
[ny, nx] = size(E);
for jj = 1:nx
    for ii = 1:ny
        mm = mat(ii,jj);
        if mm == 0, continue, end
        x = (E(ii,jj) - tabE0(mm))/tabdE(mm);
        i0 = floor(x);
        if i0 < 0, i0 = 0; end
        if i0 > NE-2, i0 = NE-2; end
        f = x - i0;
        if f < 0, f = 0; end
        if f > 1, f = 1; end
        T(ii,jj)  = tabT(i0+1,mm)*(1-f)  + tabT(i0+2,mm)*f;
        fl(ii,jj) = tabFl(i0+1,mm)*(1-f) + tabFl(i0+2,mm)*f;
        k(ii,jj)  = tabK(i0+1,mm)*(1-f)  + tabK(i0+2,mm)*f;
    end
end
end

function g = grad_at(T, mat, aId, ii, jj, dx)
[ny, nx] = size(T);
gx = 0; gy = 0;
hW = jj > 1  && mat(ii,jj-1) == aId; hE = jj < nx && mat(ii,jj+1) == aId;
hS = ii > 1  && mat(ii-1,jj) == aId; hN = ii < ny && mat(ii+1,jj) == aId;
if hW && hE, gx = (T(ii,jj+1) - T(ii,jj-1))/(2*dx);
elseif hE,   gx = (T(ii,jj+1) - T(ii,jj))/dx;
elseif hW,   gx = (T(ii,jj) - T(ii,jj-1))/dx; end
if hS && hN, gy = (T(ii+1,jj) - T(ii-1,jj))/(2*dx);
elseif hN,   gy = (T(ii+1,jj) - T(ii,jj))/dx;
elseif hS,   gy = (T(ii,jj) - T(ii-1,jj))/dx; end
g = sqrt(gx*gx + gy*gy);
end
