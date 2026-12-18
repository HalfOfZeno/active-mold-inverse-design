function out = cast_solve(M, act, opt)
%CAST_SOLVE Explicit finite-volume enthalpy solver for 2D casting + mold.
%
%   Energy balance per cell (unit depth, square cells of side dx):
%       dE_i/dt * dx^2 = sum_faces Q_f + Q_bc,i
%   Interior face heat flow  Q = G (T_j - T_i),
%       G = 1 / ( 1/(2k_i) + 1/(2k_j) + R_c/dx )       [W/(m K) per m depth]
%   where R_c = 1/h_int is the casting-mold contact resistance (0 elsewhere).
%   Boundary face (to a fluid at T_inf with coefficient h):
%       Q = dx (T_inf - T_i) / (1/h + dx/(2 k_i))
%   Heater face: Q = q'' dx.
%   T, f_l, k recovered from E by uniform-table lookup (make_material).
%
%   M   : model struct (see build_model / Stefan validation script)
%   act : actuation struct
%         .tw  window edges [1 x (nw+1)] (s, time measured from pour, may be < 0)
%         .u   [nz x nw] in [-1,1]  (+ heater fraction of qmax, - cooling fraction of hcmax)
%         .qmax, .hcmax, .Tc
%   opt : .t0 start time, .tend max time, .cfl, .probes (linear indices), .nrec,
%         .stopWhenSolid (true), .Tstop margin
%
%   out : fields tL, tE (end of solidification), tf, Ny-related data,
%         energy ledger, probe histories, final T.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

dx = M.dx; [ny,nx] = size(M.mat);
mats = M.mats;            % cell array of material tables
matId = M.mat;            % 0 = void, 1..n material index
act_ = matId > 0;
isAl = matId == M.alloyId;

% time step from stability limit
amax = 0;
for m = 1:numel(mats)
    if any(matId(:)==m)
        sp = mats{m}.spec;
        a = max(sp.ks/(sp.rho*sp.cps), sp.kl/(sp.rho*sp.cpl));
        amax = max(amax, a);
    end
end
dt = opt.cfl*dx^2/(4*amax);
% also respect stiff boundary coefficients:  dt < dx^2 rho cp / (sum G)
% (handled because boundary G <= 2k/dx form is bounded by k)

% state
E = zeros(ny,nx);
for m = 1:numel(mats)
    idx = matId==m;
    E(idx) = mats{m}.EofT(M.T0(idx));
end

% precompute face activity masks
aE = act_(:,1:end-1) & act_(:,2:end);           % east faces
aN = act_(1:end-1,:) & act_(2:end,:);           % north faces (row+1)
% contact faces: alloy-mold pair
cE = aE & xor(isAl(:,1:end-1), isAl(:,2:end));
cN = aN & xor(isAl(1:end-1,:), isAl(2:end,:));
% alloy cell index on each contact face (to read its f_s)
alE = isAl(:,1:end-1);   % true -> alloy is west cell
alN = isAl(1:end-1,:);   % true -> alloy is south cell

nz = size(M.nZ,3);
t  = opt.t0;
nsteps = ceil((opt.tend - opt.t0)/dt);

% recorders (alloy cells)
TL = M.TL; Tny = M.TS + 0.1*(M.TL - M.TS);
tL  = nan(ny,nx); tE = nan(ny,nx); tNyHi = nan(ny,nx); tNyLo = nan(ny,nx);
GNy = nan(ny,nx);
Esol = mats{M.alloyId}.Esol;
dTny = 2;   % K half-window around Niyama temperature for cooling rate

% energy ledger (J per m depth)
Eheat = zeros(nz,1); Ecool = zeros(nz,1); Eamb = 0;
Etot0 = sum(E(act_))*dx^2;

% probes
np = numel(opt.probes);
nrec = opt.nrec; recEvery = max(1, floor(nsteps/nrec));
Ph = nan(np, ceil(nsteps/recEvery)+1); Pt = nan(1, size(Ph,2)); ir = 0;

[T, fl, k] = lookup(E, matId, mats);
Tprev = T;
for s = 1:nsteps
    % actuation state for this time
    iw = find(t >= act.tw(1:end-1) & t < act.tw(2:end), 1);
    if isempty(iw), uz = zeros(nz,1); else, uz = act.u(:,iw); end

    % interior fluxes
    net = zeros(ny,nx);
    kk = k; kk(~act_) = 1;   % avoid division by zero on void (masked anyway)
    % contact resistance from alloy-side solid fraction
    fsC = 1 - fl;
    % east
    RcE = zeros(ny,nx-1);
    if any(cE(:))
        fsw = fsC(:,1:end-1); fse = fsC(:,2:end);
        fsA = fsw.*alE + fse.*(~alE);
        hint = M.hliq*(1-fsA) + M.hsol*fsA;
        RcE(cE) = 1./hint(cE);
    end
    GE = aE ./ (0.5./kk(:,1:end-1) + 0.5./kk(:,2:end) + RcE/dx);
    qE = GE.*(T(:,2:end) - T(:,1:end-1));
    net(:,1:end-1) = net(:,1:end-1) + qE;
    net(:,2:end)   = net(:,2:end)   - qE;
    % north
    RcN = zeros(ny-1,nx);
    if any(cN(:))
        fss = fsC(1:end-1,:); fsn = fsC(2:end,:);
        fsA = fss.*alN + fsn.*(~alN);
        hint = M.hliq*(1-fsA) + M.hsol*fsA;
        RcN(cN) = 1./hint(cN);
    end
    GN = aN ./ (0.5./kk(1:end-1,:) + 0.5./kk(2:end,:) + RcN/dx);
    qN = GN.*(T(2:end,:) - T(1:end-1,:));
    net(1:end-1,:) = net(1:end-1,:) + qN;
    net(2:end,:)   = net(2:end,:)   - qN;

    % ambient boundary faces
    Qamb = M.nExt*dx.*(M.Tamb - T)./(1/M.hExt + dx./(2*kk)) + ...
           M.nTop*dx.*(M.Tamb - T)./(1/M.hTop + dx./(2*kk));
    Qamb(~act_) = 0;
    net = net + Qamb;
    Eamb = Eamb + sum(Qamb(:))*dt;

    % actuator faces
    for z = 1:nz
        nf = M.nZ(:,:,z);
        if uz(z) > 0
            Q = uz(z)*act.qmax*dx*nf;
            Eheat(z) = Eheat(z) + sum(Q(:))*dt;
        elseif uz(z) < 0
            h = -uz(z)*act.hcmax;
            Q = nf*dx.*(act.Tc - T)./(1/h + dx./(2*kk));
            Ecool(z) = Ecool(z) - sum(Q(:))*dt;   % heat removed (positive)
        else
            continue
        end
        net = net + Q;
    end

    % update
    E = E + (dt/dx^2)*net;
    t = t + dt;
    Tprev = T;
    [T, fl, k] = lookup(E, matId, mats);

    % recorders (linear interpolation of crossing time)
    if t > 0
        newL = isAl & isnan(tL) & T < TL;
        if any(newL(:))
            tL(newL) = t - dt*(TL - T(newL))./max(Tprev(newL) - T(newL), eps);
        end
        newH = isAl & isnan(tNyHi) & T < Tny + dTny;
        tNyHi(newH) = t - dt*((Tny+dTny) - T(newH))./max(Tprev(newH)-T(newH),eps);
        newN = isAl & isnan(tNyLo) & T < Tny - dTny;
        if any(newN(:))
            tNyLo(newN) = t - dt*((Tny-dTny) - T(newN))./max(Tprev(newN)-T(newN),eps);
            GNy(newN) = local_grad(T, isAl, newN, dx);
        end
        newE = isAl & isnan(tE) & E <= Esol;
        tE(newE) = t;
    end

    % probes
    if mod(s, recEvery) == 0 && np > 0
        ir = ir + 1; Ph(:,ir) = T(opt.probes); Pt(ir) = t;
    end

    % stop
    if opt.stopWhenSolid && t > 0 && ~any(isnan(tE(isAl)))
        if t >= max(tE(isAl)) + opt.Tstop
            break
        end
    end
end

out.t_end = t; out.dt = dt; out.nsteps = s;
out.T = T; out.fl = fl;
out.tL = tL; out.tE = tE;
out.tf = tE - tL;
out.Tdot_ny = (2*dTny)./(tNyLo - tNyHi);
out.G_ny = GNy;
out.Ny = GNy./sqrt(out.Tdot_ny);          % K^0.5 s^0.5 / m
out.Eheat = Eheat; out.Ecool = Ecool; out.Eamb = Eamb;
out.EnergyClosure = (sum(E(act_))*dx^2 - Etot0 - (Eamb + sum(Eheat) - sum(Ecool)));
out.Etot0 = Etot0;
out.probeT = Ph(:,1:ir); out.probet = Pt(1:ir);
end

%
function [T, fl, k] = lookup(E, matId, mats)
T = zeros(size(E)); fl = zeros(size(E)); k = zeros(size(E));
for m = 1:numel(mats)
    idx = matId == m;
    if ~any(idx(:)), continue, end
    mt = mats{m};
    x = (E(idx) - mt.E0)/mt.dE;  x = x(:);   % column: tables are columns
    i0 = floor(x); i0 = min(max(i0,0), mt.NE-2); f = x - i0;
    f = min(max(f,0),1);
    T(idx)  = mt.Ttab(i0+1).*(1-f)  + mt.Ttab(i0+2).*f;
    fl(idx) = mt.fltab(i0+1).*(1-f) + mt.fltab(i0+2).*f;
    k(idx)  = mt.ktab(i0+1).*(1-f)  + mt.ktab(i0+2).*f;
end
end

function g = local_grad(T, isAl, sel, dx)
% |grad T| at selected alloy cells using central differences where possible.
[ny,nx] = size(T);
[r,c] = find(sel);
g = zeros(numel(r),1);
for n = 1:numel(r)
    i = r(n); j = c(n);
    gx = 0; gy = 0;
    hasW = j>1  && isAl(i,j-1); hasE = j<nx && isAl(i,j+1);
    hasS = i>1  && isAl(i-1,j); hasN = i<ny && isAl(i+1,j);
    if hasW && hasE, gx = (T(i,j+1)-T(i,j-1))/(2*dx);
    elseif hasE,     gx = (T(i,j+1)-T(i,j))/dx;
    elseif hasW,     gx = (T(i,j)-T(i,j-1))/dx; end
    if hasS && hasN, gy = (T(i+1,j)-T(i-1,j))/(2*dx);
    elseif hasN,     gy = (T(i+1,j)-T(i,j))/dx;
    elseif hasS,     gy = (T(i,j)-T(i-1,j))/dx; end
    g(n) = hypot(gx,gy);
end
end
