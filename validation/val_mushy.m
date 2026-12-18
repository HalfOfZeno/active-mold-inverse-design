%VAL_MUSHY  Verification V1b: three-region similarity solution with a mushy zone.
%   Semi-infinite alloy melt at Ti, face x = 0 held at Tw < TS from t = 0.
%   Latent heat released linearly in [TS, TL] and k, c constant, so the mushy
%   region obeys a linear diffusion equation with effective capacity
%   c_m = c + L/(TL-TS)  ->  alpha_m = k/(rho c_m).  Similarity solution:
%     solid  (0 < x < XS): T = Tw + A erf(eta_s),          eta_s = x/(2 sqrt(as t))
%     mushy  (XS < x < XL): T = B + C erf(eta_m),           eta_m = x/(2 sqrt(am t))
%     liquid (x > XL):     T = Ti - D erfc(eta_l),          eta_l = x/(2 sqrt(al t))
%   XS = 2 lamS sqrt(as t), XL = 2 lamL sqrt(as t); continuity of T and k dT/dx at
%   both fronts (no latent jump because f_l is continuous) -> 6 equations, 6 unknowns.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src'));
outdir = fullfile(here,'..','results');

k = 150; rho = 2500; c = 1000; L = 425e3; TL = 614; TS = 577; Ti = 700; Tw = 300;
sp = struct('type','linear','rho',rho,'ks',k,'kl',k,'cps',c,'cpl',c,'L',L,'TL',TL,'TS',TS);
a  = k/(rho*c); am = k/(rho*(c + L/(TL-TS)));
% unknowns z = [A B C D lamS lamL]; fronts in eta_s units
F = @(z) [ Tw + z(1)*erf(z(5)) - TS;
           z(2) + z(3)*erf(z(5)*sqrt(a/am)) - TS;
           z(1)*exp(-z(5)^2)/sqrt(a) - z(3)*exp(-z(5)^2*a/am)/sqrt(am);
           z(2) + z(3)*erf(z(6)*sqrt(a/am)) - TL;
           Ti - z(4)*erfc(z(6)) - TL;
           z(3)*exp(-z(6)^2*a/am)/sqrt(am) - z(4)*exp(-z(6)^2)/sqrt(a) ];
z0 = [400 500 200 100 0.4 0.9];
opts = optimoptions('fsolve','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-14);
[z, fv] = fsolve(F, z0, opts);
A=z(1); B=z(2); C=z(3); D=z(4); lamS=z(5); lamL=z(6);
fprintf('Similarity solution: lamS = %.6f, lamL = %.6f, residual %.1e\n', lamS, lamL, norm(fv));
XS = @(t) 2*lamS*sqrt(a*t);  XL = @(t) 2*lamL*sqrt(a*t);
Tan = @(x,t) (x<XS(t)).*(Tw + A*erf(x./(2*sqrt(a*t)))) + ...
             (x>=XS(t) & x<XL(t)).*(B + C*erf(x./(2*sqrt(am*t)))) + ...
             (x>=XL(t)).*(Ti - D*erfc(x./(2*sqrt(a*t))));

mt = make_material(sp, 20001);
tEnd = 60; Lx = 0.5; dxs = [2 1 0.5]*1e-3;
res = struct([]);
for n = 1:numel(dxs)
    dx = dxs(n); nx = round(Lx/dx);
    M = struct('dx',dx,'mat',ones(1,nx),'mats',{{mt}},'alloyId',1,'T0',Ti*ones(1,nx), ...
        'TL',TL,'TS',TS,'hliq',1,'hsol',1,'nExt',zeros(1,nx),'nTop',zeros(1,nx), ...
        'Tamb',25,'hExt',1,'hTop',1);
    M.nZ = zeros(1,nx,1); M.nZ(1,1,1) = 1;
    act = struct('tw',[-1 1e9],'u',-1,'qmax',0,'hcmax',1e10,'Tc',Tw);
    opt = struct('t0',0,'tend',tEnd,'cfl',0.9,'probes',[],'nrec',10,'stopWhenSolid',false,'Tstop',0);
    out = cast_solve(M, act, opt);
    xc = ((1:nx)-0.5)*dx;
    % front times: liquidus crossing (tL) and solidus completion (tE) at cell centres
    okL = ~isnan(out.tL) & out.tL > 2; okS = ~isnan(out.tE) & out.tE > 2;
    eL = abs(xc(okL) - XL(out.tL(okL)))./XL(out.tL(okL));
    eS = abs(xc(okS) - XS(out.tE(okS)))./XS(out.tE(okS));
    Tex = Tan(xc, out.t_end); win = xc < 1.5*XL(out.t_end);
    res(n).dx = dx; res(n).eL = mean(eL); res(n).eS = mean(eS);
    res(n).Trms = sqrt(mean((out.T(win) - Tex(win)).^2));
    res(n).closure = out.EnergyClosure/abs(out.Etot0);
    res(n).xc = xc; res(n).T = out.T; res(n).Tex = Tex;
    fprintf('dx=%.1f mm | liquidus-front err %.3f%% | solidus-front err %.3f%% | T rms %.3f K | closure %.1e\n', ...
        dx*1e3, 100*res(n).eL, 100*res(n).eS, res(n).Trms, res(n).closure);
end
fprintf('Observed order (T rms): %.2f, %.2f\n', log2(res(1).Trms/res(2).Trms), log2(res(2).Trms/res(3).Trms));

f = figure('Visible','off','Position',[100 100 520 380]); hold on; box on;
plot(1e3*res(end).xc, res(end).Tex, 'k-', 'LineWidth', 1.6);
mk = {'o','s','^'};
for n = 1:numel(res)
    id = 1:max(1,round(2e-3/res(n).dx)):numel(res(n).xc);
    plot(1e3*res(n).xc(id), res(n).T(id), mk{n}, 'MarkerSize', 4);
end
yline(TL,':','T_L'); yline(TS,':','T_S');
xlim([0 1e3*1.5*XL(tEnd)]); xlabel('x (mm)'); ylabel('T (°C)');
legend(['Similarity solution', compose('FV, \\Deltax = %.1f mm', [res.dx]*1e3)], 'Location','southeast');
title(sprintf('V1b mushy-zone verification, t = %g s', tEnd));
exportgraphics(f, fullfile(outdir,'V1b_mushy.png'), 'Resolution', 200);
save(fullfile(outdir,'V1b_mushy.mat'), 'res', 'lamS', 'lamL');
