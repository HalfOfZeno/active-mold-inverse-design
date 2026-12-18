%VAL_STEFAN  Verification V1/V3: two-phase Neumann solution, pure aluminium.
%   Semi-infinite melt at Ti, face x=0 held at Tw < Tm from t=0.
%   Analytic (Neumann):  X(t) = 2*lam*sqrt(as*t), lam from
%     exp(-lam^2)/erf(lam) - (kl/ks)*sqrt(as/al)*(Ti-Tm)/(Tm-Tw) * exp(-lam^2*as/al)/erfc(lam*sqrt(as/al))
%       = lam*sqrt(pi)*L/(cps*(Tm-Tw))
%     Ts = Tw + (Tm-Tw)*erf(x/(2 sqrt(as t)))/erf(lam)
%     Tl = Ti - (Ti-Tm)*erfc(x/(2 sqrt(al t)))/erfc(lam*sqrt(as/al))
%   Checks: front position error, temperature profile error, energy closure,
%   and grid convergence (dx = 2, 1, 0.5 mm).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','src'));

sp = struct('type','pure','rho',2500,'ks',210,'kl',91,'cps',900,'cpl',1080, ...
            'L',397e3,'Tm',660.5);
Ti = 700; Tw = 300; tEnd = 60; Lx = 0.5;
as = sp.ks/(sp.rho*sp.cps); al = sp.kl/(sp.rho*sp.cpl);
St = sp.cps*(sp.Tm-Tw)/sp.L;
F = @(lam) exp(-lam.^2)./erf(lam) - (sp.kl/sp.ks)*sqrt(as/al)*(Ti-sp.Tm)/(sp.Tm-Tw) ...
        .*exp(-lam.^2*as/al)./erfc(lam*sqrt(as/al)) - lam*sqrt(pi)/St;
lam = fzero(F, [1e-3 2]);
Xa  = @(t) 2*lam*sqrt(as*t);
Tan = @(x,t) (x <  Xa(t)).*(Tw + (sp.Tm-Tw)*erf(x./(2*sqrt(as*t)))/erf(lam)) + ...
             (x >= Xa(t)).*(Ti - (Ti-sp.Tm)*erfc(x./(2*sqrt(al*t)))/erfc(lam*sqrt(as/al)));
fprintf('Neumann lambda = %.5f, St = %.3f, X(%g s) = %.2f mm\n', lam, St, tEnd, 1e3*Xa(tEnd));

mt = make_material(sp);
dxs = [2 1 0.5]*1e-3;
res = struct([]);
for n = 1:numel(dxs)
    dx = dxs(n); nx = round(Lx/dx);
    M = struct();
    M.dx = dx; M.mat = ones(1,nx); M.mats = {mt}; M.alloyId = 1;
    M.T0 = Ti*ones(1,nx);
    M.TL = sp.Tm; M.TS = sp.Tm - 1;   % Niyama window unused here
    M.hliq = 1; M.hsol = 1;            % no contact faces in this test
    M.nExt = zeros(1,nx); M.nTop = zeros(1,nx); M.Tamb = 25; M.hExt = 1; M.hTop = 1;
    M.nZ = zeros(1,nx,1); M.nZ(1,1,1) = 1;   % west face of cell 1 = Dirichlet via huge h
    act = struct('tw',[-1 1e9],'u',-1,'qmax',0,'hcmax',1e10,'Tc',Tw);
    opt = struct('t0',0,'tend',tEnd,'cfl',0.9,'probes',[],'nrec',10, ...
                 'stopWhenSolid',false,'Tstop',0);
    tic; out = cast_solve(M, act, opt); wall = toc;

    xc = ((1:nx)-0.5)*dx;
    % front position: cell i completes solidification when front reaches i*dx
    done = ~isnan(out.tE);
    tEi = out.tE(done); Xnum = find(done)*dx;
    errX = abs(Xnum - Xa(tEi))./Xa(tEi);
    sel = tEi > 5;                      % ignore first cells (start-up transient)
    % temperature profile at tEnd
    Tex = Tan(xc, out.t_end);
    win = xc < 3*Xa(out.t_end);
    errT = sqrt(mean((out.T(win)-Tex(win)).^2));
    closure = out.EnergyClosure/abs(out.Etot0);
    res(n).dx = dx; res(n).errXmax = max(errX(sel)); res(n).errXmean = mean(errX(sel));
    res(n).errTrms = errT; res(n).closure = closure; res(n).wall = wall;
    res(n).Xend = Xnum(end); res(n).xc = xc; res(n).T = out.T; res(n).Tex = Tex;
    res(n).tEi = tEi; res(n).Xnum = Xnum;
    fprintf(['dx=%.1f mm | front err mean %.2f%% max %.2f%% | T rms %.3f K | ' ...
             'energy closure %.2e | steps %d | %.2f s\n'], dx*1e3, 100*res(n).errXmean, ...
             100*res(n).errXmax, errT, closure, out.nsteps, wall);
end

% observed order of accuracy on mean front error
p = log(res(1).errXmean/res(2).errXmean)/log(2);
p2 = log(res(2).errXmean/res(3).errXmean)/log(2);
fprintf('Observed order (front): %.2f (2->1 mm), %.2f (1->0.5 mm)\n', p, p2);

% figures
outdir = fullfile(here,'..','results'); if ~exist(outdir,'dir'), mkdir(outdir); end
f = figure('Visible','off','Position',[100 100 900 360]);
subplot(1,2,1); hold on; box on;
tt = linspace(0.5,tEnd,200); plot(tt, 1e3*Xa(tt),'k-','LineWidth',1.5);
mk = {'o','s','^'};
for n = 1:numel(res)
    id = round(linspace(1,numel(res(n).tEi),25));
    plot(res(n).tEi(id), 1e3*res(n).Xnum(id), mk{n}, 'MarkerSize',5);
end
xlabel('t (s)'); ylabel('Front position X (mm)');
legend(['Neumann', compose('FV, \\Deltax = %.1f mm', [res.dx]*1e3)], 'Location','southeast');
title('Solidification front');
subplot(1,2,2); hold on; box on;
plot(1e3*res(end).xc, res(end).Tex,'k-','LineWidth',1.5);
for n = 1:numel(res), plot(1e3*res(n).xc, res(n).T, '--'); end
xlim([0 1e3*3*Xa(tEnd)]); xlabel('x (mm)'); ylabel('T (°C)');
title(sprintf('Temperature at t = %g s', tEnd));
legend(['Neumann', compose('\\Deltax = %.1f mm', [res.dx]*1e3)], 'Location','southeast');
exportgraphics(f, fullfile(outdir,'V1_stefan.png'), 'Resolution', 200);
save(fullfile(outdir,'V1_stefan.mat'), 'res', 'lam');
