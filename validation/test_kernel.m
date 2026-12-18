%TEST_KERNEL (1) loop kernel == vectorised reference on the Stefan case;
%            (2) build the 2D stepped-plate model, plot it, time the kernel.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
clear; clc;
here = fileparts(mfilename('fullpath'));
src = fullfile(here,'..','src'); addpath(src);
outdir = fullfile(here,'..','results');

%% (1) equivalence on Stefan problem (dx = 2 mm, 20 s)
sp = struct('type','pure','rho',2500,'ks',210,'kl',91,'cps',900,'cpl',1080,'L',397e3,'Tm',660.5);
mt = make_material(sp); dx = 2e-3; nx = 250; tEndS = 20;
M = struct('dx',dx,'mat',ones(1,nx),'mats',{{mt}},'alloyId',1,'T0',700*ones(1,nx), ...
    'TL',660.5,'TS',659.5,'hliq',1,'hsol',1,'nExt',zeros(1,nx),'nTop',zeros(1,nx), ...
    'Tamb',25,'hExt',1,'hTop',1);
M.nZ = zeros(1,nx,1); M.nZ(1,1,1) = 1;
act = struct('tw',[-1 1e9],'u',-1,'qmax',0,'hcmax',1e10,'Tc',300);
opt = struct('t0',0,'tend',tEndS,'cfl',0.9,'probes',[],'nrec',10,'stopWhenSolid',false,'Tstop',0);
ref = cast_solve(M, act, opt);

dt = ref.dt; nsteps = ref.nsteps;
par = struct('dx',dx,'dt',dt,'t0',0,'nsteps',nsteps,'hliq',1,'hsol',1,'Tamb',25,'hExt',1,'hTop',1, ...
    'qmax',0,'hcmax',1e10,'Tc',300,'TL',660.5,'Tny',660,'dTny',0.5,'Esol',mt.Esol, ...
    'stopFlag',0,'Tstop',0,'recEvery',1000,'alloyId',int32(1),'NE',mt.NE);
E0 = mt.EofT(700)*ones(1,nx);
[~,Tk,~,tEk] = cast_kernel(E0, int32(ones(1,nx)), zeros(1,nx), zeros(1,nx), M.nZ, ...
    mt.Ttab, mt.fltab, mt.ktab, mt.E0, mt.dE, par, [-1 1e9], -1, int32(1));
dT = max(abs(Tk - ref.T)); dtE = max(abs(tEk - ref.tE), [], 'omitnan');
fprintf('Kernel vs reference: max |dT| = %.3e K, max |d tE| = %.3e s\n', dT, dtE);

%% (2) stepped-plate model
P = default_params();
R = prepare_run(P);
Mm = R.M;
fprintf('Grid %d x %d = %d cells | alloy %d | mold %d | dt = %.3e s | max steps %d\n', ...
    size(Mm.mat,1), size(Mm.mat,2), numel(Mm.mat), nnz(Mm.mat==1), nnz(Mm.mat==2), R.par.dt, R.par.nsteps);
fprintf('Channel standoffs (mm): %s\n', mat2str(round(1e3*Mm.standoff',1)));
fprintf('Face counts: ext %d, alloy-top %d, zones %s\n', sum(Mm.nExt(:)), sum(Mm.nTop(:)), ...
    mat2str(squeeze(sum(sum(Mm.nZ,1),2))'));

f = figure('Visible','off','Position',[100 100 900 420]);
img = double(Mm.mat); img(Mm.zone>0) = 3;
imagesc(1e3*Mm.X(1,:), 1e3*Mm.Y(:,1), img); set(gca,'YDir','normal'); axis equal tight;
colormap([1 1 1; 0.85 0.55 0.25; 0.55 0.6 0.68; 0.1 0.45 0.9]); clim([-0.5 3.5]);
hold on;
for z = 1:Mm.nz
    text(1e3*Mm.chc(z,1), 1e3*Mm.chc(z,2)+6, sprintf('Z%d',z), 'HorizontalAlignment','center', ...
        'FontWeight','bold','Color',[0 0.2 0.6]);
end
pn = Mm.probes;
plot(1e3*Mm.X(pn), 1e3*Mm.Y(pn), 'k+', 'MarkerSize',8, 'LineWidth',1.2);
contour(1e3*Mm.X, 1e3*Mm.Y, double(Mm.reg.fillet), [0.5 0.5], 'r-', 'LineWidth',1.2);
xlabel('x (mm)'); ylabel('y (mm)');
title('2D model: A356 casting + riser (orange), H13 mold (grey), channels Z1-Z4 (blue), fillet region (red)');
exportgraphics(f, fullfile(outdir,'model_geometry.png'), 'Resolution', 200);

% timing of the interpreted kernel on 200 steps
Rs = R; Rs.par.nsteps = 200; Rs.par.t0 = 0; Rs.par.stopFlag = 0;
act0 = struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2));
o = cast_run(Rs, act0, false);
fprintf('Interpreted kernel: %.2f ms/step -> full run (~%d steps) ~ %.0f s\n', ...
    1e3*o.wall/200, round((P.tpre+150)/R.par.dt), o.wall/200*(P.tpre+150)/R.par.dt);
