function P = default_params()
%DEFAULT_PARAMS All model parameters in one place (SI, deg C).
%   Values marked [SRC] are nominal and are being replaced by cited literature
%   values; every Monte Carlo / sensitivity study perturbs fields of this struct.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

% geometry (m)
P.geo.thick   = [0 60 0 25]*1e-3;      % [x0 x1 y0 y1] thick section
P.geo.thin    = [60 120 0 8]*1e-3;     % thin section
P.geo.Rfil    = 5e-3;                  % fillet radius at re-entrant corner (60,8)
P.geo.riser   = [15 45 25 55]*1e-3;    % riser (top insulated sleeve)
P.geo.riser2  = [];                    % optional second riser [x0 x1 y0 y1] (e.g. thin-section end)
P.geo.th2     = 0;                     % Z2 angular offset from the fillet bisector (deg)
P.geo.riserless = false;               % S9: replace the riser by a narrow gate + gate heater Z5
P.geo.gate    = [25 35 25 55]*1e-3;    % gate/feeder used when riserless
P.geo.mold    = [-20 140 -20 45]*1e-3; % H13 block (cavity cut out)
P.geo.domain  = [-20 140 -20 55]*1e-3; % computational box
P.geo.ch      = 6e-3;                  % channel side length
P.geo.d       = 10e-3;                 % channel standoff from cavity
P.geo.depth   = 0.150;                 % plate depth for 3D / energy scaling

% grid
P.dx  = 1e-3;
P.cfl = 0.9;
P.NE  = 20001;                         % enthalpy-table resolution (cache-resident)

% A356 (Al-7Si-0.3Mg)
% valencia2008 (ASM Handbook Vol.15 thermophysical data): k_s 150, k_l 66 W/mK,
% c_p,s 960, c_p,l 1160 J/kgK, L 425 kJ/kg, T_L 614 C; Scheil path (binary Al-Si
% approximation, k_p = 0.13) to the Al-Si eutectic start at 577 C.  v2 model:
% the end of freezing is a finite interval, as in multicomponent A356 - the Al-Si eutectic
% grows over 577 -> 567 C (valencia2008 solidus 567 C) leaving 3 % liquid, and the last
% liquid (Mg2Si / pi-Fe, ~554 C by DSC, kumar2015 / atkinson DSC) freezes by T_S = 555 C.
% Freezing range T_L - T_S = 59 K (Carlson & Beckermann A356 path: 65 K).
P.al = struct('type','a356','rho',2500,'ks',150,'kl',66,'cps',960,'cpl',1160, ...
              'L',425e3,'Tf',660.5,'TL',614,'TE',577,'kp',0.13, ...
              'TE2',567,'flE2',0.03,'TS',555);
% H13 tool steel
% arrizubieta2020: k 28.5 W/mK, c_p 510 J/kgK at 300-500 C; rho 7800 (typical datasheet value)
P.h13 = struct('type','solid','rho',7800,'ks',28.5,'kl',28.5,'cps',510,'cpl',510,'L',0);

% process
P.Tpour = 700;  P.Tmold0 = 300;  P.Tamb = 25;
P.tpre  = 30;                          % s of pre-pour actuation allowed
P.tmax  = 400;                         % hard stop (s after pour)
P.Tstop = 2;                           % run this long past last cell solidifying

% heat transfer [SRC]
P.hliq = 2500;  P.hsol = 800;          % casting-mold contact (coated die)
% outer mold faces: natural convection ~15 + linearised radiation
% h_rad = eps*sigma*(T^2+Tinf^2)(T+Tinf), eps=0.8, T~300 C  ->  ~16.5
P.hExt = 15 + 16.5;                    % legacy kernels (v1 model) only
% v2 (kernel4): radiation evaluated at the local face temperature
P.hConv = 15; P.emis = 0.8;
P.endLoss = true;                      % lumped loss from the two end faces of the D-deep block
P.hTop = 5;                            % riser sleeve / free surfaces of alloy

% actuators
P.act.qmax  = 3.0e5;                   % W/m^2 heater flux on channel wall (high-watt-density cartridge heaters) [SRC]
P.act.hcmax = 5000;                    % W/m^2K coolant HTC at full flow
P.act.Tc    = 25;                      % coolant inlet temperature
P.act.etaH  = 0.9;                     % heater electrical efficiency
P.act.COP   = 3;                       % chiller COP for removed heat
P.act.Twmax = 550;                     % C, heater thermostat: H13 bore-wall limit
P.act.dTw   = 5;                       % K, proportional band of the thermostat

% microstructure / defects [SRC]
P.sdas.K2 = 10.4;  P.sdas.c = 1/3;     % lambda2 [um] = K2 * tf[s]^c  (shabani2011, A356)
P.ny.dT = 2;                           % K half-window for Niyama cooling rate
% Dimensionless Niyama (Carlson & Beckermann, MMTA 40 (2009) 163, Eq.10 and Table II, A356):
%   Ny* = G * lambda2 * sqrt(dPcr / (mu_l * beta * dTf * Tdot))     (SI units)
P.ny.dPcr  = 1.01e5;                   % Pa, critical pressure drop
P.ny.mu    = 1.58e-3;                  % Pa s, liquid viscosity
P.ny.beta  = 0.0589;                   % solidification shrinkage (-)
P.ny.dTf   = P.al.TL - P.al.TS;       % K, the model's own freezing range (C&B: 65.3 K on their path)
P.ny.Lst   = 2e-3;                     % m, fixed physical stencil for the Niyama gradient
P.ny.betaP = 5.57;                     % %, maximum pore volume fraction (beta')
% add-on modules (postprocess.m) [SRC: see paper/constants.md]
% SDAS -> as-cast tensile properties (shabani2011, A356): UTS = a - b ln(l2), YS = c - d ln(l2), El = e l2^f
P.prop = struct('UTSa',293.5,'UTSb',36.0,'YSa',115.8,'YSb',9.52,'Ela',181.4,'Elb',-0.88);
% sustainability
P.sus.EF      = 0.4041;                % kg CO2e/kWh, Dubai grid (DEWA Sustainability Report data, 2020)
P.sus.tEject  = 5;                     % s hold after last cell solid before ejection
P.sus.tDwell  = 30;                    % s open-die dwell between shots (= pre-pour window)
P.sus.eMelt   = 0.75;                  % kWh/kg, furnace energy to remelt returns (riser) [melting_energy]
% passive levers (S7 hybrid design); defaults = baseline mold
% die-coat map: multiplier on the interfacial coefficient of the alloy-mold faces of each
% region (< 1 thicker insulating coat, > 1 thin / conductive coat)
P.coat = struct('fillet',1,'thick',1,'thin',1,'riser',1);
% high-conductivity copper-alloy insert around the fillet (Ampco 940 class)
P.ins = struct('on',false,'r',12e-3,'k',208,'rho',8710,'cp',380);
% hot tearing (Clyne-Davies CSC) is computed when kernel3 recorders are available
P.hOpen = 0;                           % W/m^2K cavity-face loss while die open (0 = adiabatic, first-shot studies)
end
