function Q = postprocess(o, R)
%POSTPROCESS Add-on derived quantities for one cast_run result (does not touch the solver).
%   Property maps (F2), energy / CO2 / cycle time (F3), hot-tearing index (F4).
%   Q.region.(name) holds region means; Q.map.(field) holds full fields.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
P = R.P; M = R.M; reg = M.reg; al = M.mat == 1;

% F2: SDAS -> as-cast tensile properties
l2 = o.sdas;                                     % um
Q.map.UTS = P.prop.UTSa - P.prop.UTSb*log(l2);   % MPa
Q.map.YS  = P.prop.YSa  - P.prop.YSb*log(l2);    % MPa
Q.map.El  = P.prop.Ela  * l2.^P.prop.Elb;        % %

% F4: Clyne-Davies cracking susceptibility coefficient
%   CSC = t_V / t_R, vulnerable time t_V = t(f_l = 0.01) - t(f_l = 0.1),
%   relaxation time t_R = t(f_l = 0.1) - t(f_l = 0.6)
tV = o.tF01 - o.tF10; tR = o.tF10 - o.tF60;
Q.map.CSC = tV./tR;
Q.hasCSC = any(~isnan(Q.map.CSC(al)));

% region statistics
fields = {'tf','sdas','Ny','NyStar','pore'};
fn = fieldnames(reg);
for k = 1:numel(fn)
    m = reg.(fn{k});
    for f = fields, Q.region.(fn{k}).(f{1}) = mean(o.(f{1})(m),'omitnan'); end
    for f = {'UTS','YS','El','CSC'}, Q.region.(fn{k}).(f{1}) = mean(Q.map.(f{1})(m),'omitnan'); end
    Q.region.(fn{k}).UTSmin = min(Q.map.UTS(m));
    Q.region.(fn{k}).CSCmax = max(Q.map.CSC(m));
end

% F3: energy, CO2, cycle time
Q.kWh  = o.Eact/3.6e6;                           % electrical kWh per casting (heaters + chiller)
Q.CO2  = Q.kWh*P.sus.EF;                         % kg CO2e per casting
mass   = nnz(reg.part)*P.dx^2*P.geo.depth*P.al.rho;   % kg of part (excl. riser)
Q.massPart = mass;
Q.massRiser = nnz(reg.riser)*P.dx^2*P.geo.depth*P.al.rho;          % kg returned for remelting
eMelt = 0.75; if isfield(P.sus,'eMelt'), eMelt = P.sus.eMelt; end
Q.kWhMelt = Q.massRiser*eMelt;                                      % furnace energy to remelt returns
Q.yield = mass/(mass + Q.massRiser);
% ejection state (dimensional-accuracy / distortion proxies)
Tc = o.T(reg.part); Tm = o.T(R.M.mat==2);
Q.Teject_mean = mean(Tc,'omitnan'); Q.Teject_range = max(Tc) - min(Tc);
Q.warpStrain = 23.5e-6*Q.Teject_range;          % differential thermal strain at ejection (alpha_A356)
Q.Tmold_end_mean = mean(Tm,'omitnan'); Q.Tmold_end_std = std(Tm,'omitnan');
Q.kWh_per_kg = Q.kWh/mass;
Q.tCycle = P.sus.tDwell + o.tSolidAll + P.sus.tEject; % s (dwell incl. pre-pour window)
Q.castingsPerHour = 3600/Q.tCycle;
Q.pore_part_mean = mean(o.pore(reg.part),'omitnan');
Q.pore_part_p99  = prctile(o.pore(reg.part),99);
end
