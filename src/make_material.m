function mt = make_material(spec, NE)
%MAKE_MATERIAL Build volumetric-enthalpy lookup tables for one material.
%   mt = make_material(spec) returns uniform-grid tables E -> T, f_l, k so the
%   explicit enthalpy solver can invert E(T) with O(1) cost per cell.
%
%   spec.type : 'solid'  - no phase change (mold steel)
%               'pure'   - isothermal phase change at spec.Tm (Stefan validation)
%               'scheil' - binary Scheil path + isothermal eutectic (legacy v1)
%               'a356'   - multicomponent A356 path with a finite end of freezing:
%                          binary Scheil (Tf,TL,kp) down to TE, Al-Si eutectic released
%                          linearly in T from f_l(TE) to flE2 at TE2, then the last
%                          liquid (Mg2Si / pi-Fe) released linearly from flE2 at TE2 to 0 at TS
%   Common fields: rho, ks, kl, cps, cpl, L
%   'pure'  : Tm
%   'scheil': Tf (solvent melting pt), TL (liquidus), TE (eutectic), kp (partition coeff)
%
%   Theory: E = rho*H, H(T) = int(cp_mix dT) + L*f_l(T),
%   cp_mix = f_s*cp_s + f_l*cp_l. Isothermal steps are stored as two table
%   points at the same T with different E, so T(E) is single-valued and
%   continuous while E(T) jumps -- the standard enthalpy-method treatment.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

Tlo = -50; Thi = 1000; dT = 0.02;
rho = spec.rho;

switch spec.type
    case 'solid'
        T  = [Tlo; Thi];
        fl = [0; 0];
        H  = spec.cps*(T - Tlo);
    case {'pure','scheil','linear','a356'}
        if strcmp(spec.type,'pure')
            Tstep = spec.Tm;
            flfun = @(T) double(T > spec.Tm);
            flAbove = 1;               % liquid fraction just above step
        elseif strcmp(spec.type,'a356')
            Tstep = spec.TS;
            m = 1/(spec.kp - 1);
            flfun = @(T) a356_fl(T, spec, m);
            flAbove = 0;               % continuous path: no isothermal step
        elseif strcmp(spec.type,'linear')
            Tstep = spec.TS;
            flfun = @(T) min(max((T - spec.TS)/(spec.TL - spec.TS), 0), 1);
            flAbove = 0;               % continuous: no isothermal step
        else
            Tstep = spec.TE;
            m = 1/(spec.kp - 1);       % Scheil exponent
            flfun = @(T) scheil_fl(T, spec.Tf, spec.TL, spec.TE, m);
            flAbove = ((spec.Tf - spec.TE)/(spec.Tf - spec.TL))^m;
        end
        Tb = (Tlo:dT:Tstep)';  Ta = (Tstep:dT:Thi)';
        % below step: fully solid; above step: Scheil / liquid
        flb = zeros(size(Tb));
        fla = flfun(Ta);  fla(1) = flAbove;
        % sensible enthalpy via cumulative trapezoid of cp_mix
        cpb = spec.cps*ones(size(Tb));
        cpa = spec.cps*(1-fla) + spec.cpl*fla;
        Hsb = cumtrapz(Tb, cpb);
        Hsa = Hsb(end) + cumtrapz(Ta, cpa);
        Hb  = Hsb + spec.L*flb;
        Ha  = Hsa + spec.L*fla;
        if Ha(1) == Hb(end)   % no isothermal step (linear release): drop duplicate junction point
            T = [Tb; Ta(2:end)]; fl = [flb; fla(2:end)]; H = [Hb; Ha(2:end)];
        else
            T  = [Tb; Ta];  fl = [flb; fla];  H = [Hb; Ha];
        end
    otherwise
        error('unknown material type');
end

E = rho*H;
% resample on a uniform E grid for fast inversion
if nargin < 2, NE = 400001; end
mt.E0 = E(1); mt.dE = (E(end)-E(1))/(NE-1);
Eu = mt.E0 + (0:NE-1)'*mt.dE;
mt.Ttab  = interp1(E, T,  Eu, 'linear');
mt.fltab = interp1(E, fl, Eu, 'linear');
mt.ktab  = spec.ks*(1-mt.fltab) + spec.kl*mt.fltab;
mt.NE = NE;
mt.rho = rho;
mt.spec = spec;
% forward map for initialisation: E(T); at a step the upper (liquid) branch is used
if strcmp(spec.type,'solid')
    mt.EofT = @(Tq) rho*spec.cps*(Tq - Tlo);
    mt.Esol = -inf;
else
    Eb = rho*Hb; Ea = rho*Ha;
    mt.EofT = @(Tq) (Tq <  Tstep).*interp1(Tb, Eb, min(Tq,Tstep), 'linear') + ...
                    (Tq >= Tstep).*interp1(Ta, Ea, max(Tq,Tstep), 'linear');
    % enthalpy at which solidification is complete (lower edge of the step)
    mt.Esol = Eb(end);
    mt.Tstep = Tstep;
end
end

function fl = scheil_fl(T, Tf, TL, TE, m)
fl = ones(size(T));
mush = (T <= TL) & (T > TE);
fl(mush) = ((Tf - T(mush))/(Tf - TL)).^m;
fl(T <= TE) = 0;
end

function fl = a356_fl(T, sp, m)
flE = ((sp.Tf - sp.TE)/(sp.Tf - sp.TL))^m;     % liquid left at the Al-Si eutectic start
fl = ones(size(T));
i1 = (T <= sp.TL) & (T > sp.TE);
fl(i1) = ((sp.Tf - T(i1))/(sp.Tf - sp.TL)).^m;
i2 = (T <= sp.TE) & (T > sp.TE2);
fl(i2) = sp.flE2 + (flE - sp.flE2)*(T(i2) - sp.TE2)/(sp.TE - sp.TE2);
i3 = (T <= sp.TE2) & (T > sp.TS);
fl(i3) = sp.flE2*(T(i3) - sp.TS)/(sp.TE2 - sp.TS);
fl(T <= sp.TS) = 0;
end
