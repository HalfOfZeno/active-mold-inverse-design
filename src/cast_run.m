function out = cast_run(R, act, method)
%CAST_RUN One casting simulation for a given actuation schedule.
%   act.tw : window edges (s from pour), act.u : [nz x nw] in [-1,1]
%   method : 'v2mex' (default, compiled face-list kernel), 'v2' (same in MATLAB),
%            'v1mex' / 'v1' (cell-loop kernel, kept as reference)
%   Returns grid fields (NaN outside alloy), Niyama, SDAS and energy ledger.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 3 || isempty(method)
    % kernel3 (adds hot-tearing recorders) is used only once built AND verified
    % against kernel2 (validation/test_kernel3.m writes kernel3_verified.txt);
    % otherwise the frozen kernel2 is used and hot-tearing fields stay NaN.
    here = fileparts(mfilename('fullpath'));
    if exist('cast_kernel5_mex','file') == 3 && isfile(fullfile(here,'kernel5_verified.txt'))
        method = 'v5mex';
    elseif exist('cast_kernel4_mex','file') == 3 && isfile(fullfile(here,'kernel4_verified.txt'))
        method = 'v4mex';
    elseif exist('cast_kernel3_mex','file') == 3 && isfile(fullfile(here,'kernel3_verified.txt'))
        method = 'v3mex';
    elseif exist('cast_kernel2_mex','file') == 3
        method = 'v2mex';
    else
        method = 'v2';
    end
elseif islogical(method)          % backward compatibility: true -> v1mex
    if method, method = 'v1mex'; else, method = 'v1'; end
end
P = R.P; M = R.M; sz = size(M.mat); al = M.mat == 1;

tic;
tF60v = []; tF10v = []; tF01v = [];
switch method
    case {'v2','v2mex','v3','v3mex','v4','v4mex','v5','v5mex'}
        L = R.L;
        a = {L.E, L.nA, R.tabT(:,1), R.tabFl(:,1), R.tabK(:,1), R.par, ...
             L.fMMa, L.fMMb, L.fMMG, L.fAAa, L.fAAb, L.fAMa, L.fAMb, ...
             L.btA, L.btN, L.beM, L.beG, L.bzC, L.bzZ, L.bzN, L.nbr, act.tw, act.u, L.probes};
        if startsWith(method,'v4') || startsWith(method,'v5'), a{17} = L.beN; a{21} = L.nbr8;   % kernel4/5 argument set
        else, a{6} = rmfield(R.par, intersect(fieldnames(R.par), {'hConv','emis','endFac','Twmax','dTw','mst'}));
        end
        if isfield(R,'Einit') && ~isempty(R.Einit), a{1} = R.Einit; end   % multi-shot restart
        hOpen = 0; if isfield(P,'hOpen'), hOpen = P.hOpen; end            % open-die loss (kernel3 only)
        if hOpen > 0 && startsWith(method,'v2'), error('hOpen > 0 requires kernel3/4'); end
        switch method
            case 'v2mex', [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone] = cast_kernel2_mex(a{:});
            case 'v2',    [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone] = cast_kernel2(a{:});
            case 'v3mex', [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel3_mex(a{:}, hOpen);
            case 'v5mex', [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel5_mex(a{:}, hOpen, L.rmv, L.rhocv, L.hfac);
            case 'v5',    [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel5(a{:}, hOpen, L.rmv, L.rhocv, L.hfac);
            case 'v4mex', [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel4_mex(a{:}, hOpen);
            case 'v4',    [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel4(a{:}, hOpen);
            case 'v3',    [Ev,Tv,tLv,tEv,tHv,tLov,Gv,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone,tF60v,tF10v,tF01v] = cast_kernel3(a{:}, hOpen);
        end
        out.Efinal = Ev;      % full state vector (alloy then mold), for multi-shot chaining
        g = @(v) scatter_alloy(v, L.idxA, sz);
        T = nan(sz); T(L.idxA) = Tv(1:L.nA); T(L.idxM) = Tv(L.nA+1:end);
        tL = g(tLv); tE = g(tEv); tHi = g(tHv); tLo = g(tLov); G = g(Gv);
        dEstore = (sum(Ev) - sum(a{1}))*P.dx^2;
        if ~isempty(tF60v), out.tF60 = g(tF60v); out.tF10 = g(tF10v); out.tF01 = g(tF01v); end
    otherwise
        par1 = rmfield(R.par, intersect(fieldnames(R.par), {'hConv','emis','endFac','Twmax','dTw','mst'}));
        a = {R.E0, M.mat, M.nExt, M.nTop, M.nZ, R.tabT, R.tabFl, R.tabK, ...
             R.tabE0, R.tabdE, par1, act.tw, act.u, R.probes};
        if strcmp(method,'v1mex')
            [E,T,tL,tE,tHi,tLo,G,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone] = cast_kernel_mex(a{:});
        else
            [E,T,tL,tE,tHi,tLo,G,Eh,Ec,Ea,Ph,Pt,nrec,tEnd,sdone] = cast_kernel(a{:});
        end
        dEstore = (sum(E(M.mat>0),'all') - sum(R.E0(M.mat>0),'all'))*P.dx^2;
end
out.wall = toc;
if ~isfield(out,'tF60'), out.tF60 = nan(sz); out.tF10 = nan(sz); out.tF01 = nan(sz); end

out.T = T; out.tL = tL; out.tE = tE;
out.tf = tE - tL;                                   % local solidification time (s)
out.Tdot = (2*P.ny.dT)./(tLo - tHi);                % K/s at Niyama temperature
out.G = G;                                          % K/m
out.Ny = G./sqrt(out.Tdot) * 1e-3;                  % (K s)^0.5 / mm
out.sdas = P.sdas.K2 * out.tf.^P.sdas.c;            % um
% dimensionless Niyama and predicted shrinkage pore volume fraction (Carlson & Beckermann 2009)
out.NyStar = G.*(out.sdas*1e-6).*sqrt(P.ny.dPcr./(P.ny.mu*P.ny.beta*P.ny.dTf*out.Tdot));
out.pore = pore_fraction(out.NyStar, P.ny.betaP);  % % volume
out.tSolidAll = max(tE(al));                        % s after pour (cycle-time proxy)
out.Eheat = Eh; out.Ecool = Ec; out.Eamb = Ea;
out.Eact = (sum(Eh)/P.act.etaH + sum(Ec)/P.act.COP) * P.geo.depth;   % J (electrical)
out.closure = (dEstore - (Ea + sum(Eh) - sum(Ec))) / max(abs(dEstore),1);
out.probeT = Ph(:,1:nrec); out.probet = Pt(1:nrec);
out.tEnd = tEnd; out.steps = sdone; out.dt = R.par.dt; out.method = method;
out.complete = ~any(isnan(tE(al)));
end

function gp = pore_fraction(Ns, betaP)
%PORE_FRACTION A356 shrinkage pore volume (%) vs Ny*, Carlson & Beckermann Table III:
%   gp = min(beta', A log10(Ny*) + B + C Ny*^D), piecewise in Ny*
gp = nan(size(Ns));
a = Ns <= 1.43;             gp(a) = -2.068*log10(Ns(a)) + 3.160;
b = Ns > 1.43 & Ns <= 18;   gp(b) = 4.024*Ns(b).^(-0.9786);
c = Ns > 18;                gp(c) = 7.771*Ns(c).^(-1.206);
gp = min(gp, betaP);
end

function G = scatter_alloy(v, idxA, sz)
G = nan(sz); G(idxA) = v;
end
