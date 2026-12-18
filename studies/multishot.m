function MS = multishot(P, act, nShots, tolK)
%MULTISHOT Cyclic operation (F6): repeat pour -> solidify -> eject -> open-die
%   dwell -> next pour, carrying the mold enthalpy field from shot to shot,
%   until the mold temperature becomes periodic (shot-to-shot change < tolK).
%   Cycle definition: each shot starts at t = -P.tpre (open-die dwell, cavity
%   empty, same actuation schedule as the pre-pour window), the alloy fills at
%   t = 0, and the casting is ejected P.Tstop seconds after its last cell is solid.
%   While the die is open the cavity-side mold faces lose heat to ambient air with
%   P.hOpen (default here 35 W/m^2K: natural convection ~10 + linearised radiation
%   ~25 at 400 C, eps = 0.8); no die spray. P.tmax is raised so that hot cycles
%   still solidify completely within a shot.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 3, nShots = 12; end
if nargin < 4, tolK = 1.0; end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
if ~isfield(P,'hOpen') || P.hOpen == 0, P.hOpen = 10; end   % kernel4: convective part; radiation added at T
P.tmax = max(P.tmax, 1200);
R = prepare_run(P); L = R.L; nA = L.nA;
reg = R.M.reg;
Ecur = L.E;                              % shot 1 = first-shot (uniform preheat)
MS.shot = []; prevTm = NaN;
for s = 1:nShots
    R.Einit = Ecur;
    o = cast_run(R, act);
    Q = postprocess(o, R);
    TmoldEnd = R.par.Tlom + o.Efinal(nA+1:end)./R.L.rhocv(nA+1:end);      % mold T at ejection
    TmoldStart = R.par.Tlom + Ecur(nA+1:end)./R.L.rhocv(nA+1:end);        % mold T at shot start
    rec.shot = s;
    rec.TmoldStart_mean = mean(TmoldStart); rec.TmoldEnd_mean = mean(TmoldEnd);
    rec.TmoldEnd_max = max(TmoldEnd);
    rec.tSolidAll = o.tSolidAll; rec.tCycle = Q.tCycle;
    rec.tf_fillet = Q.region.fillet.tf; rec.sdas_fillet = Q.region.fillet.sdas;
    rec.sdas_thick = Q.region.thick.sdas; rec.sdas_thin = Q.region.thin.sdas;
    rec.UTS_fillet = Q.region.fillet.UTS; rec.pore_mean = Q.pore_part_mean;
    rec.pore_p99 = Q.pore_part_p99; rec.CSC_fillet = Q.region.fillet.CSC;
    rec.kWh = Q.kWh; rec.closure = o.closure; rec.complete = o.complete;
    MS.shot = [MS.shot; rec]; %#ok<AGROW>
    % next shot: mold keeps its state, alloy cells reset to the pour enthalpy
    Ecur = [L.E(1:nA); o.Efinal(nA+1:end)];
    if abs(rec.TmoldStart_mean - prevTm) < tolK, break, end
    prevTm = rec.TmoldStart_mean;
end
MS.T = struct2table(MS.shot);
MS.nShots = numel(MS.shot);
MS.periodic = MS.nShots < nShots || abs(MS.shot(end).TmoldStart_mean - MS.shot(end-1).TmoldStart_mean) < tolK;
MS.act = act;
end
