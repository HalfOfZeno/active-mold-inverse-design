function A = animate_run(P, act, frameDt, tEnd)
%ANIMATE_RUN Time-resolved fields for visualisation (does not modify the solver).
%   Runs the verified kernel in consecutive chunks of frameDt seconds, restarting
%   each chunk from the previous enthalpy state (same physics, same time step),
%   and stores T and liquid fraction f_l on the grid at every frame.
%   Returns A.t (frame times), A.T, A.fl (ny x nx x nFrames, NaN outside material),
%   A.mat, A.X, A.Y, A.act.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 3, frameDt = 1; end
if nargin < 4, tEnd = []; end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
R = prepare_run(P); L = R.L; nA = L.nA; sz = size(R.M.mat);
dt = R.par.dt; nChunk = max(1, round(frameDt/dt));
R.par.stopFlag = 0; R.par.nsteps = nChunk; R.par.recEvery = nChunk;
mA = R.mats{1};
E = L.E; t = -P.tpre;
if isempty(tEnd)                                  % run until all alloy is solid + 5 s
    o0 = cast_run(prepare_run(P), act); tEnd = o0.tSolidAll + 5;
end
nF = ceil((tEnd - t)/(nChunk*dt)) + 1;
A.t = nan(1,nF); A.T = nan([sz nF], 'single'); A.fl = nan([sz nF], 'single');
for k = 1:nF
    [Tg, flg] = fields(E);
    A.t(k) = t; A.T(:,:,k) = Tg; A.fl(:,:,k) = flg;
    if k == nF, break, end
    R.Einit = E; R.par.t0 = t;
    o = cast_run(R, act);
    E = o.Efinal; t = o.tEnd;
end
A.mat = R.M.mat; A.X = R.M.X; A.Y = R.M.Y; A.act = act; A.frameDt = nChunk*dt;

    function [Tg, flg] = fields(Ev)
        Tg = nan(sz); flg = nan(sz);
        Ea = Ev(1:nA); x = (Ea - mA.E0)/mA.dE; i0 = min(max(floor(x),0), mA.NE-2); f = min(max(x - i0,0),1);
        Tg(L.idxA) = mA.Ttab(i0+1).*(1-f) + mA.Ttab(i0+2).*f;
        flg(L.idxA) = mA.fltab(i0+1).*(1-f) + mA.fltab(i0+2).*f;
        Tg(L.idxM) = R.par.Tlom + Ev(nA+1:end)./R.L.rhocv(nA+1:end);
    end
end
