function MS = multishot_reg(P, act, opt)
%MULTISHOT_REG Cyclic operation with inter-shot thermal regulation (heat-soak mitigation).
%   Same cycle as multishot.m (open-die pre-pour window -> pour -> solidify -> eject
%   P.Tstop s after the last cell is solid), plus a regulated recovery phase between
%   ejection and the next pre-pour window. During recovery the die is open (cavity faces
%   lose heat with P.hOpen + radiation) and each zone z runs a bang-bang controller on
%   its sensor temperature T_z, the mean temperature of the mold cells within opt.band of
%   the cavity surface that are closest to channel z:
%       u_z = -1 if T_z > Tset + db,  +1 if T_z < Tset - db,  0 otherwise
%   updated every opt.chunk seconds; recovery ends when every |T_z - Tset| <= db or after
%   opt.tmaxRec s. Tset defaults to the first-shot preheat, so every shot starts close to
%   the state the schedule was designed for (restores the first-shot design basis).
%   opt: .nShots (10) .tolK (1) .Tset (P.Tmold0) .db (3 K) .chunk (2 s) .tmaxRec (120 s)
%        .band (10 mm) .regulate (true)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 3, opt = struct(); end
d = struct('nShots',10,'tolK',1,'Tset',P.Tmold0,'db',3,'chunk',2,'tmaxRec',120, ...
           'band',10e-3,'regulate',true);
fn = fieldnames(d); for k = 1:numel(fn), if ~isfield(opt,fn{k}), opt.(fn{k}) = d.(fn{k}); end, end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','src'));
if ~isfield(P,'hOpen') || P.hOpen == 0, P.hOpen = 10; end
P.tmax = max(P.tmax, 1200);
R = prepare_run(P); L = R.L; nA = L.nA; M = R.M;
% zone sensors: mold cells within opt.band of the cavity, nearest channel
im = L.idxM; Xm = M.X(im); Ym = M.Y(im); ia = L.idxA;
dc = min(pdist2([Xm Ym], [M.X(ia) M.Y(ia)]), [], 2);
dz = pdist2([Xm Ym], M.chc); [~, zn] = min(dz, [], 2);
sens = cell(M.nz,1);
for z = 1:M.nz, sens{z} = find(dc <= opt.band & zn == z); end
Tm = @(E) R.par.Tlom + E(nA+1:end)./R.L.rhocv(nA+1:end);
% dwell model: alloy inactive, die open
Rd = R; Rd.par.t0 = -opt.chunk; Rd.par.nsteps = ceil(opt.chunk/R.par.dt); Rd.par.stopFlag = 0;
Ecur = L.E; MS.shot = []; prevTm = NaN;
for s = 1:opt.nShots
    % regulated recovery (not before shot 1: uniform preheat already at Tset)
    tRec = 0; Erec = 0;
    if s > 1 && opt.regulate
        while tRec < opt.tmaxRec
            T = Tm(Ecur); Tz = cellfun(@(c) mean(T(c)), sens);
            u = zeros(M.nz,1); u(Tz > opt.Tset + opt.db) = -1; u(Tz < opt.Tset - opt.db) = 1;
            if all(u == 0), break, end
            Rd.Einit = Ecur;
            od = cast_run(Rd, struct('tw', [-opt.chunk 0], 'u', u));
            Ecur = [L.E(1:nA); od.Efinal(nA+1:end)];
            tRec = tRec + opt.chunk; Erec = Erec + od.Eact;
        end
    end
    T = Tm(Ecur); TzStart = cellfun(@(c) mean(T(c)), sens);
    % shot
    R.Einit = Ecur; MS.Estart = Ecur;                 % start state of the latest shot
    o = cast_run(R, act); Q = postprocess(o, R);
    rec.shot = s; rec.TmoldStart_mean = mean(Tm(Ecur)); rec.TzStart = TzStart';
    rec.tRec = tRec; rec.kWhRec = Erec/3.6e6;
    rec.tSolidAll = o.tSolidAll; rec.tCycle = Q.tCycle + tRec;
    rec.tf_fillet = Q.region.fillet.tf; rec.sdas_fillet = Q.region.fillet.sdas;
    rec.sdas_thick = Q.region.thick.sdas; rec.sdas_thin = Q.region.thin.sdas;
    rec.UTS_fillet = Q.region.fillet.UTS; rec.pore_mean = Q.pore_part_mean;
    rec.pore_thin = Q.region.thin.pore; rec.CSC_fillet = Q.region.fillet.CSC;
    rec.kWhShot = Q.kWh; rec.kWh = Q.kWh + rec.kWhRec;
    rec.closure = o.closure; rec.complete = o.complete;
    MS.shot = [MS.shot; rec]; %#ok<AGROW>
    Ecur = [L.E(1:nA); o.Efinal(nA+1:end)];
    if abs(rec.TmoldStart_mean - prevTm) < opt.tolK && s > 2, break, end
    prevTm = rec.TmoldStart_mean;
end
MS.T = struct2table(rmfield(MS.shot, 'TzStart'));
MS.TzStart = vertcat(MS.shot.TzStart);
MS.nShots = numel(MS.shot); MS.act = act; MS.opt = opt;
MS.sensors = sens;
end
