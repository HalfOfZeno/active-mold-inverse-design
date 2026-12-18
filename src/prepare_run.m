function R = prepare_run(P, M)
%PREPARE_RUN Build static inputs for cast_kernel once (tables, initial state,
%   time step). Each optimiser evaluation then only supplies the actuation.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 2, M = build_model(P); end
mA = make_material(P.al, P.NE);
mS = make_material(P.h13, P.NE);
R.P = P; R.M = M; R.mats = {mA, mS};

R.tabT  = [mA.Ttab  mS.Ttab];
R.tabFl = [mA.fltab mS.fltab];
R.tabK  = [mA.ktab  mS.ktab];
R.tabE0 = [mA.E0; mS.E0];
R.tabdE = [mA.dE; mS.dE];

E0 = zeros(size(M.mat));
E0(M.mat==1) = mA.EofT(P.Tpour);
E0(M.mat==2) = mS.EofT(P.Tmold0);
insM = isfield(M,'ins') && any(M.ins(:));
if insM                                    % insert cells: E = rho c (T - Tlom)
    E0(M.ins) = P.ins.rho*P.ins.cp*(P.Tmold0 - (-50));
end
R.E0 = E0;

amax = max([P.al.ks/(P.al.rho*P.al.cps), P.al.kl/(P.al.rho*P.al.cpl), P.h13.ks/(P.h13.rho*P.h13.cps)]);
if isfield(M,'ins') && any(M.ins(:)), amax = max(amax, P.ins.k/(P.ins.rho*P.ins.cp)); end
dt = P.cfl*P.dx^2/(4*amax);
nsteps = ceil((P.tmax + P.tpre)/dt);

if isfield(P.al,'TS'), Ts = P.al.TS; else, Ts = P.al.TE; end
Tny = Ts + 0.1*(P.al.TL - Ts);             % Niyama evaluation temperature (C&B: T_sol + 0.1 dT_f)
R.par = struct('dx',P.dx,'dt',dt,'t0',-P.tpre,'nsteps',nsteps, ...
    'hliq',P.hliq,'hsol',P.hsol,'Tamb',P.Tamb,'hExt',P.hExt,'hTop',P.hTop, ...
    'qmax',P.act.qmax,'hcmax',P.act.hcmax,'Tc',P.act.Tc, ...
    'TL',P.al.TL,'Tny',Tny,'dTny',P.ny.dT,'Esol',mA.Esol, ...
    'stopFlag',1,'Tstop',P.Tstop,'recEvery',max(1,floor(nsteps/3000)), ...
    'alloyId',int32(1),'NE',mA.NE);
R.probes = int32(M.probes(:));

% face lists for cast_kernel2
km = P.h13.ks; dx = P.dx;
idxA = find(M.mat==1); idxM = find(M.mat==2);
nA = numel(idxA); nM = numel(idxM);
map = zeros(size(M.mat)); map(idxA) = 1:nA; map(idxM) = nA + (1:nM);
isA = M.mat==1; isM = M.mat==2;
% east and north neighbour pairs
pa = [reshape(map(:,1:end-1),[],1); reshape(map(1:end-1,:),[],1)];
pb = [reshape(map(:,2:end),[],1);   reshape(map(2:end,:),[],1)];
ta = [reshape(isA(:,1:end-1),[],1); reshape(isA(1:end-1,:),[],1)];
tb = [reshape(isA(:,2:end),[],1);   reshape(isA(2:end,:),[],1)];
v  = pa>0 & pb>0;
pa = pa(v); pb = pb(v); ta = ta(v); tb = tb(v);
mm = ~ta & ~tb; aa = ta & tb; am = xor(ta,tb);
L.fMMa = int32(pa(mm)); L.fMMb = int32(pb(mm)); L.fMMG = km*ones(nnz(mm),1);  % 1/(1/(2k)+1/(2k)) = k
% heterogeneous mold (kernel5): per-cell k and rho*c
kcell = zeros(numel(M.mat),1); kcell(M.mat==2) = km; rcell = zeros(numel(M.mat),1); rcell(M.mat==2) = P.h13.rho*P.h13.cps;
if isfield(M,'ins') && any(M.ins(:)), kcell(M.ins) = P.ins.k; rcell(M.ins) = P.ins.rho*P.ins.cp; end
v2g = zeros(max(map(:)),1); v2g(map(map>0)) = find(map>0);   % vector index -> grid index
ka = kcell(v2g(pa(mm))); kb = kcell(v2g(pb(mm)));
L.fMMG = 2*ka.*kb./(ka + kb);                                    % harmonic mean (= k for H13-H13)
L.fAAa = int32(pa(aa)); L.fAAb = int32(pb(aa));
pA = pa(am); pB = pb(am); swap = ~ta(am);           % make a = alloy side
tmp = pA(swap); pA(swap) = pB(swap); pB(swap) = tmp;
L.fAMa = int32(pA); L.fAMb = int32(pB);
% die-coat factor per alloy-mold face, from the region of its alloy cell
hfac = ones(numel(pA),1);
if isfield(P,'coat')
    gA = v2g(pA);                                                % grid index of alloy cell
    cf = fieldnames(P.coat);
    for k = 1:numel(cf)
        if isfield(M.reg, cf{k}), hfac(M.reg.(cf{k})(gA)) = P.coat.(cf{k}); end
    end
end
L.hfac = hfac;
% boundary lists
it = find(isA & M.nTop>0);  L.btA = int32(map(it)); L.btN = M.nTop(it);
ie = find(isM & M.nExt>0);  L.beM = int32(map(ie));
L.beG = M.nExt(ie)*dx./(1/P.hExt + dx/(2*km));   % legacy kernels
L.beN = M.nExt(ie);                               % kernel4 (T-dependent h)
bzC = []; bzZ = []; bzN = [];
for z = 1:M.nz
    nzz = M.nZ(:,:,z); iz = find(isM & nzz>0);
    bzC = [bzC; map(iz)]; bzZ = [bzZ; z*ones(numel(iz),1)]; bzN = [bzN; nzz(iz)]; %#ok<AGROW>
end
L.bzC = int32(bzC); L.bzZ = int32(bzZ); L.bzN = bzN;
% alloy neighbours (W E S N) for Niyama gradient
[ia, ja] = ind2sub(size(M.mat), idxA);
[ny, nx] = size(M.mat);
nbr = zeros(nA,4,'int32');
off = [0 -1; 0 1; -1 0; 1 0];
for q = 1:4
    ii = ia + off(q,1); jj = ja + off(q,2);
    ok = ii>=1 & ii<=ny & jj>=1 & jj<=nx;
    lin = zeros(nA,1); lin(ok) = sub2ind([ny nx], ii(ok), jj(ok));
    ok(ok) = isA(lin(ok));
    nbr(ok,q) = int32(map(lin(ok)));
end
L.nbr = nbr;
% kernel4: neighbours at +-mst cells (fixed physical half-stencil P.ny.Lst/2), then +-1
mst = 1; if isfield(P.ny,'Lst'), mst = max(1, round(P.ny.Lst/(2*dx))); end
nbr8 = zeros(nA,8,'int32'); nbr8(:,5:8) = nbr;
for q = 1:4
    ii = ia + mst*off(q,1); jj = ja + mst*off(q,2);
    ok = ii>=1 & ii<=ny & jj>=1 & jj<=nx;
    lin = zeros(nA,1); lin(ok) = sub2ind([ny nx], ii(ok), jj(ok));
    ok(ok) = isA(lin(ok));
    % require the whole stencil line to be alloy (no gradient across a mold gap)
    for kk = 1:mst-1
        i2 = ia + kk*off(q,1); j2 = ja + kk*off(q,2);
        ok2 = ok; ok2(ok) = isA(sub2ind([ny nx], i2(ok), j2(ok))); ok = ok2;
    end
    nbr8(ok,q) = int32(map(lin(ok)));
end
L.nbr8 = nbr8;
L.E = [E0(idxA); E0(idxM)];
L.rmv = [zeros(nA,1); 0.5./kcell(idxM)];                         % kernel5 per-cell half resistance
L.rhocv = [ones(nA,1); rcell(idxM)];                             % kernel5 per-cell rho c (mold)
L.nA = nA; L.idxA = idxA; L.idxM = idxM; L.map = map;
L.probes = int32(map(M.probes(:)));
R.L = L;
R.par.E0a = mA.E0; R.par.dEa = mA.dE; R.par.km = km;
R.par.Tlom = -50; R.par.rhocm = P.h13.rho*P.h13.cps;
% kernel4 fields (defaults reproduce kernel3 when the v2 options are absent)
R.par.hConv = P.hExt; R.par.emis = 0; R.par.endFac = 0; R.par.Twmax = inf; R.par.dTw = 1; R.par.mst = mst;
if isfield(P,'hConv'), R.par.hConv = P.hConv; R.par.emis = P.emis; end
if isfield(P,'endLoss') && P.endLoss, R.par.endFac = 2*dx^2/P.geo.depth; end
if isfield(P.act,'Twmax'), R.par.Twmax = P.act.Twmax; R.par.dTw = P.act.dTw; end
end
