function export_explorer(outFile)
%EXPORT_EXPLORER Write the interactive explorer's data file (window.EXPLORER = {...}).
%   Fields are quantised to uint8 (value = lo + q/255*(hi-lo)) and base64-encoded.
%   Includes whatever results exist; re-run after each pipeline stage.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results');
if nargin < 1, outFile = fullfile(here,'..','explorer','data.js'); end
if ~exist(fileparts(outFile),'dir'), mkdir(fileparts(outFile)); end
P = default_params(); R = prepare_run(P); M = R.M;
D.grid = struct('nx', size(M.mat,2), 'ny', size(M.mat,1), 'x0', 1e3*M.X(1,1), 'y0', 1e3*M.Y(1,1), ...
    'dx', 1e3*P.dx, 'mat', b64(uint8(M.mat)), 'zone', b64(uint8(M.zone)), ...
    'fillet', b64(uint8(M.reg.fillet)), 'chc', 1e3*M.chc, 'probes', M.probes(:)' - 1, ...
    'probeNames', {M.probeNames});
lim = struct('tf',[0 140],'sdas',[15 60],'pore',[0 0.6],'UTS',[140 200],'El',[2 12],'CSC',[0 0.05],'Ny',[0 1]);
D.fieldLim = lim;   % labels and units are defined in the page

% scenarios (first shot)
sc = {};
sc{end+1} = scen('passive', 'Passive mold, 300 °C', P, struct('tw',[-30 0 400],'u',zeros(4,2)));
P2 = P; P2.Tmold0 = 400;
sc{end+1} = scen('hotmold', 'Passive mold, 400 °C', P2, struct('tw',[-30 0 400],'u',zeros(4,2)));
sc{end+1} = scen('coolall', 'All zones cooling from pour', P, struct('tw',[-30 0 400],'u',[zeros(4,1) -ones(4,1)]));
u = zeros(4,2); u(2,2) = -1;
sc{end+1} = scen('coolZ2', 'Z2 cooling from pour', P, struct('tw',[-30 0 400],'u',u));
for L = [1 2]
    f = fullfile(rd, sprintf('S3_L%d_result.mat', L));
    if isfile(f)
        G = load(f); [~, xk] = pick_knee(G.x, G.fval);
        tw = [-30 0 400]; if L == 2, tw = [-30 0 15 40 80 400]; end
        sc{end+1} = scen(sprintf('kneeL%d',L), sprintf('GA knee point, level %d', L), P, struct('tw',tw,'u',reshape(xk,4,[]))); %#ok<AGROW>
        D.(sprintf('paretoL%d',L)) = struct('J1', G.fval(:,1)', 'E', G.fval(:,2)', 'x', G.x, 'tw', tw);
    end
end
for nm = {'fillet','uniform','graded','homogeneous'}
    f = fullfile(rd, sprintf('S3b_inverse_%s_L2.mat', nm{1}));
    if isfile(f)
        I = load(f); r = I.res;
        s = scen(['inv_' nm{1}], ['Inverse solver: target ' nm{1}], P, struct('tw', r.tw, 'u', r.u));
        tg = r.lamTarget; s.fields.target = q8(tg, lim.sdas); s.fields.relErr = q8(100*r.relErr, [-10 10]);
        s.reachable = r.reachable; s.rmsRelErr = r.rmsRelErr;
        sc{end+1} = s; %#ok<AGROW>
    end
end
D.scenarios = sc;

% animation frames
D.anim = {};
fa = fullfile(rd,'anim','frames_passive_coolall.mat');
if isfile(fa)
    F = load(fa);
    D.anim{end+1} = frames('passive', 'Passive mold', F.Ap);
    D.anim{end+1} = frames('coolall', 'All zones cooling', F.Ac);
end
fk = fullfile(rd,'anim','frames_knee.mat');
if isfile(fk), F = load(fk); D.anim{end+1} = frames('knee', 'Optimised (knee)', F.Ak); end

% studies
f = fullfile(rd,'S2_thermal_lag.csv');
if isfile(f), T = readtable(f); D.lag = table2struct(T, 'ToScalar', true); end
D.multishot = struct();
for nm = {'passive','coolall','knee'}
    f = fullfile(rd, sprintf('S5_multishot_%s.mat', nm{1}));
    if isfile(f), Ms = load(f); D.multishot.(nm{1}) = table2struct(Ms.MS.T, 'ToScalar', true); end
end
f = fullfile(rd,'S4_sobol_knee_indices.mat');
if isfile(f), Sb = load(f); S = Sb.S;
    D.sobol = struct('names', {S.names}, 'outputs', {S.outNames}, 'Si', S.Si, 'STi', S.STi, ...
        'SiLo', S.Si_ci(:,:,1), 'SiHi', S.Si_ci(:,:,2), 'STiLo', S.STi_ci(:,:,1), 'STiHi', S.STi_ci(:,:,2), ...
        'mean', S.mean, 'std', S.std);
end
D.generated = datestr(now, 'yyyy-mm-dd HH:MM');
fid = fopen(outFile, 'w'); fprintf(fid, 'window.EXPLORER = %s;\n', jsonencode(D)); fclose(fid);
d = dir(outFile); fprintf('explorer data: %.2f MB, %d scenarios, %d animations\n', d.bytes/1e6, numel(sc), numel(D.anim));

    function s = scen(id, name, Pp, act)
        Rr = prepare_run(Pp); o = cast_run(Rr, act); Q = postprocess(o, Rr);
        s.id = id; s.name = name; s.tw = act.tw; s.u = act.u;
        s.fields = struct('tf', q8(o.tf, lim.tf), 'sdas', q8(o.sdas, lim.sdas), 'pore', q8(o.pore, lim.pore), ...
            'UTS', q8(Q.map.UTS, lim.UTS), 'El', q8(Q.map.El, lim.El), 'CSC', q8(Q.map.CSC, lim.CSC), 'Ny', q8(o.Ny, lim.Ny));
        rg = Q.region;
        s.summary = struct('tSolid', o.tSolidAll, 'tCycle', Q.tCycle, 'kWh', Q.kWh, 'gCO2', 1e3*Q.CO2, ...
            'sdasFillet', rg.fillet.sdas, 'sdasThick', rg.thick.sdas, 'sdasThin', rg.thin.sdas, ...
            'UTSfillet', rg.fillet.UTS, 'poreMean', Q.pore_part_mean, 'poreP99', Q.pore_part_p99, ...
            'CSCfillet', rg.fillet.CSC, 'CSCmaxFillet', rg.fillet.CSCmax);
        s.probeT = round(o.probeT(:, 1:10:end), 1); s.probet = round(o.probet(1:10:end), 2);
        % per-alloy-cell data for the feeding, G-R and microstructure-forming views
        ia = find(Rr.M.mat == 1);
        s.alloy = struct('k', ia(:)' - 1, 'tE', round(o.tE(ia)', 2), 'G', round(o.G(ia)', 1), ...
            'Tdot', round(o.Tdot(ia)', 4), 'sdas', round(o.sdas(ia)', 2), ...
            'fillet', double(Rr.M.reg.fillet(ia)'), 'riser', double(Rr.M.reg.riser(ia)'), ...
            'thick', double(Rr.M.reg.thick(ia)'), 'thin', double(Rr.M.reg.thin(ia)'));
    end
end

function s = frames(id, name, A)
k = 1:2:numel(A.t);                                    % every 2 s
T = A.T(:,:,k); fl = A.fl(:,:,k);
qT = uint8(min(max((T - 25)/(700-25), 0), 1)*254) + 1; qT(isnan(T)) = 0;
qS = uint8(min(max(1 - fl, 0), 1)*254) + 1; qS(isnan(fl)) = 0;
s = struct('id', id, 'name', name, 't', A.t(k), 'T', b64(qT(:)), 'fs', b64(qS(:)), 'Tlim', [25 700], 'nf', numel(k));
end

function q = q8(V, lim)
% 0 = no data; 1..255 maps lim(1)..lim(2)
q = uint8(round(min(max((V - lim(1))/(lim(2)-lim(1)), 0), 1)*254) + 1);
q(isnan(V)) = 0;
q = struct('d', b64(q(:)), 'lim', lim);
end

function s = b64(a)
s = matlab.net.base64encode(uint8(a(:)'));
end
