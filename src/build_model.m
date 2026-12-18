function M = build_model(P)
%BUILD_MODEL Rasterise the stepped-plate casting, riser, H13 mold and 4 channels.
%   Cell classification uses cell-centre location (staircase boundary; the
%   grid-convergence study quantifies its effect).
%   mat: 0 = void (air, channel bores), 1 = A356, 2 = H13
%   Boundary face counters per cell:
%     nExt (mold faces to air)  nTop (alloy faces to air/sleeve)
%     nZ(:,:,z) (mold faces bordering channel z)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.

if isfield(P.geo,'part') && strcmp(P.geo.part,'knuckle')
    M = build_model_knuckle(P); return            % representative-part case study
end
g = P.geo; dx = P.dx;
xs = g.domain(1)+dx/2 : dx : g.domain(2)-dx/2;
ys = g.domain(3)+dx/2 : dx : g.domain(4)-dx/2;
[X,Y] = meshgrid(xs, ys);                    % rows = y, cols = x
[ny,nx] = size(X);

inR = @(r) X>r(1) & X<r(2) & Y>r(3) & Y<r(4);
% fillet: casting fills the corner square outside the arc centred (60+R, 8+R)
cx = g.thin(1)+g.Rfil; cy = g.thin(4)+g.Rfil;
fil = X>g.thin(1) & X<cx & Y>g.thin(4) & Y<cy & hypot(X-cx,Y-cy) > g.Rfil;
r2 = false(size(X)); if isfield(g,'riser2') && ~isempty(g.riser2), r2 = inR(g.riser2); end
rl = isfield(g,'riserless') && g.riserless;        % S9: riser replaced by a narrow gate/feeder
if rl, rsr = inR(g.gate); else, rsr = inR(g.riser); end
alloy = inR(g.thick) | inR(g.thin) | fil | rsr | r2;
moldBox = inR(g.mold);

% channels (square bores)
d = g.d; if isscalar(d), d = d*ones(1,4); end    % per-zone standoff allowed
h = g.ch;
arc = [cx cy] + g.Rfil*[-1 -1]/sqrt(2);          % fillet arc point nearest corner
th2 = 0; if isfield(g,'th2'), th2 = g.th2; end   % Z2 angular offset from the 45 deg bisector (deg)
e2 = [cosd(45+th2) sind(45+th2)];
c2  = arc + (d(2) + h/sqrt(2))*e2;                 % Z2 behind fillet
chc = [ 30e-3,            -d(1) - h/2;            % Z1 below thick section
        c2(1),             c2(2);                 % Z2 in convex protrusion
        95e-3,            -d(3) - h/2;            % Z3 below thin section
        105e-3,  g.thin(4) + d(4) + h/2 ];        % Z4 above thin section tip
if rl                                              % Z5: heater beside the gate (keeps the feed path open)
    d5 = 10e-3; if numel(d) >= 5, d5 = d(5); end
    chc = [chc; g.gate(2) + d5 + h/2, 0.5*(g.thick(4) + g.mold(4))];
end
if any(r2(:))                                      % second riser occupies Z4's place:
    chc(4,:) = [g.thin(2) + d(4) + h/2, g.thin(4)/2];   % Z4 moves to the thin-section end face
end
nz = size(chc,1);
zone = zeros(ny,nx);
for z = 1:nz
    zone(abs(X-chc(z,1))<h/2 & abs(Y-chc(z,2))<h/2) = z;
end

mat = zeros(ny,nx,'int32');
mat(moldBox) = 2;
mat(alloy)   = 1;
mat(zone>0)  = 0;

% boundary face counters
nExt = zeros(ny,nx); nTop = zeros(ny,nx); nZ = zeros(ny,nx,nz);
nb = [0 1; 0 -1; 1 0; -1 0];
for q = 1:4
    for j = 1:nx
        for i = 1:ny
            m = mat(i,j); if m == 0, continue, end
            ii = i+nb(q,1); jj = j+nb(q,2);
            if ii<1 || ii>ny || jj<1 || jj>nx
                nbMat = 0; nbZone = 0;
            else
                nbMat = mat(ii,jj); nbZone = zone(ii,jj);
            end
            if nbMat ~= 0, continue, end
            if nbZone > 0 && m == 2
                nZ(i,j,nbZone) = nZ(i,j,nbZone) + 1;
            elseif m == 2
                nExt(i,j) = nExt(i,j) + 1;
            else
                nTop(i,j) = nTop(i,j) + 1;
            end
        end
    end
end

% actual standoff of each channel (min centre-to-centre distance to alloy, minus half cells)
standoff = zeros(nz,1);
[ia] = find(mat==1);
for z = 1:nz
    iz = find(zone==z);
    D = min(pdist2([X(iz) Y(iz)], [X(ia) Y(ia)]), [], 'all');
    standoff(z) = D - dx;          % wall-to-wall approx
end

% region masks for objectives
reg.fillet = alloy & hypot(X-g.thin(1), Y-g.thin(4)) < 8e-3 & ~rsr;
reg.thick  = inR(g.thick) & ~reg.fillet;
reg.thin   = inR(g.thin)  & ~reg.fillet;
reg.riser  = rsr | r2;
reg.thin   = reg.thin & ~r2;
reg.part   = alloy & ~reg.riser;
% copper-alloy insert: mold cells within P.ins.r of the fillet arc point
ins = false(size(X));
if isfield(P,'ins') && P.ins.on
    ins = mat==2 & hypot(X-arc(1), Y-arc(2)) < P.ins.r;
end
M.ins = ins;

% probes (nearest cells)
pp = [ 61.5 9.5;  30 12.5;  90 4;  30 40;  c2*1e3 + [0 -5] ]*1e-3;
probes = zeros(size(pp,1),1);
for n = 1:size(pp,1)
    [~,probes(n)] = min((X(:)-pp(n,1)).^2 + (Y(:)-pp(n,2)).^2);
end

M.dx = dx; M.X = X; M.Y = Y; M.mat = mat; M.zone = zone;
M.nExt = nExt; M.nTop = nTop; M.nZ = nZ; M.nz = nz;
M.chc = chc; M.standoff = standoff; M.reg = reg;
M.probes = probes; M.probeNames = {'fillet','thick centre','thin centre','riser','mold near Z2'};
M.alloyId = int32(1);
end
