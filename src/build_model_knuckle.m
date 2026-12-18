function M = build_model_knuckle(P)
%BUILD_MODEL_KNUCKLE Representative part: 2D longitudinal section of an A356
%   steering-knuckle / control-arm type casting (boss - tapered arm - boss).
%   All dimensions in mm (converted to m). Same output structure as build_model.
%     main boss   x in [0,45],    y in [0,40]     (bearing seat, thick)
%     arm         x in [45,155],  y in [0, ytop(x)], ytop = 18 -> 9 (linear taper)
%     tip boss    x in [155,180], y in [0,26]     (ball-joint seat)
%     root fillet R8 at the re-entrant corner (45,18); tip fillet R5 at (155,9)
%     riser       x in [8,37],    y in [40,70]    (insulated sleeve)
%     H13 mold    x in [-20,200], y in [-20,60]
%   Channels (6 x 6 mm, 10 mm nominal standoff):
%     Z1 under main boss, Z2 behind root fillet (45 deg), Z3 under arm,
%     Z4 behind tip fillet (45 deg).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
dx = P.dx; mm = 1e-3;
dom = [-20 200 -20 70]*mm;
xs = dom(1)+dx/2 : dx : dom(2)-dx/2;  ys = dom(3)+dx/2 : dx : dom(4)-dx/2;
[X, Y] = meshgrid(xs, ys); [ny, nx] = size(X);
inR = @(r) X>r(1)*mm & X<r(2)*mm & Y>r(3)*mm & Y<r(4)*mm;
ytop = @(x) (18 - 9*(x/mm - 45)/110)*mm;                 % arm top surface
Xm = X/mm; Ym = Y/mm;
boss = inR([0 45 0 40]);
arm  = Xm>45 & Xm<155 & Ym>0 & Y<ytop(X);
tip  = inR([155 180 0 26]);
riser = inR([8 37 40 70]);
% root fillet: casting fills the corner outside the arc centred (53, 26)
rc = [53 26]; Rr = 8;
filR = Xm>45 & Xm<rc(1) & Y>=ytop(X) & Ym<rc(2) & hypot(Xm-rc(1), Ym-rc(2)) > Rr;
% tip fillet: corner between arm top (y~9) and tip-boss wall x = 155, arc centred (150, 14)
tc = [150 14]; Rt = 5;
filT = Xm>tc(1) & Xm<155 & Y>=ytop(X) & Ym<tc(2) & hypot(Xm-tc(1), Ym-tc(2)) > Rt;
alloy = boss | arm | tip | riser | filR | filT;
moldBox = inR([-20 200 -20 60]);

d = P.geo.d; if isscalar(d), d = d*ones(1,4); end; d = d/mm; h = 6;
aR = rc + Rr*[-1 -1]/sqrt(2); c2 = aR + (d(2) + h/sqrt(2))*[1 1]/sqrt(2);
aT = tc + Rt*[1 -1]/sqrt(2);  c4 = aT + (d(4) + h/sqrt(2))*[-1 1]/sqrt(2);
chc = [22, -d(1)-h/2; c2; 100, -d(3)-h/2; c4]*mm;
nz = 4; zone = zeros(ny,nx);
for z = 1:nz, zone(abs(X-chc(z,1))<h/2*mm & abs(Y-chc(z,2))<h/2*mm) = z; end

mat = zeros(ny,nx,'int32'); mat(moldBox) = 2; mat(alloy) = 1; mat(zone>0) = 0;

% boundary face counters (identical logic to build_model)
nExt = zeros(ny,nx); nTop = zeros(ny,nx); nZ = zeros(ny,nx,nz);
nb = [0 1; 0 -1; 1 0; -1 0];
for q = 1:4
    for j = 1:nx
        for i = 1:ny
            m = mat(i,j); if m == 0, continue, end
            ii = i+nb(q,1); jj = j+nb(q,2);
            if ii<1 || ii>ny || jj<1 || jj>nx, nbMat = 0; nbZone = 0;
            else, nbMat = mat(ii,jj); nbZone = zone(ii,jj); end
            if nbMat ~= 0, continue, end
            if nbZone > 0 && m == 2, nZ(i,j,nbZone) = nZ(i,j,nbZone) + 1;
            elseif m == 2, nExt(i,j) = nExt(i,j) + 1;
            else, nTop(i,j) = nTop(i,j) + 1; end
        end
    end
end
standoff = zeros(nz,1); ia = find(mat==1);
for z = 1:nz
    iz = find(zone==z);
    standoff(z) = min(pdist2([X(iz) Y(iz)], [X(ia) Y(ia)]), [], 'all') - dx;
end

% regions (names shared with the plate model so all studies run unchanged)
reg.fillet = alloy & hypot(Xm-45, Ym-18) < 10 & ~riser;          % root fillet (fatigue critical)
reg.tipfillet = alloy & hypot(Xm-155, Ym-9) < 7;
reg.thick  = boss & ~reg.fillet;                                   % main boss (bearing seat)
reg.thin   = (arm | filT) & ~reg.fillet & ~reg.tipfillet;          % arm
reg.tip    = (tip | filT) & ~reg.tipfillet;                        % tip boss (ball-joint seat)
reg.riser  = riser;
reg.part   = alloy & ~riser;

pp = [46.5 19.5; 22 20; 100 6; 167 13; 22 55; c2 + [0 -5]]*mm;
probes = zeros(size(pp,1),1);
for n = 1:size(pp,1), [~,probes(n)] = min((X(:)-pp(n,1)).^2 + (Y(:)-pp(n,2)).^2); end

M.dx = dx; M.X = X; M.Y = Y; M.mat = mat; M.zone = zone;
M.nExt = nExt; M.nTop = nTop; M.nZ = nZ; M.nz = nz;
M.chc = chc; M.standoff = standoff; M.reg = reg;
M.probes = probes; M.probeNames = {'root fillet','main boss','arm centre','tip boss','riser','mold near Z2'};
M.alloyId = int32(1); M.part = 'knuckle';
% copper-alloy insert behind the root fillet (S7 hybrid design)
M.ins = false(size(X));
if isfield(P,'ins') && P.ins.on
    M.ins = mat==2 & hypot(X-aR(1)*mm, Y-aR(2)*mm) < P.ins.r;
end
end
