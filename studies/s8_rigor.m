function s8_rigor(stages)
%S8_RIGOR Extra checks (submit with 'Pool', 4):
%   'IHTC'  uncertainty band: passive, L1 knee and best inverse schedules re-run with the
%           interfacial coefficients x0.5 and x2 (results/S8_ihtc_band.mat)
%   'IDENT' identifiability of the inverse problem: Jacobian of the per-cell relative SDAS
%           wrt the 20 Level-2 actuation variables at the knee, its singular values and the
%           3 x 20 Jacobian of the region means (results/S8_identifiability.mat)
%   'FEAS'  feasibility statistics of the knee schedule under input uncertainty, from the
%           Monte Carlo samples (A and B matrices) of the Sobol design (results/S8_feasibility.mat)
%   'ENV'   requirement-feasibility envelope: finest and coarsest region-mean SDAS reachable
%           in the fillet, thick and thin regions (L1, one-region inverse), with and without
%           the porosity constraint (results/S8_envelope.mat)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stages = {'IDENT','FEAS','IHTC','ENV'}; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); logf = fullfile(rd,'s8_log.txt');
say = @(m) logline(logf, m);
P = default_params(); C2 = opt_setup(P, 2); C1 = opt_setup(P, 1);
G1 = load(fullfile(rd,'S3_L1_result.mat'));
xf = G1.x(G1.feas,:); [~, k1] = pick_knee(xf, G1.raw(G1.feas,1:2));
knee2 = repmat(reshape(k1, 4, []), 1, 1); knee2 = [knee2(:,1) repmat(knee2(:,2), 1, 4)];
for s = 1:numel(stages)
  try
    switch stages{s}
      case 'IDENT'
        f = fullfile(rd,'S8_identifiability.mat'); if isfile(f), continue, end
        say('IDENT start'); x0 = knee2(:)'; nv = numel(x0); h = 0.05;
        X = repmat(x0, nv+1, 1); dirs = ones(1,nv); dirs(x0 + h > 1) = -1;
        for m = 1:nv, X(m+1,m) = x0(m) + dirs(m)*h; end
        S = cell(nv+1,1); part = C2.part;
        parfor m = 1:nv+1
            o = cast_run(C2.R, struct('tw', C2.tw, 'u', reshape(X(m,:), 4, [])));
            S{m} = o.sdas;
        end
        lam0 = S{1}; Jc = zeros(nnz(part), nv); Jr = zeros(3, nv); rg = {'fillet','thick','thin'};
        for m = 1:nv
            d = (S{m+1} - lam0)./lam0/(dirs(m)*h); Jc(:,m) = d(part);
            for q = 1:3, Jr(q,m) = mean(d(C2.reg.(rg{q})),'omitnan'); end
        end
        Jc(isnan(Jc)) = 0; sv = svd(Jc); svr = svd(Jr);
        effRank = nnz(sv/sv(1) > 1e-2);
        save(f, 'Jc', 'Jr', 'sv', 'svr', 'effRank', 'x0', 'h', 'rg');
        say(sprintf('IDENT done: effective rank %d of %d, region sv %s', effRank, nv, mat2str(svr',3)));
      case 'FEAS'
        f = fullfile(rd,'S8_feasibility.mat'); if isfile(f), continue, end
        D = load(fullfile(rd,'S4_sobol_knee.mat')); D = D.D;
        say('FEAS start'); part = C2.part; reg = C2.reg;
        rows = D.res(1:2*D.N); XX = [D.A; D.B]; n = numel(rows);
        J1 = nan(n,1); viol = nan(n,1); sdF = nan(n,1);
        for i = 1:n
            r = rows{i}; Pi = P; Pi.sdas.K2 = XX(i, end);
            tf = nan(size(part)); G = tf; Td = tf; tf(part) = r.tf_part; G(part) = r.G_part; Td(part) = r.Tdot_part;
            [sd, gp] = pore_from_fields(tf, G, Td, Pi);
            ex = max(0, sd(part) - C2.lim(part)); ex(isnan(ex)) = 0;
            J1(i) = sqrt(sum(C2.w(part).*ex.^2)/sum(C2.w(part)));
            o.pore = gp; o.complete = r.complete; viol(i) = pore_viol(o, C2);
            sdF(i) = mean(sd(reg.fillet),'omitnan');
        end
        pFeas = mean(viol == 0); pLim = mean(sdF <= mean(C2.lim(reg.fillet),'omitnan'));
        save(f, 'J1', 'viol', 'sdF', 'pFeas', 'pLim', 'XX');
        say(sprintf('FEAS done: P(porosity feasible) %.2f, P(fillet mean <= limit) %.2f', pFeas, pLim));
      case 'IHTC'
        f = fullfile(rd,'S8_ihtc_band.mat'); if isfile(f), continue, end
        say('IHTC start');
        sch = {'passive', struct('tw', C1.tw, 'u', zeros(4,2)); 'L1knee', struct('tw', C1.tw, 'u', reshape(k1,4,[]))};
        dinv = dir(fullfile(rd,'S3b_inverse_fillet_L2.mat'));
        if ~isempty(dinv), I = load(fullfile(rd, dinv(1).name)); sch(end+1,:) = {'invFillet', struct('tw', C2.tw, 'u', reshape(I.res.u,4,[]))}; end
        fac = [0.5 1 2]; B = struct([]);
        for i = 1:size(sch,1)
            for j = 1:3
                Pj = P; Pj.hliq = P.hliq*fac(j); Pj.hsol = P.hsol*fac(j);
                Rj = prepare_run(Pj); o = cast_run(Rj, sch{i,2}); Q = postprocess(o, Rj);
                Cj = C1; viol = pore_viol(o, Cj);       % porosity vs nominal passive
                B(i,j).name = sch{i,1}; B(i,j).fac = fac(j); B(i,j).sdas = [Q.region.fillet.sdas Q.region.thick.sdas Q.region.thin.sdas];
                B(i,j).pore = [Q.region.part.pore Q.region.thin.pore]; B(i,j).viol = viol; B(i,j).tSol = o.tSolidAll;
            end
        end
        save(f, 'B'); say('IHTC done');
      case 'ENV'
        f = fullfile(rd,'S8_envelope.mat'); if isfile(f), continue, end
        say('ENV start'); rg = {'fillet','thick','thin'}; o0 = C1.passive; E = struct([]);
        for q = 1:3
            m = C1.reg.(rg{q});
            for mode = 1:2          % 1 finest (one-sided upper limit at 0.5x), 2 coarsest (target 1.5x)
                for pc = [true false]
                    tgt.name = sprintf('ENV_%s_%d_%d', rg{q}, mode, pc);
                    tgt.lam = nan(size(o0.sdas)); tgt.lam(m) = o0.sdas(m)*(mode==1)*0.5 + o0.sdas(m)*(mode==2)*1.5;
                    tgt.w = zeros(size(o0.sdas)); tgt.w(m) = 1;
                    opt = struct('oneSided', mode==1, 'maxIter', 10, 'tag', '_ENV', 'mu', 1e3*pc);
                    res = inverse_design(tgt, 1, opt);
                    k = numel(E) + 1; E(k).region = rg{q}; E(k).mode = mode; E(k).pore = pc;
                    E(k).sdas = res.Q.region.(rg{q}).sdas; E(k).sdas0 = mean(o0.sdas(m),'omitnan');
                    E(k).viol = res.viol; E(k).Eact = res.Eact_kJ; E(k).u = res.u;
                    save(f, 'E');
                end
            end
        end
        say('ENV done');
    end
  catch err
    say(sprintf('%s FAILED: %s (%s:%d)', stages{s}, err.message, err.stack(1).name, err.stack(1).line));
  end
end
end

function logline(f, m)
fid = fopen(f, 'a'); fprintf(fid, '%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid);
end
