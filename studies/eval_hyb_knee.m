function eval_hyb_knee(tag)
%EVAL_HYB_KNEE First-shot fields of the knee and of the J1-minimal point of a hybrid front;
%   writes results/S7_<tag>_points.txt and S7_<tag>_points.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results');
H = load(fullfile(rd, sprintf('S7_%s_result.mat', tag))); f = H.feas;
[rs, ix] = sortrows(H.raw(f,:), 2); xs = H.x(f,:); xs = xs(ix,:);
[ik, ~] = pick_knee(xs, rs(:,1:2)); [~, imin] = min(rs(:,1) + 1e-6*rs(:,2));
C = H.C; fid = fopen(fullfile(rd, sprintf('S7_%s_points.txt', tag)), 'w'); pts = struct([]);
for k = [ik imin]
    x = xs(k,:); [R, nAct] = hybrid_model(x, C);
    o = cast_run(R, struct('tw', C.tw, 'u', reshape(x(1:nAct), C.nz, []))); Q = postprocess(o, R); q = Q.region;
    unf = feeding_check(o.tE, R.M);
    fprintf(fid, 'point %d: J1 %.3f E %.1f kJ | levers %s | u %s\n', k, rs(k,1), rs(k,2), mat2str(round(x(nAct+1:end),4)), mat2str(round(x(1:nAct),2)));
    fprintf(fid, '  tsol %.1f tcyc %.0f | sdas fil %.2f thick %.2f thin %.2f | UTS fil %.1f El %.2f | pore part %.4f fil %.4f thin %.4f thick %.4f | CSC fil %.3f thin %.3f | kWh %.4f | Tej %.1f | unfed %.3f | ins %d | yield %.3f\n', ...
        o.tSolidAll, Q.tCycle, q.fillet.sdas, q.thick.sdas, q.thin.sdas, q.fillet.UTS, q.fillet.El, q.part.pore, q.fillet.pore, q.thin.pore, q.thick.pore, ...
        q.fillet.CSC, q.thin.CSC, Q.kWh, Q.Teject_range, unf, any(R.M.ins(:)), Q.yield);
    pts(end+1).x = x; pts(end).J = rs(k,:); pts(end).Q = Q; pts(end).sdas = o.sdas; %#ok<AGROW>
end
fclose(fid); save(fullfile(rd, sprintf('S7_%s_points.mat', tag)), 'pts', 'ik', 'imin');
end
