function [k, xk, fk] = pick_knee(x, fval)
%PICK_KNEE Knee point of a 2-objective Pareto front: the point with the largest
%   normal distance from the straight line joining the two extreme solutions,
%   after normalising both objectives to [0,1].
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
f = (fval - min(fval)) ./ max(max(fval) - min(fval), eps);
[~, i1] = min(f(:,1)); [~, i2] = min(f(:,2));
a = f(i1,:); b = f(i2,:); d = b - a;
if norm(d) < eps, k = i1; else
    dist = abs(d(1)*(a(2)-f(:,2)) - d(2)*(a(1)-f(:,1)))/norm(d);
    [~, k] = max(dist);
end
xk = x(k,:); fk = fval(k,:);
end
