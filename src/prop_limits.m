function [lamMax, info] = prop_limits(M, P, req)
%PROP_LIMITS Convert a property-requirement map into an SDAS upper-limit map.
%   Inverts the monotonic A356 SDAS-property relations (shabani2011):
%     UTS = a - b ln(l2)   ->  l2 <= exp((a - UTSmin)/b)
%     El  = e l2^f (f<0)   ->  l2 <= (Elmin/e)^(1/f)
%   req : struct array, one entry per region with fields
%         .region (name of a mask in M.reg), .UTSmin (MPa, or NaN), .Elmin (%, or NaN)
%   Cells in several regions take the most demanding (smallest) limit.
%   lamMax : grid of SDAS upper limits (um), NaN where no requirement applies.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
pr = P.prop;
lamMax = nan(size(M.mat));
info = struct('region',{},'UTSmin',{},'Elmin',{},'lamUTS',{},'lamEl',{},'lamMax',{});
for n = 1:numel(req)
    r = req(n); lu = inf; le = inf;
    if isfield(r,'UTSmin') && ~isnan(r.UTSmin), lu = exp((pr.UTSa - r.UTSmin)/pr.UTSb); end
    if isfield(r,'Elmin')  && ~isnan(r.Elmin),  le = (r.Elmin/pr.Ela)^(1/pr.Elb); end
    lim = min(lu, le);
    m = M.reg.(r.region);
    cur = lamMax(m); cur(isnan(cur)) = inf; lamMax(m) = min(cur, lim);
    info(end+1) = struct('region', r.region, 'UTSmin', r.UTSmin, 'Elmin', r.Elmin, ...
        'lamUTS', lu, 'lamEl', le, 'lamMax', lim); %#ok<AGROW>
end
lamMax(isinf(lamMax)) = NaN;
end
