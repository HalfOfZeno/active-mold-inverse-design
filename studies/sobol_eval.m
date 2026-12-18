function sobol_eval(tag, maxBatch)
%SOBOL_EVAL Resumable parallel evaluation of the Sobol design (checkpoint per batch).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 2, maxBatch = 60; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
f = fullfile(here,'..','results', sprintf('S4_sobol_%s.mat',tag));
L = load(f); D = L.D;
pool = gcp;
todo = find(~D.done);
while ~isempty(todo)
    idx = todo(1:min(maxBatch, numel(todo)));
    clear F
    for n = 1:numel(idx)
        F(n) = parfeval(pool, @sobol_case, 1, D.runs(idx(n),:), D.act); %#ok<AGROW>
    end
    for n = 1:numel(idx)
        [j, r] = fetchNext(F);
        D.res{idx(j)} = r; D.done(idx(j)) = true;
    end
    save(f, 'D');
    fprintf('%s: %d / %d runs done\n', tag, nnz(D.done), numel(D.done));
    todo = find(~D.done);
end
end
