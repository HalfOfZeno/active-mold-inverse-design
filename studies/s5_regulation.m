%S5_REGULATION Heat-soak mitigation: cyclic operation with inter-shot regulation of the
%   mold to the first-shot preheat (multishot_reg) for the passive mold, the L1 knee
%   schedule and all-zone cooling. Saves results/S5r_<name>.mat.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); P = default_params();
K = load(fullfile(rd,'S5_multishot_knee.mat')); knee = K.MS.act;
cases = {'passive', struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2)); ...
         'knee', knee; ...
         'coolall', struct('tw',[-P.tpre 0 P.tmax],'u',[zeros(4,1) -ones(4,1)])};
for k = 1:size(cases,1)
    f = fullfile(rd, sprintf('S5r_%s.mat', cases{k,1}));
    if isfile(f), continue, end
    MS = multishot_reg(P, cases{k,2}, struct('nShots',10)); save(f, 'MS');
end
