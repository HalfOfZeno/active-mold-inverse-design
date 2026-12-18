function run_queue()
%RUN_QUEUE Extension studies on one batch job (shared laptop: submit with 'Pool', 2), in
%   priority order. Every stage skips itself if its result file exists.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
s9_cycle_riserless({'RLB'});                 % riserless screening (fast)
run_s7({'SCREEN'});                          % passive-lever factorial
s8_rigor({'IDENT','FEAS','IHTC'});
run_s7({'HYB'}, 48, 25);                     % hybrid GA + Z2 placement
s8_rigor({'ENV'});
run_s7({'HYBMS','KNUH'});
s9_cycle_riserless({'CYC','RLG'});
if ~isfile(fullfile(here,'..','results','S10_PUL_result.mat')), opt_run_pulsed(48, 20, 'PUL'); end
end
