function final_B()
%FINAL_B Deadline run, single worker: hybrid knee in cyclic operation, then cycle-aware design.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
run_s7({'HYBMS'});
s9_cycle_riserless({'CYC'});
end
