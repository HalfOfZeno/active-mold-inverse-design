function final_A()
%FINAL_A Deadline run, pool job: hybrid knuckle (resumes from checkpoint), then riserless GA.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
run_s7({'KNUH'});
s9_cycle_riserless({'RLG'});
end
