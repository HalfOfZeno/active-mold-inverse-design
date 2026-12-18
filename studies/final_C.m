%FINAL_C Resume after the RAM pause (matlab -batch): riserless GA if unfinished,
%   inverse-solver checks (manufactured target, T1 multistart), cycle-aware design,
%   then the remaining multistarts. Every stage resumes from its checkpoint.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = 'C:\Users\yoges\Documents\MECE670_ActiveMold\studies';
addpath(here); addpath(fullfile(here,'..','src')); cd(here);
c = parcluster('Processes'); c.NumWorkers = 6;
try, delete(gcp('nocreate')); catch, end
parpool(c, 5);
s9_cycle_riserless({'RLG'});
s10_inverse_checks({'MT','MS1'});
s9_cycle_riserless({'CYC'});
s10_inverse_checks({'MS2','KMS1'});
delete(gcp('nocreate'));
