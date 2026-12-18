%FINAL_A2 Standalone deadline run (matlab -batch): hybrid knuckle -> riserless GA -> cycle-aware.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = 'C:\Users\yoges\Documents\MECE670_ActiveMold\studies';
addpath(here); addpath(fullfile(here,'..','src')); cd(here);
c = parcluster('Processes'); c.NumWorkers = 6;
try, delete(gcp('nocreate')); catch, end
parpool(c, 3);
run_s7({'KNUH'});
s9_cycle_riserless({'RLG'});
s9_cycle_riserless({'CYC'});
delete(gcp('nocreate'));
