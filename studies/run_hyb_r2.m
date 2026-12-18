function run_hyb_r2()
%RUN_HYB_R2 S7b': hybrid GA with a second riser at the thin-section end (the S7a screening
%   shows it is the lever that removes the porosity penalty of fillet cooling).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
P = default_params(); P.geo.riser2 = [100 116 8 55]*1e-3;
if ~isfile(fullfile(here,'..','results','S7_HYBR2_result.mat')), opt_run_hybrid(1, 48, 20, 'HYBR2', P); end
end
