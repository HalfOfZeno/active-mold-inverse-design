function run_s8_all()
%RUN_S8_ALL Queue of the extension studies on one Pool-4 batch job, in priority order.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
s8_rigor({'IDENT','FEAS','IHTC'});
run_s7({'HYB'});                    % hybrid GA incl. Z2 placement (plate)
s9_cycle_riserless({'RLB'});
s8_rigor({'ENV'});
run_s7({'HYBMS','KNUH'});
s9_cycle_riserless({'CYC','RLG'});
end
