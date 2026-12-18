function run_s7(stages, pop, gen)
%RUN_S7 Hybrid-design and heat-soak pipeline (submit with 'Pool', 4 after the L2 GA):
%   'SCREEN'  S7a passive-lever factorial (s7_screen)
%   'REG'     S5r inter-shot regulation for passive / L1 knee / all-cool (s5_regulation)
%   'HYB'     S7b hybrid GA, Level 1 actuation + coat factors + insert radius (opt_run_hybrid)
%   'HYBMS'   S7c cyclic operation of the hybrid knee, without and with regulation
%   'KNUH'    knuckle with the hybrid passive levers (insert at the root fillet, coat map)
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stages = {'SCREEN','REG','HYB','HYBMS','KNUH'}; end
if nargin < 2, pop = 60; end
if nargin < 3, gen = 30; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); logf = fullfile(rd,'run_s7_log.txt');
say = @(m) logline(logf, m);
for k = 1:numel(stages)
    try
        switch stages{k}
            case 'SCREEN'
                if ~isfile(fullfile(rd,'S7a_screen.mat')), say('S7a screen start'); s7_screen; say('S7a screen done'); end
            case 'REG'
                say('S5r regulation start'); s5_regulation; say('S5r regulation done');
            case 'HYB'
                if ~isfile(fullfile(rd,'S7_HYB_result.mat'))
                    say('S7b hybrid GA start'); opt_run_hybrid(1, pop, gen, 'HYB'); say('S7b hybrid GA done');
                end
            case 'HYBMS'
                f = fullfile(rd,'S7c_hybrid_multishot.mat');
                if ~isfile(f)
                    G = load(fullfile(rd,'S7_HYB_result.mat'));
                    xf = G.x(G.feas,:); ff = G.raw(G.feas,1:2);
                    [ik, xk] = pick_knee(xf, ff); C = G.C;
                    nAct = C.nz*C.nw; P = C.P;
                    P.coat.fillet = xk(nAct+1); P.coat.thin = xk(nAct+2); P.coat.thick = xk(nAct+3);
                    P.ins.on = xk(nAct+4) >= 2e-3; P.ins.r = xk(nAct+4);
                    act = struct('tw', C.tw, 'u', reshape(xk(1:nAct), C.nz, []));
                    MSu = multishot_reg(P, act, struct('nShots',10,'regulate',false));
                    MSr = multishot_reg(P, act, struct('nShots',10,'regulate',true));
                    save(f, 'MSu', 'MSr', 'xk', 'ik', 'P', 'act'); say('S7c hybrid multishot done');
                end
            case 'KNUH'
                f = fullfile(rd,'S3b_inverse_KH_knuckle_req_L2.mat');
                if ~isfile(f)
                    say('knuckle hybrid start'); case_knuckle('hybrid'); say('knuckle hybrid done');
                end
        end
    catch err
        say(sprintf('stage %s FAILED: %s', stages{k}, err.message));
    end
end
say('S7 pipeline end');
end

function logline(f, m)
fid = fopen(f, 'a'); fprintf(fid, '%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid);
end
