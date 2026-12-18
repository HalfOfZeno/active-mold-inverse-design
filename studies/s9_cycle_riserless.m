function s9_cycle_riserless(stages)
%S9_CYCLE_RISERLESS (submit with 'Pool', 4)
%   'CYC' cycle-aware inverse design (fixed point): solve target T1 (fillet 10 % finer) at
%         Level 1 from the periodic start state of the unregulated mold, re-compute the periodic
%         state for the new schedule, repeat (3 iterations); compares with regulation (S5r).
%   'RLB' riserless screening: riser replaced by a 10 mm gate with a heater (Z5) beside it;
%         passive, gate heating, gate heating + Z2 cooling, + hybrid passive levers.
%   'RLG' riserless hybrid GA (actuation of 5 zones + passive levers + Z2 placement).
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 1, stages = {'RLB','CYC','RLG'}; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','src'));
rd = fullfile(here,'..','results'); logf = fullfile(rd,'s9_log.txt');
say = @(m) logline(logf, m); P = default_params();
for s = 1:numel(stages)
  try
    switch stages{s}
      case 'CYC'
        f = fullfile(rd,'S9_cycle_aware.mat'); if isfile(f), continue, end
        say('CYC start'); C1 = opt_setup(P, 1); T = inverse_targets(C1); tgt = T(1);   % fillet target
        act0 = struct('tw', C1.tw, 'u', zeros(4,2));
        MS = multishot_reg(P, act0, struct('nShots',10,'regulate',false));
        Es = MS.Estart; it = struct([]); u0 = [];
        for k = 1:2
            opt = struct('maxIter', 8, 'tag', sprintf('_CYC%d',k), 'Einit', Es);
            if ~isempty(u0), opt.u0 = u0; end
            res = inverse_design(tgt, 1, opt);
            act = struct('tw', res.tw, 'u', res.u);
            MSk = multishot_reg(P, act, struct('nShots',10,'regulate',false));
            it(k).u = res.u; it(k).reachable = res.reachable; it(k).rms = res.rmsRelErr;
            it(k).Eact = res.Eact_kJ; it(k).viol = res.viol; it(k).MS = MSk.T;
            it(k).dEs = mean(abs(MSk.Estart - Es)); Es = MSk.Estart; u0 = res.u(:)';
            save(f, 'it', 'MS'); say(sprintf('CYC iteration %d: reach %.2f, last-shot fillet SDAS %.1f', k, res.reachable, MSk.T.sdas_fillet(end)));
        end
        % first-shot design for comparison: T1 L1 from the uniform preheat, run in cycles
        res1 = inverse_design(tgt, 1, struct('maxIter', 8, 'tag', '_CYC0'));
        MS1 = multishot_reg(P, struct('tw', res1.tw, 'u', res1.u), struct('nShots',10,'regulate',false));
        MS1r = multishot_reg(P, struct('tw', res1.tw, 'u', res1.u), struct('nShots',10,'regulate',true));
        save(f, 'it', 'MS', 'res1', 'MS1', 'MS1r'); say('CYC done');
      case 'RLB'
        f = fullfile(rd,'S9_riserless_screen.mat'); if isfile(f), continue, end
        say('RLB start'); Pr = P; Pr.geo.riserless = true; R = prepare_run(Pr); C1 = opt_setup(P, 1);
        Rb = prepare_run(P); ob = cast_run(Rb, struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2)));
        unfedRiser = feeding_check(ob.tE, Rb.M); Qb = postprocess(ob, Rb);   % risered passive reference
        tw = [-P.tpre 0 P.tmax];
        cases = {'passive', zeros(5,2); 'gateHeat', [zeros(4,2); 1 1]; ...
                 'gateHeat+Z2cool', [0 0; 0 -1; 0 0; 0 0; 1 1]; ...
                 'gateHeat+Z3Z4cool', [0 0; 0 0; 0 -1; 0 -1; 1 1]};     % thin-end chilling: directional to gate
        Pl = Pr; Pl.ins.on = true; Pl.coat = struct('fillet',2,'thin',0.5,'thick',1,'riser',0.5); Rl = prepare_run(Pl);
        rows = {};
        for k = 1:size(cases,1)
            for lev = 0:1
                RR = R; if lev, RR = Rl; end
                o = cast_run(RR, struct('tw', tw, 'u', cases{k,2})); Q = postprocess(o, RR); r = Q.region;
                unfed = feeding_check(o.tE, RR.M);
                rows(end+1,:) = {cases{k,1}, lev, unfed, o.tSolidAll, Q.tCycle, r.fillet.sdas, r.thick.sdas, r.thin.sdas, ...
                    r.part.pore, r.thick.pore, r.thin.pore, pore_viol(o, C1), Q.kWh, Q.massRiser, Q.kWhMelt, Q.yield, ...
                    Q.Teject_range, o.complete}; %#ok<AGROW>
            end
        end
        T = cell2table(rows, 'VariableNames', {'act','levers','unfed','tSol','tCycle','sdasFillet','sdasThick','sdasThin', ...
            'porePart','poreThick','poreThin','viol','kWh','massRiser','kWhMelt','yield','TejRange','complete'});
        ref = struct('unfed', unfedRiser, 'yield', Qb.yield, 'kWhMelt', Qb.kWhMelt, 'TejRange', Qb.Teject_range);
        save(f, 'T', 'ref'); writetable(T, fullfile(rd,'S9_riserless_screen.csv')); say('RLB done');
      case 'RLG'
        if ~isfile(fullfile(rd,'S7_RL_result.mat'))
            Pr = P; Pr.geo.riserless = true; say('RLG start');
            opt_run_hybrid(1, 36, 12, 'RL', Pr); say('RLG done');
        end
    end
  catch err
    say(sprintf('%s FAILED: %s (%s:%d)', stages{s}, err.message, err.stack(1).name, err.stack(1).line));
  end
end
end

function logline(f, m)
fid = fopen(f, 'a'); fprintf(fid, '%s  %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), m); fclose(fid);
end
