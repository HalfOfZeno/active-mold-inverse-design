function txt = run_script(p)
%RUN_SCRIPT Run a script file on a parallel worker and return its command-window text.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
txt = evalc('run(p)');
end
