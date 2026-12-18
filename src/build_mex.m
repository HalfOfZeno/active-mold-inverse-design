%BUILD_MEX Compile cast_kernel.m to C (MEX) with MATLAB Coder.
%   Requires a supported C compiler (e.g. MinGW-w64 add-on): run `mex -setup C`.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath'));
cd(here);
P = default_params();
R = prepare_run(P);
act0 = struct('tw',[-P.tpre 0 P.tmax],'u',zeros(4,2));

vm  = coder.typeof(0,     [Inf Inf]);
vmi = coder.typeof(int32(0),[Inf Inf]);
v3  = coder.typeof(0,     [Inf Inf Inf]);
vc  = coder.typeof(0,     [Inf 1]);
vr  = coder.typeof(0,     [1 Inf]);
vpi = coder.typeof(int32(0),[Inf 1]);
parT = coder.typeof(R.par);

cfg = coder.config('mex');
cfg.IntegrityChecks = false;          % no bounds checks in the hot loop
cfg.ResponsivenessChecks = false;     % no Ctrl-C polling
cfg.ExtrinsicCalls = false;
cfg.GenerateReport = false;

codegen cast_kernel -config cfg -o cast_kernel_mex ...
    -args {vm, vmi, vm, vm, v3, vm, vm, vm, vc, vc, parT, vr, vm, vpi}
fprintf('MEX built: %s\n', which('cast_kernel_mex'));
