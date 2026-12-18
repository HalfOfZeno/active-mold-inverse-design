%BUILD_MEX2 Compile cast_kernel2.m (face-list kernel) to C with MATLAB Coder.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
here = fileparts(mfilename('fullpath')); cd(here);
P = default_params(); R = prepare_run(P);
vc  = coder.typeof(0,        [Inf 1]);
vci = coder.typeof(int32(0), [Inf 1]);
vm  = coder.typeof(0,        [Inf Inf]);
vr  = coder.typeof(0,        [1 Inf]);
nbT = coder.typeof(int32(0), [Inf 4]);
parT = coder.typeof(R.par);
cfg = coder.config('mex');
cfg.IntegrityChecks = false; cfg.ResponsivenessChecks = false;
cfg.ExtrinsicCalls = false; cfg.GenerateReport = false;
codegen cast_kernel2 -config cfg -o cast_kernel2_mex -args ...
    {vc, 0, vc, vc, vc, parT, vci, vci, vc, vci, vci, vci, vci, vci, vc, vci, vc, vci, vci, vc, nbT, vr, vm, vci}
fprintf('MEX built: %s\n', which('cast_kernel2_mex'));
