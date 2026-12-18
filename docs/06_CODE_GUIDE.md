# 06 · Code Guide

This guide explains how to run the code and where everything lives. The repository has all the MATLAB code written for the project. The code is a 2D enthalpy finite-volume solver for an A356 casting in an H13 permanent mold with four heating and cooling channels. The studies, the optimization and every figure in the paper are built on top of it. All the code was written for this project; no commercial casting software was used.

## Requirements

- MATLAB R2026a (older releases should work, but I have only tested R2026a)
- Optimization Toolbox (`lsqnonlin`, inverse solver)
- Global Optimization Toolbox (`gamultiobj`, NSGA-II Pareto search)
- Parallel Computing Toolbox (optional; the long studies use `parfor` and `batch`)
- MATLAB Coder (optional; compiles the time loop to a MEX file, about 30 times faster)

Without MATLAB Coder, run kernel 5 in plain MATLAB with `cast_run(R, act, 'v5')`. It has the same physics, it is only much slower. If no method is given and no verified MEX file is found, `cast_run` falls back to the older kernel 2, which does not have the kernel 4 and 5 physics, so the paper numbers will not match exactly.

## Folder layout

| Folder | What is inside |
|---|---|
| `src/` | The solver: parameters (`default_params`), geometry (`build_model`, `build_model_knuckle`), enthalpy tables (`make_material`), the time-loop kernels (`cast_kernel` to `cast_kernel5`), the run wrapper (`cast_run`) and post-processing (`postprocess`, `prop_limits`) |
| `validation/` | Verification tests: Neumann solution for pure Al (`val_stefan`), mushy-zone similarity solution (`val_mushy`), grid convergence (`val_grid_2d`) and kernel equivalence tests (`test_kernel*`) |
| `studies/` | Every study in the paper (S1 to S10), the optimization and inverse solvers, the figure scripts and a live demo |

## How to run

1. Open MATLAB in the repository root and add the paths:
   ```matlab
   addpath('src', 'studies', 'validation');
   ```
2. (Optional) Compile the production kernel. Each `build_mex` script compiles one kernel version; the paper results use kernel 5:
   ```matlab
   build_mex5;
   ```
3. Run the verification tests. `val_stefan` and `val_mushy` print the error against the exact solutions. `test_kernel5` checks the compiled kernel and, only if every test passes, writes `src/kernel5_verified.txt`; after that `cast_run` uses the compiled kernel 5 by default:
   ```matlab
   val_stefan; val_mushy; test_kernel5;
   ```
4. Run one casting to check everything works (about 15 s with the MEX kernel):
   ```matlab
   P = default_params();
   R = prepare_run(P);
   act = struct('tw', [-P.tpre 0 P.tmax], 'u', zeros(4,2));   % passive mold, no actuation
   o = cast_run(R, act);
   Q = postprocess(o, R);
   ```
5. For a guided tour, open `studies/demo_live.m` and run it section by section. Change the `root` path in section 0 to where you cloned the repository. (The `final_*` and `viz_extra` scripts also have the original laptop path hard-coded in their first lines; change it the same way before running them.)

All studies save their results as `.mat` files in `results/`. The figure scripts (`make_figures`, `make_figures2`, `make_figures3`) read from that folder and write PDF and PNG figures to `paper/figs/`. The saved results from the paper are included in `results/` (intermediate checkpoint files are left out), so the figures can be regenerated without rerunning the studies.

## Where each paper result comes from

| Paper section | Study | Main files |
|---|---|---|
| Verification (V1, V1b, V3) | exact solutions, grid convergence | `val_stefan`, `val_mushy`, `val_grid_2d` |
| Baselines (S1) | passive, hot mold, all cooling, Z2 cooling | `s1_case` |
| Thermal lag (S2) | standoff vs actuation start time | `s2_case`, `s2_analyse` |
| Pareto search (S3) | NSGA-II, compliance vs energy | `opt_setup`, `opt_objective`, `opt_run`, `pick_knee` |
| Inverse design (S3b) | target SDAS maps | `inverse_design`, `inverse_targets`, `s10_inverse_checks` |
| Uncertainty (S4) | Sobol and Monte Carlo | `sobol_setup`, `sobol_eval`, `sobol_case`, `sobol_analyse`, `sobol_refine` |
| Cyclic production (S5) | heat soak, inter-shot regulation | `multishot`, `multishot_reg`, `s5_regulation` |
| Hybrid design (S7) | die coat, copper insert, channel position | `s7_screen`, `hybrid_model`, `opt_run_hybrid`, `run_s7` |
| Identifiability and envelope (S8) | Jacobian SVD, reachable SDAS range | `s8_rigor` |
| Cycle-aware design and riserless check (S9) | fixed-point design | `s9_cycle_riserless` |
| Knuckle case study | representative part | `build_model_knuckle`, `case_knuckle` |
| Porosity and feeding | Niyama, pore index, feeding paths | `pore_from_fields`, `pore_viol`, `feeding_check` |
| Figures | all paper figures | `make_figures`, `make_figures2`, `make_figures3` |

The `run_*` and `final_*` scripts are the batch pipelines I used to run the long studies overnight on my laptop. Every stage saves a checkpoint, so a stopped run picks up where it left off.

## Notes

- The model parameters (materials, interface coefficient, actuator limits, mold preheat, Niyama settings) are all set in `src/default_params.m`.
- The older kernels (`cast_kernel` to `cast_kernel4`) are kept because the verification chain checks each new kernel against the previous one, bit for bit, with the new options turned off.
- Runtimes on my laptop (6 cores): one casting about 15 s, one inverse solve about 1 h, the Level-1 Pareto search about 5.4 h.

## Pipeline order

The studies were run in this order, and later ones load results from earlier ones:

1. Verification: `val_stefan`, `val_mushy`, `val_grid_2d`, `test_kernel*`
2. Baselines: `s1_case`
3. Thermal lag: `s2_case`, then `s2_analyse`
4. Pareto search (Level 1): `opt_run` (through `run_all_long`)
5. Inverse targets: `inverse_design` with `inverse_targets`
6. Sobol and Monte Carlo: `sobol_setup`, `sobol_case`, `sobol_eval`, `sobol_analyse`, `sobol_refine`
7. Identifiability, envelope, interface band: `s8_rigor` (through `run_s8_all`)
8. Inverse-solver checks: `s10_inverse_checks`
9. Cyclic operation and regulation: `multishot`, `multishot_reg`, `s5_regulation`; cycle-aware design `s9_cycle_riserless`
10. Passive levers and hybrid design: `s7_screen`, `opt_run_hybrid` (through `run_s7`, `run_hyb_r2`)
11. Knuckle: `case_knuckle`
12. Figures: `make_figures`, `make_figures2`, `make_figures3`

## Key data structures

- **`P`** (`default_params`): every model parameter: materials, interface coefficients, actuator limits, preheat, time-window edges, Niyama settings, geometry options (`P.coat`, `P.ins`, `P.geo`).
- **`R`** (`prepare_run`): the built model: material map `mat` (0 empty space and channels, 1 alloy including the riser, 2 H13 mold), cell coordinates, face lists and precomputed conductances, enthalpy lookup tables, region masks.
- **`act`**: a schedule, with `tw` (window edges in s) and `u` (zones × windows, each in [−1, 1]).
- **`o`** (`cast_run`): raw kernel output: crossing times, probe histories, energies, closure.
- **`Q`** (`postprocess`): everything derived: per-cell `tf`, `sdas`, `Ny`, `NyStar`, `pore`, `CSC`, region means, properties, energy, CO₂, cycle time.

## Results folder

| Files | Study |
|---|---|
| `V1_stefan.*`, `V1b_mushy.*`, `V3v2_dx*.mat` | Verification |
| `S1_baselines.mat` | Baselines |
| `S2_thermal_lag.*` | Thermal-lag map |
| `S3_L1_result.mat` | Level-1 Pareto front |
| `S3b_inverse_<target>_L2.mat` | Inverse solutions (T1 fillet, T2 uniform, T3 graded, T4 homogeneous) |
| `S3b_inverse_ENV_*`, `S8_*.mat` | Envelope, identifiability, interface band, feasibility |
| `S3b_inverse_MT_*`, `S3b_inverse_MS*`, `S10_manufactured.mat` | Inverse-solver checks |
| `S4_sobol_knee*.mat` | Sobol and Monte Carlo |
| `S5_multishot_*.mat`, `S5r_*.mat` | Heat soak, regulated multishot |
| `S7a_screen.*`, `S7_HYB_*`, `S7_RL_result.mat`, `S7c_hybrid_multishot.mat` | Passive levers, hybrid design and its cyclic check |
| `S9_*`, `S3b_inverse_CYC*` | Cycle-aware design, riserless screen |
| `K1_*`, `K2_*`, `S3b_inverse_K*` | Knuckle case |
| `RESULTS_SUMMARY.txt`, `*_log.txt` | Plain-text summaries and run logs |
| `VIZ_order.mat` | Data for the solidification-order visualization |
