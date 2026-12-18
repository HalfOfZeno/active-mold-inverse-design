# Inverse Thermal Design of an Actively Tempered Multizone Permanent Mold

**Computing the heating and cooling schedule that gives a prescribed microstructure in A356 aluminium castings**

Yogesh Mata · Department of Mechanical Engineering, Rochester Institute of Technology Dubai · MECE 670 Term Project, Fall 2026

---

## What this project is about

When an aluminium part is cast in a steel (permanent) mold, how fast each region freezes decides its microstructure. A region that freezes slowly grows coarse dendrites. The usual measure is the **secondary dendrite arm spacing (SDAS, λ₂)**, and a coarse SDAS means lower strength, ductility and fatigue life. In a typical part the coarsest structure ends up at the fillet between a thick and a thin wall, which is unfortunately also where the stresses concentrate.

Foundries already put heating and cooling channels in molds, but the channel layout and timing are normally chosen by experience. This project turns the question around:

> Given a map of the properties a part must have, what time-scheduled heating and cooling of the mold zones produces it, without creating shrinkage porosity, and what does it cost in energy?

To answer it, this project builds a custom, verified casting solver in MATLAB and puts multiobjective optimization, an inverse solver, sensitivity analysis and a cyclic production model on top of it.

<p align="center"><img src="docs/img/fig_geometry.png" width="560" alt="Model geometry: stepped plate, riser, H13 mold and four channels Z1 to Z4"></p>

## Main results

| Question | Result |
|---|---|
| **Does timing matter?** | Yes, a lot. Because heat needs time to cross the mold steel, cooling started 30 s *before* the pour shortens fillet solidification by 31 % (10 mm standoff), but cooling started 20 s *after* the pour gives only 15 %. Good schedules act before the metal arrives. |
| **What does optimal active control achieve?** | The Pareto knee schedule removes 62 % of the SDAS-limit exceedance for 0.014 kWh (5.5 g CO₂e) per casting, without raising regional porosity by more than 10 %. It cools the thin-section zones before the pour, not the fillet zone. |
| **Can any SDAS map be reached?** | No. The four zones span only about 10 independent SDAS patterns (Jacobian effective rank 10 of 20). Refining the whole part is easy; making one region different from its neighbours is about seven times harder. |
| **What closes the gap?** | Adding a die-coat map. With a conductive coat on the thin section the casting freezes in the right order, and every SDAS limit of the plate is met within the porosity limit. |
| **Does it work in production?** | Only with control between shots. Without it the die heat-soaks and the fillet coarsens by 36 %. A simple bang-bang regulator between shots keeps every shot at its design (fillet 169 MPa instead of 147 MPa) and raises die output by 42 %. |

<p align="center"><img src="docs/img/fig_regulation.png" width="760" alt="Heat soak and inter-shot regulation over successive shots"></p>

The full write-up is in [`paper/main.pdf`](paper/main.pdf).

## Repository layout

```
.
├── src/            Solver: parameters, geometry, enthalpy tables, time-loop kernels, post-processing
├── validation/     Verification against exact solutions, grid convergence, kernel equivalence tests
├── studies/        Every study in the paper (S1 to S10, knuckle), optimizers, figure scripts, live demo
├── results/        Saved results (.mat, .csv, logs) used for every number and figure in the paper
├── paper/          LaTeX source, bibliography, figures (all MATLAB output) and the compiled PDF
└── docs/           Detailed notes: theory, numerics, optimization, verification, studies, code guide
```

## Documentation

The `docs/` folder explains the work in more depth than the paper has room for:

| Document | Contents |
|---|---|
| [01 Theory](docs/01_THEORY.md) | Solidification of A356, SDAS and its link to properties, porosity (Niyama), hot tearing, interface heat transfer, and why mold thermal lag controls everything |
| [02 Numerical method](docs/02_NUMERICS.md) | Enthalpy formulation, finite-volume discretization, stability, actuator model, energy accounting, the compiled kernel chain |
| [03 Optimization and inverse design](docs/03_OPTIMIZATION_AND_INVERSE.md) | NSGA-II Pareto search, knee point, regularized inverse solver, reachability, identifiability (SVD), Sobol sensitivity |
| [04 Verification](docs/04_VERIFICATION.md) | Exact-solution tests, grid convergence index, literature benchmark, and what is *not* validated |
| [05 Studies and results](docs/05_STUDIES_AND_RESULTS.md) | Every study (S1 to S10, knuckle), what it asks, how it was run, what it found, and which result file holds it |
| [06 Code guide](docs/06_CODE_GUIDE.md) | How to run the code, file-by-file map, data structures, runtimes |

## Quick start

Requires MATLAB (tested on R2026a). Optimization Toolbox and Global Optimization Toolbox are needed for the optimizers; MATLAB Coder and Parallel Computing Toolbox are optional but make it much faster.

```matlab
addpath('src', 'studies', 'validation');

% optional: compile the production kernel (about 30x faster), then verify it
build_mex5;  test_kernel5;

% verification against exact solutions
val_stefan;  val_mushy;

% one passive casting (about 15 s with the compiled kernel)
P   = default_params();
R   = prepare_run(P);
act = struct('tw', [-P.tpre 0 P.tmax], 'u', zeros(4,2));
o   = cast_run(R, act);
Q   = postprocess(o, R);
```

Expected output for the passive run: last cell solid at 154.4 s, energy closure around 1e-13. The figure scripts read from `results/`, so the paper figures can be regenerated without rerunning the studies:

```matlab
make_figures(); make_figures2(); make_figures3();   % writes to paper/figs/
```

See the [code guide](docs/06_CODE_GUIDE.md) for the full pipeline.

## Model in one paragraph

A 2D section of an A356 (Al-7Si-0.3Mg) stepped plate with a riser sits in an H13 tool-steel mold with four 6 × 6 mm channels (Z1 to Z4). Heat conduction in casting and mold is solved with an explicit, cell-centred finite-volume enthalpy method on a 1 mm grid (75 × 160 cells, Δt = 3.6 ms). The alloy follows a Scheil path to the eutectic and then a finite end of freezing down to 555 °C. The casting-mold interface coefficient falls from 2500 to 800 W/m²K as the surface solidifies. Each channel can heat (up to 300 kW/m², thermostat at 550 °C) or cool (up to h = 5000 W/m²K), with a schedule that starts 30 s before the pour. From the temperature history the code computes solidification time, SDAS, tensile properties, the dimensionless Niyama porosity index, the Clyne-Davies hot-tearing coefficient, a feeding-connectivity check, energy, CO₂ and cycle time.

## Scope and limitations

- **2D, conduction only.** Filling, melt convection, shrinkage flow and air-gap mechanics are not modelled. Porosity is a relative risk index, not a predicted pore volume.
- **Not experimentally validated.** The solver is verified (exact solutions, grid convergence) and the passive SDAS falls inside published ranges, but no instrumented-die data were available for this geometry. The interface coefficient is the least certain input and dominates the uncertainty.
- **Absolute SDAS is uncertain by up to about 30 %** because published SDAS correlations disagree. Design targets are therefore written relative to the passive mold, where this constant cancels.
- A 3D ANSYS Fluent cross-check was set up but not run within the project.

## A note on how this was made

The research question, scope decisions, study design choices, all simulation runs (on my own laptop) and the checking of results are my own work. I used an AI assistant (Claude, Anthropic) to help implement the simulation code, draft the paper and write this documentation, and my professor was aware of this. Every reference in the paper was checked against its publisher's record.

## Citation

If you use this work, please cite:

> Y. Mata, "Inverse thermal design of an actively tempered multizone permanent mold for prescribed microstructure limits in A356 castings," MECE 670 Term Project, Rochester Institute of Technology Dubai, 2026.
