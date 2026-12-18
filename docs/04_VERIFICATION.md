# 04 · Verification and Credibility

A simulation-only study is only as good as the evidence that the solver solves its equations correctly. This document lists that evidence, and is equally clear about what has *not* been shown.

Two terms are used carefully here:

- **Verification**: is the code solving the model equations correctly? (Checked against exact solutions and by grid refinement.)
- **Validation**: do the model equations describe the real process? (Needs experiments. Only an indirect benchmark against published data was possible.)

---

## 1. Exact solutions (V1, V1b)

Two solidification problems with known analytical answers were solved on 2, 1 and 0.5 mm grids.

**V1: two-phase Stefan (Neumann) problem for pure aluminium.** A semi-infinite liquid at constant temperature, cooled at one face, freezes with a front at X(t) = 2λ√(α_s t). The constant λ = 0.54037 comes from a transcendental equation (`val_stefan.m` solves it).

**V1b: three-region similarity solution.** An alloy releasing latent heat linearly between 577 and 614 °C gives a solid, a mushy zone and a liquid, with two fronts moving as √t (λ_S = 0.41854, λ_L = 0.52799). This exercises the mushy-zone part of the enthalpy method, which is what matters for A356.

| | 2 mm | 1 mm | 0.5 mm |
|---|---|---|---|
| V1 front error, mean (%) | 0.89 | 0.46 | 0.24 |
| V1 temperature RMS error (K) | 0.431 | 0.108 | 0.037 |
| V1b liquidus / solidus front error (%) | 0.87 / 1.17 | 0.30 / 0.38 | 0.11 / 0.13 |
| V1b temperature RMS error (K) | 0.048 | 0.015 | 0.011 |

The front error halves each time the grid is halved (observed order about 0.95, as expected for the enthalpy method with a staircase front), and the energy balance closes to round-off in every run.

<p align="center"><img src="img/fig_verification.png" width="560" alt="Verification against exact solutions"></p>

## 2. Grid convergence of the casting model (V3)

The real geometry has no exact solution, so the passive and Z2-cooling cases were run on 1, 0.5 and 0.25 mm grids, and the discretization error on the production 1 mm grid was estimated with the **Grid Convergence Index** (Roache, 1994; Celik et al., 2008). With three grids at refinement ratio r = 2, the observed order is

$$p = \frac{\ln\left|(f_3 - f_2)/(f_2 - f_1)\right|}{\ln r}$$

and the GCI on the fine grid is F_s |ε|/(r^p − 1), with safety factor F_s = 1.25 (3 when p is outside 0.5 to 2).

| Quantity | 1 mm | 0.5 mm | 0.25 mm | p | GCI on 1 mm (%) |
|---|---|---|---|---|---|
| Fillet mean t_f (s) | 39.09 | 39.22 | 39.29 | 1.03 | 0.8 |
| Thick mean t_f (s) | 83.63 | 83.74 | 83.81 | 0.78 | 0.4 |
| Thin mean t_f (s) | 18.34 | 18.50 | 18.59 | 0.93 | 2.3 |
| Last cell solid (s) | 154.39 | 154.47 | 154.52 | 0.78 | 0.2 |
| Part pore index (%) | 0.0157 | 0.0156 | 0.0155 | 1.42 | 2.0 |
| Change in pore index, Z2 cooling (%) | 0.0063 | 0.0067 | 0.0066 | osc. | 10.8 |
| Fillet CSC | 0.308 | 0.307 | 0.306 | 0.32 | 5.0 |

Solidification times are accurate to a few percent on the 1 mm grid. The porosity *change* under cooling is the least converged quantity (GCI 10.8 %), about the size of the 10 % constraint tolerance, but far smaller than the 30 to 65 % increases that make the cooling baselines infeasible, so the feasibility conclusions are safe.

**Lesson from an earlier version.** In the first version of the model, the eutectic froze on a flat plateau and the hot-tearing and pore metrics changed with the grid. An internal review caught this, and the freezing path was rebuilt with a finite end of freezing (see [Theory §2](01_THEORY.md#2-how-the-alloy-freezes)). The table above is from the rebuilt model.

## 3. Kernel equivalence

Every compiled kernel reproduces its predecessor to a relative difference of at most 1e-13 with the new features off, and repeated runs are bit-identical (see [Numerics §6](02_NUMERICS.md#6-making-it-fast-the-kernel-chain)). The final verification run recorded energy closure of about 6e-13 for the passive case and 1e-15 for the knee schedule.

## 4. Benchmark against published SDAS

The passive SDAS predicted here (27.3 µm thin, 35.0 µm fillet, 45.4 µm thick) falls inside the ranges measured for A356 in metallic molds:

| Source | Mold | Measured SDAS (µm) |
|---|---|---|
| Fernández-Calvo et al. (2018) | Die at 350 °C | 22.9 to 42.6 |
| Colombo et al. (2017) | Steel mold at 200 °C | 31.5 |
| Vergnano et al. (2022) | Gravity die at 250 °C | 32.9 to 34.5 |
| Radkovský et al. (2023) | Uncoated mold at 300 °C | 24.4 |

The 57.5 µm predicted for a 400 °C mold is above all of these and is treated as an extrapolation.

## 5. What is not validated

- **No quantitative validation against a measured casting.** No open dataset was found with the mold dimensions, thermocouple positions and interface coefficient needed to reproduce an experiment.
- **The interface coefficient** comes from the literature, not from this die. It dominates the uncertainty (Sobol S_T = 0.60 for fillet SDAS). Relative design conclusions survive halving or doubling it; absolute SDAS values do not.
- **Physics left out:** filling, melt convection, shrinkage flow, air-gap mechanics, die spray, 3D end effects (only approximated as a heat loss). A 3D ANSYS Fluent cross-check was set up but not run.
- **Porosity** is a relative risk index, because the Carlson-Beckermann fit was calibrated on a different freezing path.

The natural next step is a single instrumented trial die: thermocouples at the Z1, Z3 and Z4 standoffs to fit the interface coefficient, and metallographic sections at the locations picked out by the identifiability modes to calibrate SDAS.
