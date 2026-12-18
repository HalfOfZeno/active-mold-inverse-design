# 02 · Numerical Method

This document describes how the heat-conduction problem is solved, how the mold actuators are represented, and how the code was made fast enough for optimization (tens of thousands of castings).

---

## 1. Governing equation: the enthalpy form

Heat moves by conduction in both the casting and the mold:

$$\rho \frac{\partial H}{\partial t} = \nabla\cdot(k\nabla T) + S$$

The trick for phase change is to solve for **enthalpy** H instead of temperature. Latent heat is then part of the unknown, not a moving boundary that has to be tracked:

$$H(T) = \int c_{p,mix}\,dT + L\,f_l(T), \qquad c_{p,mix} = f_s c_{ps} + f_l c_{pl}$$

The liquid fraction f_l(T) comes from the freezing path described in [Theory §2](01_THEORY.md#2-how-the-alloy-freezes). Conductivity is blended the same way, k = k_s(1 − f_l) + k_l f_l. With this formulation one equation and one fixed grid cover the liquid, the mushy zone, the solid and the mold, and no front tracking is needed (Voller and Prakash, 1987).

### Material properties

| Property | A356 solid | A356 liquid | H13 |
|---|---|---|---|
| ρ (kg/m³) | 2500 | 2500 | 7800 |
| k (W/m K) | 150 | 66 | 28.5 |
| c_p (J/kg K) | 960 | 1160 | 510 |
| L (kJ/kg) | 425 | | |

Density is held constant (assumption A3); shrinkage is represented only through the Niyama porosity index.

## 2. Spatial discretization

The domain is a 2D plane section on a **uniform 1 mm Cartesian grid**, 75 × 160 = 12 000 cells, of which 2 885 are alloy and 7 671 are mold. Curved boundaries are staircased.

A **cell-centred finite-volume** method (Patankar, 1980) is used. Each cell stores its volumetric enthalpy E = ρH, and the heat flow between neighbouring cells i and j is

$$Q_{ij} = G_{ij}\,(T_j - T_i), \qquad G_{ij} = \left(\frac{1}{2k_i} + \frac{1}{2k_j} + \frac{R_c}{\Delta x}\right)^{-1}$$

The face conductance G is two half-cell resistances in series, plus a contact resistance R_c = 1/h_int on alloy-mold faces (zero elsewhere). This is how the casting-mold interface coefficient enters: as an extra thermal resistance on exactly those faces. Series resistances (rather than averaging k) keep the flux correct across the large conductivity jump between aluminium and steel.

### Boundaries

External faces exchange heat with the surroundings (T∞ = 25 °C) through

$$Q = \Delta x\,\frac{T_\infty - T}{1/h + \Delta x/(2k)}$$

with h = 15 W/m²K natural convection plus linearized radiation (ε = 0.8) on mold faces, and h = 5 W/m²K on the riser and free alloy faces. The 2D section leaves out the two end faces of the 150 mm deep block, so every mold cell also loses 2Δx² h (T∞ − T)/D per unit depth, which is a fair approximation at a Biot number of about 0.1.

## 3. Time integration

The enthalpy is advanced **explicitly**:

$$E_i^{n+1} = E_i^n + \frac{\Delta t}{\Delta x^2}\sum_j Q_{ij}$$

After each update, temperature, liquid fraction and conductivity are recovered from E using a **20 001-point lookup table**, built once by `make_material.m`. This avoids solving a nonlinear equation for T in every cell at every step.

**Stability.** An explicit diffusion scheme in 2D is stable for Δt ≤ Δx²/(4α_max). The code uses 90 % of that limit,

$$\Delta t = 0.9\,\frac{\Delta x^2}{4\alpha_{max}} = 3.6\ \mathrm{ms}$$

where α_max is the largest diffusivity in the domain (solid aluminium). A full run (30 s pre-pour plus solidification) is about 53 000 steps.

**Why explicit?** An implicit scheme would allow larger steps, but every step would need a nonlinear solve with the latent-heat term. The explicit scheme is simple, exactly conservative (energy closes to round-off, about 1e-13) and, once compiled, fast enough: about 15 s per casting.

### Pre-pour window and filling

The simulation starts at t = −30 s with an empty, adiabatic cavity, so the actuators can pre-condition the mold during the open-die dwell. At t = 0 the cavity is filled instantly at 700 °C (assumption A1: filling takes a few seconds, solidification takes minutes).

## 4. What is recorded during the run

The kernel records, for every alloy cell, the times at which it crosses the temperatures needed for post-processing, by linear interpolation within the step:

| Quantity | Crossing used |
|---|---|
| Local solidification time t_f | liquidus 614 °C to solidus 555 °C |
| Niyama Ny | gradient at T_cr = 560.9 °C; cooling rate from crossings of T_cr ± 2 K |
| CSC | f_l = 0.6, 0.1, 0.01 (580.4, 568.9, 558.3 °C) |
| Feeding check | solidus time of every cell |
| Probe histories | five fixed probe points |

The temperature gradient for Niyama uses a **fixed 2 mm central-difference stencil**, not the grid spacing, so that the porosity index does not change when the grid is refined.

## 5. Actuator model

Each of the four channels (6 × 6 mm, 10 mm standoff) is driven by a variable u ∈ [−1, 1] in each time window:

- **Heating (u > 0):** a heat flux u · q_max with q_max = 300 kW/m² (30 W/cm², within cartridge-heater ratings) on the channel faces. A **thermostat** scales the flux down as the bore wall approaches 550 °C, below the tempering range of H13, so the steel is never damaged.
- **Cooling (u < 0):** coolant convection with h = |u| · 5000 W/m²K to 25 °C. Subcooled boiling is ignored, so cooling is if anything underestimated.

In hardware each zone would be a cartridge-heater bore and a coolant bore side by side, or a single thermal-oil circuit.

**Time windows.** Two resolutions are used:

| Level | Windows (s) | Variables |
|---|---|---|
| Level 1 | [−30, 0], [0, end] | 4 zones × 2 = 8 |
| Level 2 | [−30, 0], [0, 15], [15, 40], [40, 80], [80, end] | 4 zones × 5 = 20 |

### Energy accounting

$$E_{act} = \left(\frac{Q_{heat}}{\eta_h} + \frac{Q_{rem}}{\mathrm{COP}}\right) D$$

with heater efficiency η_h = 0.9, chiller COP = 3 and plate depth D = 0.15 m. Q_heat is the heat delivered by heaters and Q_rem the heat removed by coolant, both integrated over the run.

## 6. Making it fast: the kernel chain

Optimization needs thousands of runs, so the time loop is compiled to C with **MATLAB Coder**. The uncompiled loop takes about 463 s per casting; the compiled kernel about 15 s, a speed-up of roughly 30×.

Compiled code is easy to get subtly wrong, so the project uses a **chain of verified kernels**. Each new kernel adds features but must reproduce its predecessor to round-off (relative difference ≤ 1e-13) with the new features switched off, before it is used for any result:

| Kernel | Adds | Test |
|---|---|---|
| `cast_solve` | Vectorized reference solver, checked against exact solutions | `val_stefan`, `val_mushy` |
| `cast_kernel` | Scalar-loop form that MATLAB Coder can compile | `test_kernel` |
| `cast_kernel2` | Face-list storage with precomputed constant conductances (exact speed-ups, no approximation) | used through kernel 3 |
| `cast_kernel3` | Liquid-fraction crossing recorders for CSC; open-die heat loss for multi-shot runs | `test_kernel3` |
| `cast_kernel4` | Radiation at local temperature, end-face loss, heater thermostat, 2 mm Niyama stencil | `test_kernel4` |
| `cast_kernel5` | Per-cell mold properties (copper insert), per-face die-coat factors | `test_kernel5` |

`test_kernel5` writes `src/kernel5_verified.txt` only if every test passes, and `cast_run` uses the compiled kernel 5 by default only when that file exists. The paper results all use kernel 5.

## 7. Post-processing

`postprocess.m` turns the recorded crossing times into:

- SDAS λ₂ = 10.4 t_f^(1/3) and the tensile properties for every alloy cell
- Niyama, dimensionless Niyama and the pore index g_p (Carlson-Beckermann fit)
- CSC
- Region means over the fillet (cells within 8 mm of the re-entrant corner), thick section, thin section and the whole part (riser excluded)
- Energy, CO₂, cycle time (30 s dwell + time to last solid + 5 s ejection), remelting energy of the returns and casting yield

The feeding-connectivity check (`feeding_check.m`) computes, for each cell, the largest minimum solidification time along any path from the feeder (a widest-path problem solved by repeated relaxation). A cell whose value is below its own solidus time has been cut off before it finished freezing, and counts as unfed.

## 8. Cyclic operation

For production, shots are simulated back to back: pour, solidification, ejection, then a 30 s open-die dwell in which the cavity faces lose heat by convection (h = 10 W/m²K) and radiation. The mold field at ejection is carried into the next shot. Shots repeat until the mean mold temperature at shot start changes by less than 1 K (periodic state). Die spray is not modelled.

**Inter-shot regulation** (`multishot_reg.m`) adds a recovery phase: each zone runs a bang-bang controller on the mean temperature of the mold cells within 10 mm of the cavity, updated every 2 s, with a ±3 K band around the 300 °C setpoint and a 120 s cap. The recovery time and energy are added to the shot.
