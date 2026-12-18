# 03 · Optimization and Inverse Design

The forward solver answers "what microstructure does this schedule give?". This document covers the tools that answer the reverse questions: which schedules are best, which schedule gives a *prescribed* map, what the actuators can and cannot change, and how sensitive the answers are to uncertain inputs.

---

## 1. Design objectives

A schedule **u** (4 zones × number of windows, each in [−1, 1]) is judged on two objectives.

**J₁, SDAS-limit exceedance.** The limit map λ₂,max(x) is the passive SDAS times 0.90 in the fillet and times 1.00 elsewhere, so the design asks for a 10 % finer fillet with no coarsening anywhere else. Only exceedance counts:

$$J_1 = \left[\frac{\sum_x w(x)\,\delta(x)^2}{\sum_x w(x)}\right]^{1/2}, \qquad \delta(x) = \max\left(0,\ \lambda_2(x) - \lambda_{2,\max}(x)\right)$$

with weight w = 3 in the fillet and 1 elsewhere. J₁ is in µm; J₁ = 0 means every cell meets its limit.

**J₂, actuation energy** E_act per casting (kJ).

**Porosity constraint.** The region-averaged pore index of the part, fillet, thin and thick sections may rise at most 10 % above passive:

$$\bar g_{p,r}(\mathbf u) \le 1.10\ \bar g_{p,r}^{\,0} \quad \forall r$$

The total relative violation v, times 10³, is added to both objectives as a penalty, so any infeasible schedule is dominated by the (feasible) passive one. Only feasible points of the final front are kept.

## 2. Multiobjective search: NSGA-II

The two objectives conflict (more refinement costs more energy), so there is no single best schedule but a **Pareto front** of schedules where neither objective can improve without the other getting worse.

The front is found with MATLAB's `gamultiobj`, a controlled-elitist version of **NSGA-II** (Deb et al., 2002). In short, a population of schedules is evolved by selection, crossover and mutation; at each generation the population is sorted into non-dominated fronts, and within a front, points in crowded regions are penalized so the front stays spread out. The search is seeded with the passive, all-cooling and Z2-cooling schedules.

Level-1 search: 8 variables, 60 individuals, 40 generations, about 5.4 h on four parallel workers. Checkpoints are saved every generation, so a stopped run resumes where it left off.

**Knee point.** The chosen design is the knee of the front: after both objectives are normalized to [0, 1], it is the point with the largest normal distance from the straight line joining the two extreme solutions (`pick_knee.m`). Past the knee, each extra kJ buys much less refinement.

<p align="center"><img src="img/fig_pareto.png" width="560" alt="Pareto front and knee schedule"></p>

## 3. Inverse microstructure solver

The optimizer says how far a limit map can be improved for a given energy. The **inverse solver** answers the more direct design question: *which schedule produces this SDAS map?* It solves a bounded, regularized nonlinear least-squares problem:

$$\min_{\mathbf u\in[-1,1]^n}\ \sum_{x\in\Omega_t} w(x)\left[\frac{\lambda_2(x;\mathbf u) - \lambda_2^*(x)}{\lambda_2^*(x)}\right]^2 + \gamma\|\mathbf u\|^2 + \mu\,v(\mathbf u)^2$$

Term by term:

- **Relative misfit.** Because the error is relative, the uncertain SDAS constant K₂ cancels.
- **Tikhonov regularization** γ‖u‖² with γ = 1e-3. Inverse heat-conduction problems are **ill-posed**: very different boundary actions can give nearly the same interior field, because diffusion smooths everything. Without regularization the solver can wander to extreme, meaningless schedules. The penalty picks the least-effort schedule among those that fit equally well.
- **Porosity penalty** μ v² with μ = 1e3, so porosity violations cost about as much as misfit.

It is solved with the **trust-region-reflective** algorithm (`lsqnonlin`), which handles the box bounds directly. The Jacobian is built by forward differences (Δu = 0.05), with the n + 1 forward solves shared across six parallel workers. A Level-2 solve (20 variables) takes about an hour.

**Targets studied** (relative to passive):

| Target | Asks for |
|---|---|
| T1 | Fillet 10 % finer, rest unchanged |
| T2 | Whole part 7 % finer |
| T3 | Fillet 10 % finer, thin unchanged, thick 5 % coarser |
| T4 | One SDAS value across the whole part |

**Property requirements as targets.** A designer gives minimum strength and elongation per region; these are converted to SDAS ceilings exactly (see [Theory §3](01_THEORY.md#3-dendrite-arm-spacing-and-mechanical-properties)) and passed in one-sided form, so only exceedance is penalized.

**Reachability.** The solver reports the share of target cells that end within ±2 % of their target. Because trust-region is a local method and the objective has kinks (thermostat, one-sided residual, penalty), this is a lower bound. A target is only called "not reachable" when the identifiability analysis also explains why.

**Checking the solver itself (S10).** In a *manufactured-target* test, the solver is given the SDAS map produced by a known random schedule u*. It recovers the map in every cell to within 2 % (RMS 0.03 %), even though the schedule it finds differs from u* by 77 %. This confirms the solver works, and it also shows the ill-posedness directly: many schedules give the same map.

## 4. Reachability envelope

Before any design, a useful question is: *what can the channels do at all?* For each region, the inverse solver is run at Level 1 to push the mean SDAS as fine as possible and as coarse as possible, with and without the porosity constraint. The result is an envelope that tells a designer which requirements are even attainable, before spending hours on an optimization.

## 5. Identifiability: how many independent patterns?

The Jacobian J of the relative cell SDAS with respect to the 20 Level-2 variables (evaluated at the knee) describes, to first order, every SDAS change the actuators can make. Its **singular value decomposition**

$$J = U\,\Sigma\,V^T$$

separates this into independent patterns: each column of U is a spatial SDAS pattern, the matching column of V is the combination of zone actions that produces it, and the singular value σ_i says how strongly. Patterns with σ_i below 1 % of σ₁ are effectively unreachable.

Result: **effective rank 10** of 20, with singular values below 5 % of the largest from the sixth onward. For the three region means, the singular values are 0.121, 0.055 and 0.018, so **a common change of all regions is about seven times easier than the weakest contrast between them**. That is why uniform refinement (T2) is reached, fillet-only and graded targets (T1, T3) only partly, and the homogeneous target (T4) not at all.

The leading patterns:

1. Common refinement, driven by pre-pour Z1
2. Thick-thin contrast, driven by pre-pour Z3 and Z4 against Z1
3. A pattern in the upper thick core, driven by Z2 and Z3 between 15 and 40 s

The fillet has no pattern of its own; it moves with the thin section. Windows after 80 s have no effect at all, and the thin section only responds before about 18 s because it is solid after that.

<p align="center"><img src="img/fig_modes.png" width="420" alt="Leading SDAS modes from the SVD"></p>

## 6. Global sensitivity: Sobol indices

Nine uncertain inputs are varied uniformly:

| Input | Range |
|---|---|
| h_liq, h_sol (interface) | ±30 % |
| k_s, k_l, k_H13 | ±10 % |
| Latent heat L | 389 to 425 kJ/kg |
| Pour temperature | 680 to 720 °C |
| Initial mold temperature | 280 to 320 °C |
| SDAS constant K₂ | 9.3 to 13.3 µm s^(-1/3) |

**Variance-based (Sobol) sensitivity** splits the output variance V into shares caused by each input. The first-order index S_i is the share from input i alone; the total index S_Ti includes all of its interactions. They are estimated with the Saltelli/Jansen design: two N × 9 sample matrices A and B from a scrambled Sobol sequence, and for each input a matrix A_B^(i) equal to A with column i taken from B:

$$S_i = \frac{\overline{f(B)\,[f(A_B^{(i)}) - f(A)]}}{V}, \qquad S_{Ti} = \frac{\overline{[f(A) - f(A_B^{(i)})]^2}}{2V}$$

with 95 % intervals from 500 bootstrap resamples. K₂ enters only after the thermal solution, so its runs reuse those of A. The same A and B runs double as a Monte Carlo sample of the knee schedule.

**What it showed.** K₂ explains 89 % of the fillet-SDAS variance, but it affects every schedule equally and cancels in relative targets. Of the thermal variance, the solid-stage interface coefficient dominates (S_T = 0.60), followed by the initial mold temperature (0.23) and the liquid-stage coefficient (0.13); the conductivities barely matter. So the most valuable measurements for a real die are the interface coefficient and the preheat. Halving or doubling both interface coefficients shifts absolute SDAS by about +20 % and −13 %, but the knee still refines the fillet by 6 % relative to passive: relative design decisions are robust; absolute predictions need a measured coefficient.

## 7. Hybrid design: adding passive levers

Three passive levers are optimized together with the Level-1 actuation:

1. **Die-coat map:** the interface coefficient of each region is multiplied by c_r ∈ [0.3, 2] (thicker insulating coat below 1, thin conductive coat above 1)
2. **Copper-alloy insert** (k = 208 W/m K) within a radius of up to 15 mm of the fillet
3. **Position of Z2:** standoff 4 to 14 mm, angle ±30°, rejecting bores with less than 3 mm of steel

The optimizer did not pick what one might expect. It made the thin-section coat *more* conductive, dropped the insert and left Z2 in place. A conductive thin-section coat makes the thin end freeze first, which strengthens directional solidification toward the fillet and riser; the fillet is then refined by pre-pour cooling while Z2 heats slightly to keep the feed path open. The feeding constraint is met by putting solidification in the right order, and the cheapest way to set that order is the die coat. (A conductive coat on a thin section needs a filling check for misruns before use.)
