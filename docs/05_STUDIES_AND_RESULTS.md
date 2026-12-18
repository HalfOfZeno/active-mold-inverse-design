# 05 · Studies and Results

The work is organized as a sequence of studies. Each one asks a single question, and later studies build on the earlier ones. This document goes through them in order: what was asked, how it was run, what came out, and where the data is.

The paper groups the findings under five research questions:

| | Research question | Answered by |
|---|---|---|
| RQ1 | How much can active tempering refine a casting's microstructure, and at what energy? | S1, S3 |
| RQ2 | How much does the mold's thermal lag limit when actuation can act? | S2 |
| RQ3 | Are the optimal schedules robust to uncertain inputs? | S3, S4, S8 |
| RQ4 | Can a prescribed SDAS map, or a property map, be reached? | S3b, S8, S10, knuckle |
| RQ5 | Does the design survive cyclic production? | S5, S7c, S9 |

---

## Geometry

The main test casting is a **stepped plate**: a 60 × 25 mm thick section joined to a 60 × 8 mm thin section through an R5 fillet, fed by a 30 × 30 mm insulated riser. It stands in for the thick-thin junctions found in A356 chassis parts, such as the spoke-rim joint of a wheel or the arm-boss joint of a steering knuckle. Four channels sit 10 mm from the cavity: Z1 below the thick section, Z2 behind the fillet, Z3 below the thin section and Z4 above the tip of the thin section.

---

## S1 · Baselines

**Question.** What do the simple strategies give?

| Strategy | Fillet SDAS (µm) | Fillet UTS (MPa) | Energy (kWh) | Porosity |
|---|---|---|---|---|
| Passive mold at 300 °C | 35.0 | 166 | 0 | reference |
| Hot mold at 400 °C | 46.4 | lower | 0 | (CSC up from 0.31 to 0.55) |
| All four zones cooling from the pour | 30.7 | 170 | 0.083 | thin-section index +30 % ✗ |
| Only Z2 (behind fillet) cooling | 31.9 | | 0.030 | thin-section index +65 % ✗ |

Passive regional SDAS: thin 27.3, fillet 35.0, thick 45.4 µm; the last cell freezes at 154.4 s.

**Finding.** Cooling refines the fillet, but **both cooling baselines break the 10 % porosity limit**. Taking heat out at the fillet steepens the gradient there but flattens it along the thin-section centreline that the fillet feeds, so porosity collects there. This is the trade-off every later design has to handle.

**Data.** `results/S1_baselines.mat` · Figure: `paper/figs/fig_s1_maps.pdf`

---

## S2 · Thermal-lag authority map

**Question.** How much effect does a channel have, depending on how far it is from the cavity and when it starts?

**Method.** Full cooling or full heating of Z2, at standoffs of 6 to 30 mm, starting anywhere from 30 s before to 20 s after the pour. The output is the change in fillet solidification time relative to passive.

**Findings.**

| Standoff | Cooling, start −30 s | Cooling, start +20 s | Heating, start −30 s |
|---|---|---|---|
| 6 mm | −35.8 % | −19.8 % | up to +36.7 % |
| 10 mm | −31.2 % | −14.8 % | +35.6 % (+11.2 % if started at +20 s) |
| 30 mm | at most −14.4 % | | |

Starting 50 s later loses 45 to 53 % of the cooling effect. The diffusion time through the steel (d²/α) is 5 s at 6 mm and 14 s at 10 mm, against 39 s for the passive fillet to freeze, so the steel's delay eats a large part of the available time. **Actuation has to start before the pour.**

**Data.** `results/S2_thermal_lag.mat`, `.csv` · Figure: `fig_s2_authority.pdf`

---

## S3 · Pareto optimization (Level 1)

**Question.** What is the best trade-off between SDAS-limit compliance (J₁) and energy (J₂) under the porosity constraint?

**Method.** NSGA-II, 8 variables (4 zones × 2 windows), 60 individuals × 40 generations, 5.4 h on four workers.

**Findings.** 21 non-dominated schedules, all feasible. The front runs from the passive mold (J₁ = 1.61 µm) to J₁ = 0.29 µm at 187 kJ. It is steep at first: the first 50 kJ remove 62 % of the exceedance, the next 137 kJ only another 20 %.

The **knee** (J₁ = 0.62 µm, 49.5 kJ = 0.014 kWh = 5.5 g CO₂e):

- Fillet 35.0 → 32.9 µm (UTS 165.6 → 167.9 MPa, elongation 8.0 → 8.4 %); thick 43.5 µm; thin 25.6 µm
- Fillet CSC 0.31 → 0.28; cycle 189 → 177 s
- Part and thin-section pore indices +5 % and +9 %, inside the limit

**How it works.** The knee is almost entirely a **pre-pour action**: Z4 and Z3 cool at 67 % and 43 % during the 30 s before the pour, Z1 at 13 %, and everything is nearly idle afterwards. **The fillet channel Z2 is not used at all.** Two earlier results explain this: acting after the pour wastes half the effect (S2), and cooling Z2 cuts the feed path (S1). Cooling the thin end instead makes the casting freeze from the thin end toward the fillet and riser, so the fillet is refined while feeding is kept.

**Data.** `results/S3_L1_result.mat` (front, schedules) · Figure: `fig_pareto.pdf`

---

## S3b · Inverse design (Level 2)

**Question.** Can the solver find a schedule for a *prescribed* SDAS map?

**Method.** Regularized least squares, 20 variables, about 1 h per target. See [Optimization §3](03_OPTIMIZATION_AND_INVERSE.md#3-inverse-microstructure-solver).

| Target | Cells within ±2 % | Energy (kJ) | Outcome |
|---|---|---|---|
| T2: whole part 7 % finer | 99.8 % | 85 | Reached, by pre-pour cooling of Z4, Z3, Z1 |
| T1: fillet 10 % finer only | 56 % | 133 | About half: fillet 33.2 vs 31.5 µm |
| T3: fillet finer, thick coarser | 58 % | 401 | Partly; thick section coarsened by heating Z2 |
| T4: uniform SDAS everywhere | 3 % | 442 | Not reached, even with zones at their bounds |

All solutions end on the porosity constraint.

**Finding.** Refining everything together is easy; making neighbouring regions *different* is hard, because the fillet, thick and thin sections share the steel around a 25 mm junction. S8 puts numbers on this.

**Data.** `results/S3b_inverse_<target>_L2.mat`

---

## S4 · Sobol sensitivity and Monte Carlo

**Question.** How much do the uncertain inputs move the results, and which ones matter?

**Method.** 9 inputs, Saltelli/Jansen design with N = 64 (128 Monte Carlo samples plus the cross matrices), bootstrap intervals. See [Optimization §6](03_OPTIMIZATION_AND_INVERSE.md#6-global-sensitivity-sobol-indices).

**Findings for the knee schedule.**

- Fillet SDAS 35.4 ± 3.9 µm (5th to 95th percentile 29.3 to 41.7), solidification time 138 ± 10 s, part pore index 0.016 ± 0.002 %
- K₂ explains 89 % of fillet-SDAS variance, but cancels in relative targets
- Of the thermal variance: solid-stage interface coefficient S_T = 0.60, initial mold temperature 0.23, liquid-stage coefficient 0.13; conductivities ≤ 0.03
- The knee keeps the porosity constraint in 59 % of samples but the fillet below its limit in only 16 %, since it sits just above the limit nominally. A production schedule needs a margin.
- Halving or doubling both interface coefficients shifts absolute SDAS by about +20 % and −13 %, but the knee still refines the fillet by 6.0 to 6.3 % relative to passive

**Data.** `results/S4_sobol_knee*.mat` · Figure: `fig_sobol.pdf`

---

## S5 · Cyclic production and inter-shot regulation

**Question.** What happens over many shots, and can it be controlled?

| Strategy | Periodic die start temp. | Fillet SDAS | Fillet UTS | Cycle |
|---|---|---|---|---|
| Passive, unregulated | 300 → 475 °C (6 shots) | 34.8 → 59.3 µm | 166 → 147 MPa | 188 → 380 s |
| Knee, unregulated | 300 → 449 °C | 32.7 → 44.6 µm | | 177 → 301 s |
| All cooling, unregulated | 300 → 226 °C | 30.7 → 27.8 µm | | 142 → 143 s |
| Passive, regulated to 300 °C | within 2.5 K | 33.7 µm | 167 MPa | about 280 s |
| Knee, regulated to 300 °C | within 2 K | 31.9 µm | 169 MPa | 262 to 268 s |

**Findings.**

- Without control the die **heat-soaks**, and a first-shot design is not conservative: the unregulated knee ends up worse than a fresh passive mold. (Six shots to periodic agrees with the roughly eight measured on an instrumented low-pressure mold by Chiesa et al., 2020.)
- A bang-bang regulator during the open-die time brings every shot back to its design state for about 0.04 kWh and 80 to 86 s per shot. The regulated cycle is still *shorter* than the drifted unregulated one, because the die no longer runs hot.
- Over a two-shift year (4800 h) on one die, the regulated knee makes 64.5 thousand castings against 45.5 thousand from the drifting passive mold (+42 %), for 3.4 MWh of electricity.
- Regulation pays for itself whenever a die-hour costs more than **0.76 AED** (0.38 to 1.15 AED across the sensitivity ranges, 4.6 AED with every unfavourable extreme combined). A real die-hour costs far more.

**Data.** `results/S5_multishot_*.mat`, `results/S5r_*.mat` · Figures: `fig_regulation.pdf`, `fig_annual.pdf`

---

## S7 · Passive levers and hybrid design

**Question.** Can passive mold features (die coat, copper insert, channel position) do what actuation alone cannot?

**S7a, factorial screening (48 runs).** No single passive lever removes the porosity penalty of fillet cooling. A copper insert with Z2 cooling gives the finest fillet of the whole study (29.3 µm) but doubles the part pore index. A second riser restores feeding but coarsens the thin section by 24 %, raises the fillet CSC from 0.31 to 0.50 and drops casting yield from 0.69 to 0.55.

**S7b, hybrid optimization** (Level-1 actuation plus six passive variables, 48 individuals × 25 generations). The hybrid front dominates the active-only front everywhere. From 112 kJ upward it reaches J₁ ≤ 0.006 µm, meaning essentially every cell meets its limit.

- Hybrid knee (0.014 kWh): fillet, thick, thin = 32.2, 42.8, 24.5 µm
- Fully compliant point (J₁ = 0, 0.045 kWh): refines them by 11, 11 and 14 % (fillet 31.0 µm, 170 MPa), pore indices +3 % and +8 %, cycle 189 → 160 s, fully fed by the connectivity check
- **The surprise:** the optimizer made the thin-section coat *more* conductive, dropped the insert and left Z2 in place. Ordering the solidification with the die coat is cheaper than forcing heat out of the fillet.

**S7c, cyclic check.** The coat map does not stop heat soak (unregulated, the hybrid knee drifts to 441 °C and a 44.0 µm fillet), but with regulation the fillet holds 31.1 to 31.2 µm (170 MPa) at 0.055 kWh per casting.

**Data.** `results/S7a_screen.*`, `S7_HYB_result.mat`, `S7_HYB_points.*`, `S7c_hybrid_multishot.mat` · Figures: `fig_hybrid_maps.pdf`, `fig_props.pdf`

---

## S8 · Reachability envelope and identifiability

**Question.** What can the four zones change at all, and how many independent things?

**Findings.** Effective rank 10 of 20; region singular values 0.121, 0.055 and 0.018, so a common change of all regions is about seven times easier than the weakest contrast. Windows after 80 s do nothing; the thin section responds only before about 18 s. The fillet has no pattern of its own and follows the thin section. Details in [Optimization §5](03_OPTIMIZATION_AND_INVERSE.md#5-identifiability-how-many-independent-patterns).

**Data.** `results/S8_identifiability.mat`, `S8_envelope.mat`, `S8_feasibility.mat`, `S8_ihtc_band.mat`, inverse envelope runs `S3b_inverse_ENV_*` · Figures: `fig_ident.pdf`, `fig_modes.pdf`, `fig_envelope.pdf`

---

## S9 · Cycle-aware design (and a riserless screen)

**Question.** Instead of regulating, can the schedule be designed directly for the periodic state?

**Finding.** No, not by simple fixed-point iteration. Designed for the 475 °C passive periodic state, the first iterate cools hard and overshoots to a 261 °C die (28.7 µm fillet). The second, designed for that cooler die, heats and drifts to 487 °C (59.4 µm). Each schedule changes the state it was designed for. Closed-loop regulation with the first-shot design works; open-loop periodic design would need a damped formulation.

A riserless variant was also screened. It did not meet the porosity limits and is mentioned only briefly in the paper, since the model does not include filling or feeding flow.

**Data.** `results/S9_cycle_aware.mat`, `S9_riserless_screen.*`, inverse runs `S3b_inverse_CYC*`

---

## S10 · Checking the inverse solver

**Manufactured target.** Given the SDAS map of a known random schedule, the solver recovers the map in every cell to within 2 % (RMS 0.03 %, maximum 0.13 %), while the recovered schedule differs from the true one by 77 %. Different schedules give the same map: the problem is ill-posed, which is why the Tikhonov term is needed, and it confirms that partial reach of T1, T3 and T4 comes from the targets and actuators, not the solver.

**Multistarts.** T1 from a cooling start and from a random start reaches 55.1 % and 60.2 % in band, close to the 56 % of the original solve.

**Data.** `results/S10_manufactured.mat`, `S3b_inverse_MT_*`, `S3b_inverse_MS*`

---

## Representative part: steering-knuckle section

**Question.** Does the method work on a realistic layout with a real property map?

**Model.** A knuckle-type section: 45 × 40 mm main boss fed by a 29 mm riser, a 110 mm arm tapering from 18 to 9 mm, a 25 × 26 mm tip boss, R8 root and R5 tip fillets, four channels at 8 to 10 mm. Requirements typical of a fatigue-critical arm: UTS ≥ 168 MPa and elongation ≥ 8.5 % in both fillets and the tip boss, UTS ≥ 171 MPa and elongation ≥ 9 % in the arm, UTS ≥ 158 MPa in the main boss. These convert to SDAS ceilings of 32.4 µm (root fillet), 31.8 µm (tip fillet and boss), 30.1 µm (arm) and 43.1 µm (main boss).

| Design | Share of part meeting its ceiling | Root fillet SDAS | Energy (kWh) |
|---|---|---|---|
| Passive | 0 % | 46.6 µm | 0 |
| All zones cooling | 28 % | | 0.109 |
| Active inverse solution | 17 % (31 % within 2 %) | 40.1 µm | 0.139 |
| Hybrid (plate die-coat map) inverse solution | 42 % (58 % within 2 %) | 38.0 µm | 0.131 |

**Finding.** Actuation alone cannot meet this map: it asks for about 30 % finer SDAS at the root fillet, beyond the 15 to 30 % authority available at this standoff. With the die-coat map the arm and tip fillet requirements are met, but the root fillet stays 17 % too coarse. That requirement lies outside the reachability envelope and needs a change in feeding geometry (a local chill or a redesigned fillet) or a relaxed requirement. Knowing this *before* building a die is exactly what the workflow is for.

**Data.** `results/K1_knuckle_baselines.mat`, `K2_knuckle_requirements.mat`, `S3b_inverse_K*_knuckle_req_L2.mat` · Figure: `fig_knuckle.pdf`

---

## Summary

1. **Act before the pour.** The mold's thermal lag halves anything started after it.
2. **Cool where it keeps feeding intact,** not necessarily where refinement is wanted. The optimal schedule refines the fillet by cooling the thin section.
3. **Four zones give about ten independent patterns.** Uniform refinement is easy; local contrast is hard.
4. **Die coat plus actuation** meets every plate limit; ordering solidification beats brute-force cooling.
5. **Regulate between shots.** Without it, heat soak undoes any first-shot design; with it, the die produces 42 % more castings at the design microstructure.
