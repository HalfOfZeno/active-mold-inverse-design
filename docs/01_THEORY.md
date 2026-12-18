# 01 · Theory

This document explains the physics behind the project: why the local freezing rate of a casting decides its properties, how that is modelled, and why the mold's own thermal inertia is the central difficulty for active control.

---

## 1. Permanent-mold casting of A356

**A356** (Al-7Si-0.3Mg) is the standard alloy for safety-relevant aluminium castings such as wheels, steering knuckles and suspension arms. It flows well and, after heat treatment, combines good strength with useful ductility.

In **gravity permanent-mold casting** the molten alloy (here poured at 700 °C) is poured into a reusable steel die, here H13 hot-work tool steel preheated to about 300 °C. The die extracts heat through the casting surface, the alloy freezes from the walls inward, and a riser (a reservoir of hot metal) feeds liquid into the casting to make up for shrinkage.

Because heat leaves through the walls, thin sections freeze quickly and thick sections slowly. The junction between them, usually a fillet, is the problem area: it is surrounded by a convex lump of steel that gets hot, so it freezes slowly and ends up coarse, while also being the place where service stresses concentrate.

<p align="center"><img src="img/fig_s1_maps.png" width="720" alt="Passive and Z2-cooled SDAS and pore index maps"></p>

## 2. How the alloy freezes

A356 does not freeze at one temperature. It solidifies over a range:

1. **Primary α-Al dendrites** start growing at the liquidus, T_L = 614 °C. Between the liquidus and the eutectic the solid fraction follows the **Scheil equation**, which assumes perfect mixing in the liquid and no diffusion in the solid:

   $$f_s = 1 - \left(\frac{T_f - T}{T_f - T_L}\right)^{1/(k_p-1)}$$

   with the melting point of pure Al T_f = 660.5 °C and partition coefficient k_p = 0.13. At the Al-Si eutectic, T_E = 577 °C, about 51 % of the metal is still liquid.

2. **The Al-Si eutectic** then freezes. In a pure binary alloy this would happen at exactly 577 °C, but in commercial A356 the eutectic keeps growing down to about 567 °C, and the last liquid freezes as Mg₂Si and π-Fe phases near 554 °C.

The model reproduces this with a piecewise path: Scheil to 577 °C (f_l = 0.510), then linear to f_l = 0.03 at 567 °C, then linear to f_l = 0 at the solidus T_S = 555 °C. The total freezing range is ΔT_f = 59 K.

**Why the finite end of freezing matters.** The defect criteria (Niyama, hot tearing) are evaluated in the last few percent of liquid. If the eutectic froze on a perfectly flat plateau, the time spent at those liquid fractions would depend on the grid size, not on the alloy. An earlier version of the model had exactly this problem, and fixing it made the defect metrics converge with the grid.

## 3. Dendrite arm spacing and mechanical properties

As a dendrite grows, its side branches (secondary arms) coarsen: small arms dissolve and feed larger ones. The longer the metal spends in the mushy zone, the coarser the arms get. This gives the classic power law

$$\lambda_2 = K_2 \, t_f^{\,1/3}$$

where t_f is the **local solidification time** (time from liquidus to solidus at a point) and K₂ = 10.4 µm s^(-1/3) for A356 (Shabani and Mazahery, 2011). The 1/3 exponent comes from coarsening theory (Ostwald ripening of the arms).

The same work gives the as-cast tensile properties as functions of SDAS (λ₂ in µm):

| Property | Relation |
|---|---|
| Ultimate tensile strength | σ_UTS = 293.5 − 36.0 ln λ₂ (MPa) |
| Yield strength | σ_Y = 115.8 − 9.52 ln λ₂ (MPa) |
| Elongation | e_f = 181.4 λ₂^(−0.88) (%) |

All three improve monotonically as SDAS falls. This has a useful consequence: **a map of minimum required properties can be converted exactly into a map of maximum allowed SDAS**,

$$\lambda_{2,r}^{\max} = \min\left\{ e^{(293.5-\mathrm{UTS}_r^{\min})/36},\ \left(\frac{\mathrm{El}_r^{\min}}{181.4}\right)^{-1/0.88} \right\}$$

which is how the project turns a designer's property requirements into a thermal design problem.

**Uncertainty in K₂.** Published SDAS fits for Al-7Si-Mg alloys disagree. A permanent-die fit (Santamaría et al., 2022) is within 4 % of the one used here, but the same authors' low-pressure fit is 25 to 33 % lower. Absolute SDAS predictions are therefore uncertain by up to about 30 %. The project handles this by writing every design target **relative to the passive mold**: if the target is "10 % finer than passive", K₂ cancels out.

## 4. Shrinkage porosity and the Niyama criterion

Aluminium shrinks by about 6 % when it freezes. That missing volume has to be fed by liquid flowing through the mushy zone from the riser. If the flow path through the dendrite network is too long or too narrow, the liquid pressure drops and pores form.

The **Niyama criterion** captures this with local thermal quantities only:

$$Ny = \frac{G}{\sqrt{\dot T}}$$

where G is the temperature gradient and Ṫ the cooling rate, both evaluated near the end of freezing. A low Niyama value means a shallow gradient (feeding liquid has to travel far) combined with fast cooling (it has little time to do so), and that predicts porosity.

Carlson and Beckermann (2009) made it **dimensionless** by including the alloy's feeding resistance:

$$Ny^* = G\,\lambda_2 \sqrt{\frac{\Delta P_{cr}}{\mu_l\,\beta\,\Delta T_f\,\dot T}}$$

with the critical pressure drop ΔP_cr = 1.01 bar, liquid viscosity µ_l = 1.58 mPa s and shrinkage β = 5.89 % for A356. They also gave a fit from Ny* to the shrinkage pore volume fraction g_p, which this project uses.

**How it is used here.** Ny is evaluated at T_cr = T_S + 0.1 ΔT_f = 560.9 °C (f_l ≈ 1.5 %), as Carlson and Beckermann recommend, with the gradient taken over a fixed 2 mm stencil so it does not change with grid size. Because the freezing path differs from the one their fit was calibrated on, g_p is used only as a **relative porosity index**: a schedule is acceptable if it keeps the region-averaged index of the whole part, fillet, thin and thick sections within 10 % of the passive mold. Region averages are used because cell-wise extremes of g_p do not converge with the grid.

**The core trade-off.** Cooling a region refines its SDAS, but it also tends to freeze that region before the feeding path behind it closes, which raises porosity. Every active design in this project is a negotiation between these two.

Niyama cannot see whether a liquid pocket is actually connected to the riser, so a **feeding-connectivity check** is added: a cell counts as fed only if a path of cells that freeze no earlier than it links it to the feeder (a widest-path problem solved by iterative relaxation).

## 5. Hot tearing

Hot tears form late in freezing, when the dendrite network is coherent enough to carry stress but the remaining liquid films are too thin to heal cracks. The **cracking susceptibility coefficient** of Clyne and Davies (1981) compares the time spent in that vulnerable stage with the time available for stress relief by feeding:

$$\mathrm{CSC} = \frac{t(f_l{=}0.01) - t(f_l{=}0.1)}{t(f_l{=}0.1) - t(f_l{=}0.6)}$$

Higher CSC means higher hot-tearing risk. With the finite end of freezing, all three crossings (580.4, 568.9 and 558.3 °C) fall on sloped parts of the freezing path, and CSC converges with the grid (GCI 5 %).

## 6. Heat transfer across the casting-mold interface

The casting and the mold never touch perfectly. A die coat (an insulating ceramic layer sprayed on the die) and, once the skin solidifies and contracts, an air gap separate them. This is modelled as an **interfacial heat-transfer coefficient** that falls as the casting surface solidifies:

$$h_{int} = h_{liq}(1 - f_s) + h_{sol} f_s, \qquad h_{liq} = 2500,\ h_{sol} = 800\ \mathrm{W\,m^{-2}K^{-1}}$$

These values match measurements for A356 in a graphite-coated steel mold at 300 °C (Fardi Ilkhchy et al., 2012).

The interface coefficient is the **least certain input** of the model. The Sobol analysis shows the solid-stage coefficient alone explains 60 % of the thermal variance of the fillet SDAS. It is also the most powerful *passive* design lever: the coat thickness sets h_int, and the hybrid design study exploits exactly this.

## 7. Thermal lag: why timing decides everything

The central physical idea of the project is that **a mold channel cannot act instantly on the casting**. Heat removed at the channel has to diffuse through the steel between the channel and the cavity. The time scale for that is the diffusion time

$$\tau \approx \frac{d^2}{\alpha_{H13}}, \qquad \alpha_{H13} = \frac{k}{\rho c_p} = \frac{28.5}{7800 \times 510} \approx 7.2\times10^{-6}\ \mathrm{m^2/s}$$

For a channel standoff of d = 6 mm this is about 5 s, and for d = 10 mm about 14 s. A fillet that freezes in about 40 s is therefore largely past the point of no return by the time a cooling action started at the pour reaches it.

Study S2 maps this directly. Full cooling of the zone behind the fillet at 10 mm standoff:

| Cooling starts | Fillet solidification time change |
|---|---|
| 30 s before the pour | −31 % |
| 20 s after the pour | −15 % |

So the effect is roughly halved by starting late. The practical rule is that **the mold has to be pre-conditioned during the open-die dwell before pouring**, which is why every schedule in this project has a pre-pour window from −30 to 0 s, and why the optimizer's best schedules put most of their cooling there.

<p align="center"><img src="img/fig_s2_authority.png" width="720" alt="Thermal-lag authority map"></p>

## 8. Heat soak in production

A permanent mold casts shot after shot. Each casting dumps its heat into the die, and the short open-die time between shots is not enough to get rid of it, so the die creeps up to a much hotter periodic state. For the passive mold here, the mean die temperature at shot start rises from 300 °C to 475 °C, and the fillet SDAS coarsens from 35 to 59 µm. A schedule designed for the first shot is therefore wrong for every later shot unless the die is brought back to its design state between shots. The project tests both a simple between-shot regulator and a schedule designed for the periodic state.

## 9. Energy and sustainability

Actuation energy per casting is computed from the heater energy (efficiency 0.9) and the heat removed by coolant (chiller COP 3), scaled to a 150 mm deep plate. It is reported in kWh and converted to CO₂ with the Dubai grid factor of 0.4041 kg CO₂e/kWh. Cycle time, die output per year and a break-even die-hour cost are computed for the production studies.

---

### Key references

- Shabani & Mazahery (2011), A356 SDAS and property relations
- Carlson & Beckermann (2009), dimensionless Niyama criterion and pore fit
- Clyne & Davies (1981), cracking susceptibility coefficient
- Fardi Ilkhchy et al. (2012), interfacial heat transfer in A356 permanent molds
- Voller & Prakash (1987), Voller & Swaminathan (1991), enthalpy methods

Full references are in [`paper/refs.bib`](../paper/refs.bib).
