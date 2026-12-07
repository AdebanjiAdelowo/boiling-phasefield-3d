# M10 proposal for a two-sided planar Stefan benchmark

Proposed verification protocol. M9 derives the reference and specifies checks. Implementation and benchmark runs require separate approval.

## Governing problem and conservation

Let vapour occupy `0 < x < s(t)` and liquid occupy `s(t) < x < L`, on a unit wall area. Use constant, equal densities `rho_v = rho_l = rho`, positive constant phase conductivities and heat capacities, no bulk velocity, and a positive latent heat `H` at saturation. Equal densities allow a stationary bulk on both sides while the interface advances and converts liquid into vapour. The mass conversion per unit area is `rho ds/dt`. Heat capacities and conductivities may differ. Pressure, surface tension and curvature are absent.

In each phase j, the heat equation is

$$
\rho c_j \partial_t T_j = k_j \partial_{xx} T_j,\qquad
\alpha_j=k_j/(\rho c_j).
$$

Use local equilibrium, `T_v(s−) = T_l(s+) = T_sat`. Orient both heat fluxes in the +x direction and write `q_j = −k_j ∂x T_j`. A control volume shrinking onto the moving interface gives

$$
\rho H \dot s=q_v(s^-)-q_l(s^+),\qquad
\dot s=\frac{k_l\partial_x T_l(s^+)-k_v\partial_x T_v(s^-)}{\rho H}.
$$

For a hot wall and subcooled liquid, both conductive fluxes are positive. The liquid-side flux carries heat away from the interface and reduces the heat available for evaporation. Balanced fluxes give a stationary interface. A larger liquid-side flux gives retreat.

Reference sensible enthalpy to saturation in *both* phases. Define the two sensible energies and latent inventory by

$$
E_v=\int_0^s \rho c_v(T_v-T_{sat})\,dx,\qquad
E_l=\int_s^L \rho c_l(T_l-T_{sat})\,dx,\qquad
E_H=\rho Hs .
$$

Moving-endpoint sensible terms vanish because both interface temperatures equal saturation. Integrating the heat equations yields

$$
\dot E_v=q_v(0)-q_v(s^-),\qquad
\dot E_l=q_l(s^+)-q_l(L),\qquad
\dot E_v+\dot E_l+\dot E_H=q_v(0)-q_l(L).
$$

For the similarity solution below, prescribe the hot wall at x = 0 and the exact temperature trace at finite L, or use a true semi-infinite liquid at far-field temperature. Include any finite-domain right-boundary flux in the balance. In a semi-infinite subcooled liquid use the *change* from the initial background sensible energy, which is integrable. A fixed insulated or constant-temperature truncation at finite L defines a different problem and would need its own reference or independently bounded truncation error.

## Analytical references

### Stationary finite-domain flux test

Place the interface at a prescribed interior location b. Prescribe `T(0) = T_sat + Q b/k_v` and `T(L) = T_sat − Q(L−b)/k_l`. Piecewise linear profiles have slopes `−Q/k_j`, continuous interface temperature, and both interface fluxes Q. Exact phase-wise cell averages are the line values at the respective segment centroids. The Stefan rate is zero and net boundary heat is zero. A second frozen-geometry test uses independently chosen slopes `−Q_v/k_v`, `−Q_l/k_l` and matching endpoint temperatures. This checks both signs of the predicted rate `(Q_v−Q_l)/(rho H)`. The unbalanced piecewise linear snapshot is only an instantaneous flux test.

### Moving Neumann solution

Set `T(0,t) = T_w > T_sat` and `T_l(∞,t) = T_inf < T_sat`. At similarity time zero the half-space is liquid at `T_inf`, with the interface at the wall. Introduce `eta_j = x/(2 sqrt(alpha_j t))`, let `s(t) = 2 lambda sqrt(alpha_v t)` and `mu = lambda sqrt(alpha_v/alpha_l)`. Substitution in each heat equation gives `T'' + 2 eta T' = 0` in the respective similarity coordinate. Applying the temperature conditions gives

$$
T_v=T_w-(T_w-T_{sat})\frac{\operatorname{erf}(\eta_v)}{\operatorname{erf}(\lambda)},\qquad
T_l=T_\infty+(T_{sat}-T_\infty)\frac{\operatorname{erfc}(\eta_l)}{\operatorname{erfc}(\mu)}.
$$

Define `St_v = c_v(T_w−T_sat)/H`, `St_l = c_l(T_sat−T_inf)/H`, and `a = alpha_l/alpha_v`. Differentiating at the interface and inserting the two oriented fluxes and `s' = lambda sqrt(alpha_v/t)` into the jump yields

$$
\lambda =
\frac{St_v e^{-\lambda^2}}{\sqrt\pi\,\operatorname{erf}(\lambda)}
-\frac{St_l\sqrt a\,e^{-\mu^2}}{\sqrt\pi\,\operatorname{erfc}(\mu)}.
$$

For positive wall superheat, the right side minus lambda tends to +infinity as lambda tends to zero. The first term strictly decreases. The ratio in the second term increases because its reciprocal is proportional to the integral from zero to infinity of `exp(−u²−2 mu u)`, a decreasing function of mu. The residual therefore strictly decreases and tends to a negative value without bound. Bracket its unique positive root by increasing the upper endpoint, evaluating the liquid ratio with scaled erfc. At zero liquid subcooling, the liquid profile is isothermal and the equation reduces to the one-sided Stefan reference.

Initialize at positive age t0 = 30 s with exact phase-wise sensible averages, exact sharp geometry, and, for coupled tests, a sampled logistic profile. Avoid the start-up singularity and record its phase-mass offset explicitly. Use the exact temperature trace at x = L at each boundary evaluation and account for its flux. Compute cumulative heat independently by quadrature of the analytical boundary and interface fluxes, sensible energy by phase-wise spatial integration with a split at s, and latent energy by the displacement formula. Check these two routes to the energy balance before running a moving numerical case. Check the similarity root and flux jump in independent high-precision arithmetic, requiring root residual ≤ 10⁻¹² and analytical energy closure ≤ 10⁻¹⁰ relative to cumulative wall heat.

For an independent closed-form check, use these primitives of the similarity profiles:
`eta erf(eta) + exp(−eta²)/sqrt(pi)` for erf and
`eta erfc(eta) − exp(−eta²)/sqrt(pi)` for erfc.
Each boundary and interface flux is proportional to `t^(−1/2)` at a fixed similarity coordinate, including the wall and the moving interface. Integrate those fluxes as `2 C (sqrt(t1)−sqrt(t0))`. At the fixed finite outlet, integrate the Gaussian trace by quadrature and cross-check it against the liquid sensible-energy primitive and the integrated interface flux. Check each phase balance separately before testing the total. Distinguish the fixed space coordinate of the outlet from the fixed similarity coordinate of the moving interface.

## Proposed M10 sequence

1. **Isolate two-sided conduction and fluxes.** Add an opt-in audit operator with independent phase sensible inventories in a cut cell, a saturation boundary value at the common interface, and shared finite-volume face fluxes within each phase. Pass both signed interface fluxes out of the operator. Preserve the existing one-sided path and defaults. Run balanced stationary tests with equal and unequal conductivities, both orders of unbalanced slopes, and cut fractions 0, 1/8, 1/2, 7/8 and 1, with limiting treatment for absent segments. Require relative error ≤ 10⁻¹⁰ for each nonzero manufactured flux and absolute jump error ≤ 10⁻¹⁰ times the larger flux magnitude. Require stationary cell temperature errors ≤ 10⁻¹⁰ of the imposed span and physical/update residuals ≤ 10⁻⁸ J/m². Then verify transient fixed-interface conduction in each phase against a sine perturbation with zero endpoint values and decay rate alpha_j times the squared wavenumber. Use b = 0.02 m and add a first sine mode of amplitude 0.1 K in one phase at a time. Initialize by integrating the mode over the phase segments. Use the length and coarse/fine steps below. Require volume-weighted mean absolute temperature error ≤ 1% of perturbation amplitude at 0.5 s and a smaller error on the finer grid. Prescribe the geometry and record the instantaneous flux imbalance separately from the conduction update residual.
2. **Prescribe interface motion and isolate crossing.** Run the positive-age Neumann reference at equal heat capacities with the M3 vapour parameters, `St_v = 0.2`, `St_l = 0.04` and `alpha_l/alpha_v = 1, 2`. Adjust liquid conductivity for the diffusivity ratio. Use a 0.2 m half-domain, `dx = 0.5, 0.25 mm`, `dt = 125, 31.25 µs`, offsets 0 and 1/2, and five seconds. Use the analytical displacement for crossing geometry and compare integrated numerical fluxes with the analytical fluxes and the prescribed latent increment as separate diagnostics. Add an isolated prescribed reverse crossing with exact manufactured saturation sensible fields, and classify any forcing or prescribed-jump mismatch separately in the residual. Exercise exact face landing and near-vanishing phase segments on each side. Require conservative transfer of each phase's sensible inventory up to explicitly accounted interface/boundary heat, no clipping or remap correction, and discrete update residual ≤ 10⁻⁸ J/m². Require each cumulative interface flux within 0.5% of its analytical value and physical mismatch between their net and the prescribed latent heat within 0.5% of exact latent heat. For prescribed motion, the conserved accounting identity includes the difference between the prescribed latent increment and the numerical interface jump as an explicit forcing term. At minimum, retain per-step maxima and records immediately before and after crossings.
3. **Couple phase motion only after both gates pass.** Route the net thermal flux into the existing normalized logistic deposition with `H` as the latent conversion. Reuse the existing conservative phase transport and compare both half-height and phase-mass fronts. Start with a one-sided limit test and require the existing archived M6/M9 reproduction on the unchanged path. Then run the same two grid settings, two offsets and both diffusivity ratios. Require five seconds of bounded temperature within the analytical extrema ±10⁻⁸ K, bounded phase within [−10⁻⁸, 1 + 10⁻⁸], correct crossing direction and no safeguard activations. Require terminal front displacement and each phase's sensible-energy change within 2% of reference, both cumulative boundary and both interface fluxes within 0.5%, latent heat within 0.5%, mass residual ≤ 10⁻¹² m and physical/update residuals ≤ 10⁻⁸ J/m². Apply relative component criteria to the moving cases with nonzero reference components. Run the unchanged full regression suite with the expected-failure markers strict.

Account for interface-face fluxes with opposite signs in the relevant phase and latent budgets; likewise, an internal same-phase face contributes opposite terms to its two neighbours. A cut-cell volume tending to zero requires conservative handling and a stable update with a documented treatment of vanishing segments. Do not divide a full-cell inventory by a vanishing fraction, clip temperature or phase to conceal an error, or discard sensible heat during a crossing. Watch for incorrect orientation, double-counted latent heat, flux imbalance masked by cancellation, timestep stiffness, crossing impulses, and phase mass tied to an inconsistent geometric front.

Budget estimates, subject to a new timing pilot and approval, are ≤ 30 CPU s isolated flux and transient checks, 180 CPU s prescribed motion and crossings, and 300 CPU s coupled verification. These allowances use M9 single-case timings as an order-of-magnitude estimate and allow for two conduction solves. Regressions are separate. Stop a stage on the first conservation, stability or heat-partition breach and diagnose before proceeding. Require every preceding stage to pass before advancing. If the stage projection exceeds its proposed allowance, revise scope or request budget approval before launching it.

## Scope relative to earlier work

- The M4 cut-cell operator evolves vapour sensible heat and uses the wall-to-vapour conductive flux at saturation. The proposed benchmark adds independently conducted liquid sensible heat, a liquid boundary condition, and a flux *jump* as the driver. The isothermal-liquid limit is a consistency check. Each new liquid-side and two-sided property requires its own verification. [M4 report](MILESTONE_4_REPORT.md)
- The proposed thermal reference uses a sharp equilibrium interface and two phase-specific heat equations. Roccon's formulation uses diffuse phase transport and distributed phase-change and thermal terms across an interface of finite thickness. Matching the sharp planar limit checks the benchmarked discretization only. [Repository technical documentation](../Phase_Field_Boiling_Solver_Technical_Documentation.md)
- Variable-density boiling requires the interfacial mass jump `rho_v (ds/dt − u_v) = rho_l (ds/dt − u_l)` with velocities measured along +x. At nonzero interface speed, a density jump is incompatible with both velocities being zero. The general problem needs expansion-induced flow and coupled pressure and momentum conditions. The present density choice makes a quiescent bulk consistent. This proposal covers planar conduction and Stefan motion at matched density.
