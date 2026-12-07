# Milestone 3 protocol · planar Stefan heat partition

**Pre-registered before running M3.** The numerical update is the M2 corrected mirrored scheme at `59703ab`. Instrumentation may observe existing fields and record cell transitions without changing the update. The experiment consists of four five-second trajectories. Criteria and configurations below are fixed for these trajectories, including if an acceptance check fails.

## Configurations

| Case | Total grid | $\Delta x=\Delta y$ (mm) | $\Delta t$ (ms) | Steps | $\epsilon$ (mm) | Warm start |
|---|---:|---:|---:|---:|---:|---|
| Coarse A | 800 × 2 | 0.50 | 0.125 | 40,000 | 0.750 | $t_A=30$ s |
| Coarse B | 800 × 2 | 0.50 | 0.125 | 40,000 | 0.750 | $t_B$ below |
| Fine A | 1600 × 2 | 0.25 | 0.03125 | 160,000 | 0.375 | $t_A$ |
| Fine B | 1600 × 2 | 0.25 | 0.03125 | 160,000 | 0.375 | $t_B$ |

Each domain extends from −0.2 to +0.2 m. Two transverse rows are periodic and uniform. Both densities equal 1 kg/m³, both heat capacities equal 200 J/(kg K), both thermal conductivities equal 0.005 W/(m K), both viscosities equal 0.01 Pa s, and latent heat is 10,000 J/kg. Velocity and surface tension are zero. The wall face at zero is 10 K above saturation. The outer seam is in saturated liquid. Use the M2 probe secants at two and three grid spans and the M2 conservative two-cell latent flux. For each case fix $\gamma=U_*=\Delta x\sum_i M_i(0)/\rho_v$ per half using the M1 probe offsets one and two on the initial exact fields. No parameter is fitted to the trajectories. The explicit thermal number equals 0.0125 on both grids and the M2 phase stability condition applies. Phase clipping and velocity rescaling are disabled in this option.

The analytical reference is the one-phase Stefan similarity solution at Stefan number 0.2 with $\lambda\approx0.3064$ and $\delta(t)=2\lambda\sqrt{\alpha_vt}$. Temperature is the corresponding error-function profile, with saturation outside the front. Initialise temperature at cell centres and phase as $\mathrm{logistic}((\delta(t_0)-|x|)/\epsilon)$. Alignment B uses $\delta(t_B)=\delta(t_A)+0.125$ mm and $t_B=t_A[(\delta(t_A)+0.125\,\mathrm{mm})/\delta(t_A)]^2$. This moves the front by a quarter coarse cell and a half fine cell without shifting the wall or using incompatible initial fields. Relative to the preceding cell centre the exact initial fractions on coarse A/B are about 0.067/0.317, and on fine A/B about 0.634/0.134. Each case compares to its own analytical start time.

## Diagnostics and control volumes

Use independent left/right half-domain integrals per unit wall area, with contiguous cell volumes $\Delta x$, including the half-domain cell adjacent to the wall. Let $\mathcal{V}$ be all half-domain cells. Use
$\Delta m_v=\rho_v\Delta x\sum_{\mathcal{V}}(\phi^n-\phi^0)$,
$Q_L=h_{lv}\Delta m_v$,
$\Delta E_S=\rho C_p\Delta x\sum_{\mathcal{V}}(T^n-T^0)$, and
$Q_w=\sum_n\Delta t\,k_v(T_w-T_{\mathrm{wall\ cell}}^n)/(\Delta x/2)$.
Report the accumulated interface latent flux, mass source, any saturation-remap heat, and both the physical residual $\Delta E_S+Q_L-Q_w$ and tracked numerical-update residual. Analytical references use the exact integrals over $[0,L]$, with zero sensible superheat outside $\delta(t)$, $Q_L^{*}=\rho_vh_{lv}[\delta(t)-\delta(t_0)]$, and the analytical cumulative wall flux. Compare the midpoint sum of the exact temperature fields against the continuous sensible increment to quantify diagnostic quadrature error. Report energy errors in J/m² and as signed fractions of each respective nonzero analytical increment. A near-zero early-time denominator does not determine acceptance.

Track each $\phi=0.5$ crossing by linear interpolation. Record at initialization, first update, every 0.05 s, final/stop and at the exact time step where a cell centre changes phase assignment. Adjacent centre crossings must be measured from the active sets. Record the changed cell indices, direction, local temperature and both front positions. Running field extrema and geometry checks cover every step. Compare crossing event rates with nominal time-sample rates, normalised to the instantaneous analytical rate. Check the raw temperature arrays before interpreting energy accuracy. Use finite JSON output with provenance, time-resolved records and event timing.

Frozen-field diagnostics use the same phase update and solver trajectory. Compare the analytical derivative, the two-to-three-cell analytical secant, and the implemented integrated probe rate on an aligned logistic phase and shifted exact temperature. Then insert the computed temperature while keeping the aligned logistic phase, and finally use the computed phase. The shift aligns the exact thermal kink with the numerical crossing and is used only for diagnostics. Differences identify finite-offset bias, additional interpolation or kernel quadrature, computed thermal profile error, and sensitivity to phase deformation respectively. Record the discrete gradient-kernel integral, near-interface temperature error and excess wall flux. The decomposition is conditional on this order of substitutions and does not uniquely attribute the thermal error to the sink stencil. Time integration is checked against exact left-rule quadrature of the reference fluxes and the M2 time-step evidence. If needed, allow at most one targeted short diagnostic costing at most 15 CPU seconds. Preserve these trajectories before any correction or labelled follow-up.

## Acceptance and stop criteria

Every case must satisfy the case criteria on both halves. Final relative energy errors use the respective analytical five-second increments. For onset diagnosis only, also report the first sampled breach of accuracy tolerances at or after elapsed time 0.5 s. The transient accuracy checks do not override the final acceptance definition.

| Check | Predeclared threshold |
|---|---|
| Front accuracy | Final absolute position error ≤ 0.25% of analytical position and absolute displacement error ≤ 5% of the analytical displacement from the same start. |
| Latent heat | Final absolute error ≤ 5% of analytical latent increment. |
| Sensible heat | Final absolute error ≤ 20% of analytical sensible increment. Report the absolute error separately. |
| Energy and mass bookkeeping | At every stored sample, absolute physical and numerical-update energy residuals ≤ $10^{-8}$ J/m², and absolute phase mass residual ≤ $10^{-12}$ kg/m². Final wall heat error ≤ 1% of analytical wall heat. |
| Reflection | Sampled left/right front distances agree within $10^{-11}$ m, phase fields within $10^{-11}$ and temperature fields within $10^{-9}$ K, with the same active-set transitions on both halves. |
| Geometry | Exactly two periodic $\phi=0.5$ crossings on every advanced state, one per half away from the seam, and no phase clipping or velocity rescaling. |
| Temperature and phase bounds | Running temperatures in $[T_{\mathrm{sat}}-10^{-8},T_w+10^{-8}]$ K and phase fractions in $[-10^{-8},1+10^{-8}]$. |
| Alignment sensitivity | On each grid the difference between A and B in signed final errors is ≤ 2 percentage points for displacement, ≤ 2 for latent energy, and ≤ 15 for sensible energy, relative to each alignment's own reference. |
| Repeated crossings | Each half records at least two distinct outward single-cell transitions, with zero inward transitions and no solver stop. The instantaneous rate at transition samples and regularly stored samples is positive and within 15% of the analytical rate at the appropriate step time. At all transitions, the temperature and budget checks above apply. |

The M2 front error and finest-grid latent bias support the front and latent ceilings. The sensible ceiling is independently stricter because the similarity solution allocates about 9% of incoming heat to sensible storage, so a few percent redistribution of total wall heat can materially alter that component. The alignment allowance for sensible heat reflects the same small denominator and is evaluated independently. Round-off bounds for symmetry and budgets allow growth over 160,000 additions compared with M2 and are small relative to physical errors. The flux tolerance allows grid-scale crossing transients while ruling out a large drift. Compare trends between grids at like alignment. Two grids provide no estimate of asymptotic order.

Stop a case if the existing M2 solver detects geometry loss, nonfinite fields, or significant nonphysical extrema, or if an instrumented sample has a growing absolute physical residual above $10^{-5}$ J/m². Report the offending step, location when identifiable, and completed elapsed time. Preserve this run before any correction. A bounded final accuracy failure with a valid trajectory is retained for attribution. A GO requires all criteria. A stable but bounded miss limits M4 to the discrepancy. Uncontrolled growth, nonreproducibility or inconsistent bookkeeping gives NO-GO.

## Budget and provenance

Based on M2 CPU timings, four cases cost roughly 95 CPU seconds before instrumentation, with a five-minute allowance for runs and routine verification. Use the project venv on the local CPU. Record the executable SHA, branch, dependency versions, platform and runtime per case. No wider geometry, density or parameter campaign is in scope.
