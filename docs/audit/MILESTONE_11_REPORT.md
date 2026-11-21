# M11 independent Neumann verification

**GO for M12 planar verification, subject to approval.**

## Provenance

M11 started from `34bfc1b` on `research/heat-flux-closure` with only the existing untracked `.DS_Store`. The baseline suite returned 99 passes and three strict expected failures. The physical parameters, diagnostics, tolerances and budget gates were committed at `6591371` before numerical testing. Stage A ran from `002975f`. Prior evidence and production solver defaults were preserved. [Protocol](MILESTONE_11_PROTOCOL.md) · [Numerical evidence](../../scripts/heatflux_audit/results/milestone_11.json)

## Independent reference

The reference uses a hot liquid to the left, cold solid to the right, and a flux convention positive along +x. The positive melting speed follows from the left-minus-right flux jump divided by volumetric latent heat. A bracketed scalar solve gave λ = 0.5242562084398129. The dimensionless root residual was \(1.11\times10^{-16}\), the dimensional jump residual was \(1.33\times10^{-15}\) W/m², and independently integrated phase heat balances closed within \(2.22\times10^{-16}\) J/m². The solid-side flux is 33.76% of the liquid-side flux. Unit tests checked one-sided derivatives, saturation and endpoint temperatures, and analytical inventories against spatial quadrature.

The positive-age start preserves the exact cut-segment average and avoids the singular initial speed. At the reference alignment, the exact outlet trace at 2 m differs from the far-field temperature by 0.00687 K initially and 0.03847 K at the end. Using that trace preserves the exact semi-infinite solution restricted to the finite domain. Its nonzero outlet flux enters the energy budget. [Derivation](MILESTONE_11_DERIVATION.md)

## Stage A, prescribed analytical motion

All nine runs met the numerical gates. Values are absolute relative errors in percent, maximized across the three offsets. Flux columns give liquid, solid and signed jump, respectively. Profile and sensible columns report the larger phase error.

| dx (m) | Peak flux errors (%) | Integrated heat errors (%) | Terminal temperature L1 (%) | Sensible-change error (%) | Max integrated alignment spread (percentage points) |
|---:|---:|---:|---:|---:|---:|
| 1/32 | 1.397, 1.234, 2.434 | 0.03931, 0.02051, 0.06979 | 0.02054 | 0.07950 | 0.002500 |
| 1/64 | 0.707, 0.623, 1.231 | 0.009989, 0.004945, 0.01750 | 0.005307 | 0.02064 | 0.0004767 |
| 1/128 | 0.356, 0.313, 0.619 | 0.002476, 0.001222, 0.004350 | 0.001313 | 0.005057 | 0.00009465 |

The per-side errors, jump error, sensible partition error and alignment spread decreased with refinement. The study does not establish an asymptotic order. Cases crossed 5, 11 and 22 faces respectively, all outward. Observed minima and maxima were [0, 1.9874] K in liquid and [−0.34303, 0] K in solid, within both physical phase intervals. Latent inventory followed the imposed trajectory. The largest cumulative imposed-motion impulse was \(4.90\times10^{-4}\) J/m². Accounting for that impulse, the maximum global residual was \(8.49\times10^{-15}\) J/m². Phase and local residual maxima were \(1.45\times10^{-14}\) and \(6.94\times10^{-18}\) J/m². These residuals measure algebraic conservation. The per-side heat errors quantify the independent physical comparison.

## Stage B, thermally driven phase-field motion

Stage A passed the regression gate at 102 passes and three strict expected failures. Before implementing Stage B, 174.87 CPU seconds were spent, 17.05 were projected for coupling, and 99.49 were reserved for the final suite. Stage B ran from `2ec18cb`.

The opt-in planar driver evaluates the two interface fluxes at the current numerical geometry. Their jump supplies the rate for normalized logistic injection, alongside the existing conservative Allen–Cahn transport. The new phase mass sets the next thermal geometry. The exact right trace is supplied as a boundary condition, and the analytical rate feeds the comparator only. The driver uses one planar interval, so there is no mirrored symmetry check. All six coupled cases passed.

| dx (m) | E1 range (mm) | E1 offset spread (mm) | E2 range (mm) | E2 offset spread (mm) | Peak flux errors (%) | Integrated heat errors (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 1/32 | +0.2464 to +0.3455 | 0.09914 | +0.06086 to +0.06348 | 0.002623 | 1.397, 1.232, 2.434 | 0.02084, 0.009294, 0.03620 |
| 1/64 | +0.08717 to +0.1844 | 0.09722 | +0.01552 to +0.01626 | 0.0007463 | 0.707, 0.622, 1.231 | 0.005498, 0.002234, 0.009327 |

E1 uses the interpolated half-height position and E2 uses phase inventory. At fixed grid and offset, the coupled and prescribed-rate values of E1−E2 differ by at most 0.98 μm. The phase-only comparator's E2 bias from left-endpoint temporal integration is +7.79 to +8.36 μm at 1/32 m and +2.02 to +2.09 μm at 1/64 m. The larger coupled E2 error reflects the additional thermal rate error. These results attribute the larger E1 offset variation primarily to front shape. The E1 range across offsets remains about 0.10 mm at both coupled spacings even though its maximum absolute error falls.

The last evaluated numerical speed was 0.4001 to 0.4070 m/s, within \(1.60\times10^{-4}\) m/s of the matching reference speeds. The peak terminal profile and sensible-change errors were 0.01175% and 0.04594%. The maximum latent energy error over the trajectories was \(2.79\times10^{-4}\) J/m². The peak physical energy residual was \(1.38\times10^{-14}\) J/m², calculated directly from sensible plus latent change and the two boundary heats. Maximum phase-mass balance error was \(2.17\times10^{-15}\) m. All cases kept one phase half-height crossing, bounded phase and temperature, and five or eleven outward thermal face crossings. The driver introduces no clipping or heat correction.

## Budget, regression and preservation

The Stage A pilot projected 23.77 CPU seconds. Stage A used 15.93 CPU seconds including its pilot, and Stage B used 8.33. Historical replay cost 9.89 CPU seconds. The selected M4 and M6 coarse alignment A replays matched all seven archived terminal fields exactly. M10 reproducibility was checked through the existing isolated regression tests for flux signs, thin cuts, crossings and the stability limit. All M1–M10 artifacts, production code and pre-existing tests remained unchanged.

The baseline took 79.59 CPU seconds and the Stage A gate suite took 69.46. The final suite took 69.83 CPU seconds and finished with **103 passed and three strict expected failures**. The existing prescribed-growth golden tests passed. The final suite includes the three new reference checks and one coupled regression. Total recorded CPU use was **253.03 of 420 seconds**, including both campaigns, the pilot, replays and all three full suites.

## Recommendation for M12

**GO** for a broader matched-density planar verification matrix, subject to approval. Both preregistered stages ran and passed. A next gate can vary the two-sided heat partition and examine the range of half-height alignment errors on finer grids. M11 evidence covers one pair of phase properties, one advancing Neumann family, a short positive-age interval, three offsets and two coupled spacings. The exact outlet trace is part of the benchmark. A physical finite-domain boundary with a different trace would define a different problem. The results establish isolated and coupled agreement in this planar setting.
