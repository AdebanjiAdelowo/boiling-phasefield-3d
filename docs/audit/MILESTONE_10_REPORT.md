# M10 isolated two-sided planar Stefan verification

**Decision: GO for the next staged M11 verification, subject to approval.**

## Provenance and scope

M10 began at `686dbcb` on `research/heat-flux-closure`. The working tree contained only an untracked `.DS_Store`. The baseline reproduced 93 passes and three strict expected failures. The derivation and protocol were committed at `f1b3840` before M10 numerical testing. The isolated campaign ran from `521a622` using Python 3.12.2, NumPy 2.5.5 and local arm64 CPU. The existing M4 operator, phase transport, and logistic kernel default were preserved. [Protocol](MILESTONE_10_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_10.json)

## Sign, energy and implementation

The higher-enthalpy phase lies to the left. Both fluxes point along +x, with \(q_j=-k_j\partial_xT_j\). Matched density permits stationary bulk phases. The interface temperature is continuous at saturation, so the moving-boundary sensible terms vanish when the inventories are measured relative to saturation. The enthalpy jump gives \(\rho L_h\dot s=q_1-q_2\). Incoming heat exceeding the right-side outflow advances melting. Excess right-side outflow reverses the sign and gives solidification.

The opt-in `TwoSidedStefan1D` stores two per-cell sensible inventories and applies the existing M4 merged cut-cell update independently in each phase, in reflected coordinates on the right. A merged volume stays at least half a cell thick. The operator reports both fluxes, the signed Stefan velocity and the prescribed-motion impulse \(J=\rho L_h\Delta s-\Delta t(q_1-q_2)\). The step counts the geometry-based latent change once. The budget is sensible plus latent change equal to net boundary heat plus \(J\). The update accepts externally prescribed geometry and endpoint temperatures. [Derivation](MILESTONE_10_DERIVATION.md) · [Operator](../../src/two_sided_stefan.py)

## Stationary, one-sided and manufactured flux checks

All 90 linear cases passed, including 18 stationary cases and 18 left-only comparisons with M4. Flux pairs covered balanced conduction, both signs of latent transfer and zero flux on either side, with unequal conductivity and heat capacity. The grid included face alignment and cut fractions within \(2^{-20}\) of each end.

- The balanced fields gave zero stationary inventory change. The computed velocities for net melting and solidification reproduced +0.2 and −0.2 m/s to within \(8.33\times10^{-17}\) m/s across the manufactured tests, below the diagnostic floor.
- Both individual fluxes agreed with the independently integrated linear fields within \(2.22\times10^{-16}\) W/m². The left-only update agreed exactly with M4 at matched geometry and properties, including its sensible update, displacement and interface flux. The inactive phase contributed zero flux and sensible inventory.
- The maximum combined energy residual was \(1.95\times10^{-16}\) J/m², below the preregistered \(10^{-13}\) J/m² diagnostic floor.

## Traveling reference, alignment and refinement

All 24 prescribed traveling cases passed against an exact heat-equation and Stefan-jump solution. Its analytical boundary integrals closed the continuous energy balance to within \(4.44\times10^{-16}\) J/m². The interface moved 0.125 m in each direction over 0.625 s, traversing 2, 4 or 8 faces depending on resolution. Four offsets were used at each grid spacing. Errors below are maxima over offsets and, for interface heat, over both phases. Alignment spread is the larger of the two ranges of signed integrated relative flux errors across offsets.

| Motion | Cells | Integrated interface heat error | Alignment spread | Terminal sensible inventory error |
|---|---:|---:|---:|---:|
| Melting | 16 | 0.03437% | 0.008568% | 0.09347% |
| Melting | 32 | 0.007607% | 0.001166% | 0.02286% |
| Melting | 64 | 0.001760% | 0.0001544% | 0.005630% |
| Solidification | 16 | 0.01941% | 0.004063% | 0.08527% |
| Solidification | 32 | 0.004514% | 0.0005562% | 0.02013% |
| Solidification | 64 | 0.001086% | 0.00007435% | 0.004881% |

The maximum absolute error in time-averaged interface flux was \(4.81\times10^{-4}\) W/m². The largest instantaneous relative interface flux error was 1.215%. The maximum endpoint heat integral error was \(3.21\times10^{-4}\) J/m². The largest integrated Stefan-jump mismatch was \(3.32\times10^{-4}\) J/m², or 0.0664% of the exact latent transfer. These are discretization errors, distinct from the much smaller algebraic balance residuals. Refinement reduced the error envelopes and alignment spread in both directions. The study does not establish an asymptotic order.

## Repeated crossings and conservation

The 32-cell reversal test advanced and retreated across four faces in each direction, returned to its exact starting face, and ended with zero net latent inventory change. Its prescribed-motion impulse was +0.160673 J/m², balancing the discrepancy between the imposed zero net displacement and the integrated signed flux jump. The test measures conservative remapping under forced reversals.

Across traveling and repeated-crossing runs, the largest local finite-volume residual was \(1.46\times10^{-17}\) J/m² and the largest per-phase step residual was \(3.38\times10^{-17}\) J/m². The maximum cumulative residual was \(8.60\times10^{-15}\) J/m². All were below the diagnostic floor. Every temperature stayed finite and retained its expected phase sign. The largest magnitude relative to the running maximum imposed boundary magnitude for its phase was 0.9863. These checks exercised reconstruction across moving cut cells, including shrinking and growing phase segments.

## Cost, regression and historical reproduction

The 200-step fine-grid timing pilot projected 58.06 CPU seconds, including its safety factor. The complete isolated campaign used 33.68 CPU seconds, including the pilot and preliminary linear cases, against a ceiling of 300. The historical replays used a further 14.27 CPU seconds.

The M4 central-kernel and M6 logistic-kernel replays each used their archived coarse alignment A at age 30 s, 0.5 mm, 125 µs and a five-second horizon, with exact temperature cell averages. All seven checked terminal fields matched both archives exactly, including the two fronts, mass and the energy fields. M4 used its original lightweight observer. Existing test files, the prescribed-growth golden values and the M1–M9 evidence were preserved.

The unchanged baseline took 92.83 CPU seconds. The final full suite took 90.43 CPU seconds and reported **99 passed and three strict expected failures**, including six new isolated tests. Expected failures retained the same test identities and reasons. The prescribed-growth golden test passed. Total CPU use including both full suites and replays was 231.21 seconds.

## Recommendation for M11

**GO** for an independent positive-age Neumann reference on the isolated operator with a prescribed interface trajectory. Use its nonconstant front speed and distinct diffusivities to test time-varying heat partition, then consider phase-field coupling under separate approval and after the isolated gate passes. The M10 evidence covers equal density, planar geometry, fixed material properties, one merge threshold and the tested time-step and interface-speed ranges. The traveling reference is exact, while the direction-reversal test uses prescribed forcing. Performance with a thermally evolved front, near external walls, or when coupled to a diffuse phase field remains to be established.
