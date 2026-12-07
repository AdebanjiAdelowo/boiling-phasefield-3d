# M13 planar Stefan flux reversal

**GO for M14 matched-density planar verification, subject to approval.**

## Provenance

M13 began at `d29cb4e` on `research/heat-flux-closure` with only the pre-existing untracked `.DS_Store`. The baseline was 105 passed and three strict expected failures. The derivation and protocol were frozen at `3ef446e` before numerical tests. The Stage A executable was `d21cd76`. Existing operators and historical evidence were preserved. [Derivation](MILESTONE_13_DERIVATION.md) · [Protocol](MILESTONE_13_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_13.json)

## Independent physical reference

The moving-coordinate temperature series solves the homogeneous heat equation in each phase. Its saturation and gradient data at the interface impose the Stefan jump. Exact time-dependent wall traces and initial cell averages come from the same analytic fields. The liquid and solid fluxes evolve from 2.8 and 1.2 W/m² to 1.2 and 2.8 W/m². At the independent zero of the differentiated flux jump, 0.25 s, the front is 0.05 m ahead of its initial position. It then retreats to its initial position by 0.5 s. Both side fluxes remain nonzero through reversal.

Across the two extreme starting alignments, the maximum independent PDE residual was \(4.70\times10^{-10}\) K/s, the maximum Stefan-jump residual \(4.45\times10^{-16}\) W/m², and the maximum global energy closure error \(4.45\times10^{-16}\) J/m². Saturation and the degree-28 versus degree-36 comparisons agreed to the recorded precision. Independent quadrature recovered the cell inventories. All reference gates passed.

## Stage A, isolated operator with prescribed motion

All six prescribed cases passed. Values are absolute error envelopes over both offsets at each grid. Individual flux errors are relative to their own nonzero reference fluxes. Net errors use absolute units throughout.

| dx (m) | Reversal-time error (µs) | Peak liquid / solid flux error (%) | Peak net error (W/m²) | Peak net error near reversal (W/m²) |
|---:|---:|---:|---:|---:|
| 1/32 | 99.53 | 0.8194 / 0.8343 | 0.03002 | 0.0006572 |
| 1/64 | 25.09 | 0.4133 / 0.4377 | 0.01521 | 0.0001648 |
| 1/128 | 6.30 | 0.2075 / 0.2240 | 0.007658 | 0.00004113 |

The net flux transitioned once from positive to negative. The signed delays decreased with refinement, and all prescribed fronts crossed at least one face in each direction. The energy budget includes the independently recorded prescribed-motion impulse, while the individual flux and temperature errors assess physical agreement. The subsequent full suite passed before any coupled code or run was started.

Across Stage A, absolute integrated heat errors were at most \(3.52\times10^{-4}\), \(2.36\times10^{-4}\), and \(5.87\times10^{-4}\) J/m² for liquid, solid, and net flux. The peak terminal temperature-profile and sensible errors were 0.157%. The largest global residual was \(1.20\times10^{-14}\) J/m² after explicitly accounting for the prescribed-motion impulse. The largest impulse was \(5.87\times10^{-4}\) J/m². The imposed geometry reproduced the exact latent excursion and returned to zero net latent change.

## Stage B, thermally driven motion

The opt-in driver uses exact initial thermal and logistic cell averages. It evaluates the two-sided thermal jump at the current numerical geometry and uses that rate in the existing normalized logistic injection. Conservative phase transport advances the phase field, and its mass sets the next thermal geometry. Half-height and local logit estimates are diagnostics. The reference supplies wall temperatures and comparison quantities. It supplies the rate only to a separate existing phase-control row.

All six coupled cases passed. Both the computed speed and the independent phase-mass increments changed sign once from advance to retreat. Each case crossed 1–6 cell faces in each direction, maintained one phase crossing, and stayed within the temperature and phase bounds. Both wall fluxes enter the physical energy residual directly. The peak physical residual was \(1.09\times10^{-13}\) J/m², and the maximum phase-mass closure residual was \(2.75\times10^{-14}\) m. The peak latent-inventory error was \(3.08\times10^{-4}\) J/m² against an exact excursion of 0.2 J/m².

| dx (m) | Reversal-time error (µs) | Reversal alignment spread (µs) | Max in-time half-height / logit / mass error (mm) | Terminal half-height / logit / mass spread (mm) |
|---:|---:|---:|---:|---:|
| 1/32 | 19.32 | 2.755 | 0.2306 / 0.1347 / 0.07709 | 0.02024 / 0.01532 / 0.004201 |
| 1/64 | 4.933 | 0.3296 | 0.1614 / 0.1188 / 0.01904 | 0.01482 / 0.008371 / 0.0004621 |
| 1/128 | 1.240 | 0.02306 | 0.1093 / 0.08637 / 0.004749 | 0.009436 / 0.004708 / 0.00006764 |

The peak liquid and solid flux errors fell from 0.819% and 0.832% on the coarsest grid to 0.207% and 0.224% on the finest. The peak absolute net-flux error within 25 ms of reversal decreased from \(1.28\times10^{-4}\) to \(8.97\times10^{-6}\) W/m². Across all coupled runs, absolute integrated heat errors were at most \(2.39\times10^{-4}\), \(6.95\times10^{-5}\), and \(3.08\times10^{-4}\) J/m² for liquid, solid, and net. The largest terminal temperature-profile and sensible errors were 0.177%. The extrema of the shifted temperature over the coupled runs were −0.88171 to +1.50236 K, consistent with the analytical initial and wall bounds. All checks used the unchanged thermal update without clipping or an energy correction. Refinement reduced the reversal delays and the error envelopes over the tested grids and offsets. These results do not establish an asymptotic order.

## CPU budget and regressions

The Stage A pilot projected 25.42 CPU seconds. Stage A used 14.68 CPU seconds including reference checks and the pilot. After the Stage A and regression gates, the conservative Stage B estimate was 66.06 CPU seconds, with 84.91 reserved separately for the final suite. The Stage B pilot projected 50.16 CPU seconds and the campaign used 31.40 CPU seconds including the pilot. The coupled executable was `6709c7f`.

The baseline, gate and final suites took 67.93, 68.19, and 69.33 CPU seconds. The final suite returned **108 passed and three strict expected failures**, with the same expected-failure identities and three new M13 tests. Prescribed-growth golden values and the existing M10 isolated checks passed. Selected M4 and M6 coarse-A replays matched all seven archived terminal fields exactly. Representative M11 advancing and M12 advancing and receding checks reproduced their archived front, latent and energy metrics exactly. A serialization error required a second run of the three short coupled replay checks. The ledger charges both attempts using the measured successful replay cost for each. Total recorded and charged CPU use was **263.02 of 420 seconds**. M1–M12 artifacts, existing tests and production defaults were preserved.

## M14 recommendation

**GO**, subject to approval, for independently derived matched-density planar repeated reversals and alignment tests with the turning point near a cell face. M13 verifies one smooth reversal from advance to retreat, with fixed material properties, exact finite-domain wall traces, two starting offsets and three grid spacings. It leaves sensitivity to multiple physical turns, a turn that coincides with a face, and more general wall forcing unresolved. Keep the per-side flux and physical energy checks and continue reporting phase-mass, half-height and logit front errors separately.
