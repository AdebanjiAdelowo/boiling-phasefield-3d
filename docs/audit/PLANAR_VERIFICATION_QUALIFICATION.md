# Planar verification qualification

## Qualification

**Strong to Discuss — conservative matched-density planar Stefan verification within the demonstrated benchmark envelope.**

This is a statement about **numerical verification**: agreement of the discrete method with mathematical references of the model equations. It is **not experimental physical validation**. No comparison with measured boiling, melting or solidification data has been made.

## What the qualification covers

The covered numerical method has three parts:

- the opt-in conservative moving cut-cell thermal operator, in its one-sided form (`src/cutcell_stefan.py`) and two-sided form (`src/two_sided_stefan.py`)
- its coupling to the conservative Allen–Cahn phase field with the normalised logistic source kernel: the one-sided mirrored path in `src/mirrored_stefan.py`, and the two-sided audit-harness driver in `scripts/heatflux_audit/`
- exact cell-average initialization

The covered physical setting has all of the following:

- matched densities, no flow and no surface tension
- a planar interface
- saturation temperature at the interface
- constant phase properties
- Dirichlet walls

Within that setting, the tested configurations are listed in the [summary](PLANAR_STEFAN_VERIFICATION_SUMMARY.md) §4.

## Supporting evidence

| Pillar | Evidence | Where |
|---|---|---|
| Analytical references | One-phase similarity Stefan (M2–M9); exact travelling waves (M10); two-phase Neumann (M11); advancing Neumann and receding travelling wave (M12) | Summary §3b |
| Independent forward numerical references | Front-fixed Chebyshev–Radau solver with no `src/` imports. It recovers M11 and M12 analytically to $10^{-12}$ or better, with uncertainty at most $1.7\times10^{-12}$ m over seven configurations and up to 3.1 s | Summary §7 |
| Conservative thermal transport | Global energy residual at round-off over every run (at most $2\times10^{-12}$ J/m² two-sided, $1.05\times10^{-10}$ J/m² over 160 000 one-sided steps); local residuals at most $10^{-17}$ J/m²; temperatures inside the physical envelope with no clipping | Summary §5 |
| Advancing and solidifying interfaces | Melting and solidification travelling waves (M10); receding solidification (M12); sign-correct benchmark recovery (M15, M16) | M10, M12, M15, M16 |
| Repeated physical reversals | One (M13) and two (M14) inversely constructed reversals; two (M15) and six (M16) emerging from wall forcing. All reproduced coupled, in order and with no spurious events | Summary §3c, §3d |
| Long-duration robustness | 3.1 s, three forcing cycles, nine grids. Per-cycle front error bounded and decreasing; no superlinear growth | M16 §6 |
| Material-property sensitivity | Conductivity ratio 4, diffusivity ratio 2.67, liquid-side Stefan number 0.40 and 1.88. Each case passed prescribed and coupled comparisons | M16 §3, §4 |
| Reproducible archived evidence | Per-milestone protocols frozen before runs, JSON evidence with provenance, CPU ledgers, and 126 regression tests with 3 strict expected failures. M17 checked integrity without reruns | `milestone_17.json` |
| Explicit limitations | Eighteen registered limitations and the failed and amended criteria | [Limitations register](PLANAR_VERIFICATION_LIMITATIONS.md) |

## What the qualification does not cover

- **The complete 3D boiling project remains unverified.** `run_3d` has no heat-flux mode, and no 3D phase-change benchmark exists.
- **The general 2D heat-flux pathway** (`run_2d(mode="heat_flux")`, the library defaults) failed its benchmark in Phase 0 and is unverified. Its defects remain encoded as strict expected failures.
- **The full Roccon (2025) formulation is not validated or verified** here. The verified operator discretises the sharp-interface Stefan problem and matches the diffuse model only through integrated identities.
- Curved interfaces, unequal densities and expansion with pressure projection, flow, surface tension, and wall-forcing or property ranges outside the tested set are not covered.
- **No general convergence order is established.** Observed orders are benchmark-specific.

## Why "Strong to Discuss"

- **Why the evidence is strong.**
  - Multiple independent reference classes agree.
  - Protocols were frozen before runs, and failures were kept visible.
  - Conservation holds at round-off.
  - Errors shrink consistently under refinement.
  - The one systematic first-order effect has a derived and measured mechanism.
- **Why it is only "to discuss".** The scope is narrow (planar, matched density) and the configurations are limited. Several properties are characterized rather than removed. Discussion means presenting this as a verified component and its documented limits, not as a validated boiling solver.
