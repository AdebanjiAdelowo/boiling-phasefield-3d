# M19 dependency check: does the planar `run_2d` route depend on M18a–M18c?

**Conclusion: no.** M19 is an opt-in `run_2d(mode='heat_flux')` route built on the planar two-sided cut-cell operator. It needs nothing from M18a–M18c beyond what M4–M16 already verify, so it is **independent of the radial follow-up (M18d)**.

| M19 ingredient | Where it is verified | Radial work needed? |
|---|---|---|
| Two-sided planar cut-cell thermal operator, `src/two_sided_stefan.py` | M10 (manufactured and travelling waves); M11–M16 (analytical, inverse and forward references; coupled; 3.1 s and six reversals) | No |
| One-sided reduction for the Roccon §3.2 benchmark (saturated liquid, zero liquid-side flux) | M10: the left-only update equals the one-sided M4 operator *exactly*; M4–M9 verify the one-sided benchmark itself | No |
| Normalised logistic phase source | M5–M7 (planar normalisation, default since M7), used coupled in M11–M16 | No. M18c's area-weighted rule reduces to the planar rule when $A_i=\Delta x$; M18c found nothing that invalidates the planar rule in planar geometry |
| Cell-average initialization | M5 (amendment A1) | No |
| Mobility tied to the initial front speed | M2–M3 (one-sided), M11–M16 (two-sided) | No |
| Coupling order (read the jump, inject, move the thermal geometry to the phase-mass front) | M11–M16 audit driver (`scripts/heatflux_audit/m11_coupled.py`) | No |
| Log-distance flows, area-weighted source, mass-equivalent radius (M18a–M18c) | Radial only | Not used in planar geometry |

**What M19 adds** is integration work that no milestone has verified. It must be verified within M19:

- a non-periodic wall and outlet treatment in the $x$-direction inside `run_2d`, instead of the mirrored seam of M2
- row-wise application of the 1-D operator on a transversely uniform 2-D grid
- bypassing the legacy closure, the $S_T$ input and the periodic wrap only when the opt-in route is selected

None of this involves curvature, so the M18d outcome cannot change M19's prerequisites. Curved 2-D interfaces, which would need the radial results, are outside M19.
