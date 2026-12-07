# How the radial work (M18a–M18c) relates to the `run_2d(mode='heat_flux')` blocker

## The blocking problem

`run_2d(mode='heat_flux')`, with its **default** settings, does not reproduce the analytical Cartesian Stefan benchmark (Roccon 2025, §3.2).

The figures usually quoted, 5.7 % error at t = 28 s, 24 % at t = 40 s and an undershoot to −0.97 K, are historical. They were never reproduced: no script was committed and the configuration is unknown ([Phase 0](PHASEFIELD_CONTINUATION_BASELINE.md) §5.2). The best reconstruction of that run gives −25.5 % at 28 s, +23.7 % at 40 s, a minimum temperature of −39 K and a fragmented interface. The conclusion is the same either way: the default path fails.

Phase 0 found four independently sufficient causes:

1. **Closure.** The grid-point closure integrates to about 0.17 of the exact rate (M1).
2. **Mobility.** The default mobility of 0.1 m/s fragments the front.
3. **Spurious latent source.** The latent-source input $S_T$ produces the undershoot. It is still a strict xfail.
4. **Boundary-value problem.** A periodic grid has no heated wall or outlet, so the run is not the Stefan boundary-value problem.

## What already exists for the planar Cartesian benchmark

Each cause has a verified opt-in remedy, but **none is the default**:

- `run_2d(mode='heat_flux', heat_flux_closure='probe', mirrored_stefan=MirroredStefanOptions(thermal_operator='cutcell'))` uses:
  - a heated internal wall with a saturated seam (M2)
  - the conservative cut-cell interface flux (M4)
  - cell-average initialization (M5)
  - the logistic source (M5–M7)
  - a mobility tied to the front speed (M2, M3)
- That route reproduces the one-sided planar benchmark. Over 5 s at 0.25 mm it is within 0.008 % for latent, sensible and wall heat, with no undershoot (M4–M9).
- The two-sided planar operator and coupling are verified too (M10–M16), but only in an audit driver, not in `run_2d`.

## Where the radial work fits

The default path must eventually handle interfaces that are curved or not aligned with the grid. Two planar ingredients are not valid there:

- **Flux formula.** Applied to a curved front, the planar formula has a first-order error, κV/6, *even at steady state*. M18a measured it at 0.995–1.000 × κV/6. Log-distance flows remove it, which was verified in M18a and M18b.
- **Phase-field source normalisation.** The planar normalisation and the half-height front are not valid in curved geometry. The source must be area-weighted, and the mass front is offset from φ = 1/2 by about π²κε²/6. Both are being tested in M18c.

The radial cylinder is the smallest setting where these geometric terms can be verified independently. **It is not on the critical path for the planar Cartesian benchmark itself.** It is on the critical path for curved two-dimensional interfaces.

## First planned change to `src/` for the blocker

- **When.** M19, subject to approval. Earlier `src/` changes were opt-in components added in M1–M10 and M18a; M19 would be the first change aimed at the default general path.
- **What.** Add an **opt-in** route in `src/solver.py` `run_2d(mode='heat_flux')` for transversely uniform planar fronts on a non-periodic heated-wall and outlet domain. It would use:
  - the verified two-sided cut-cell operator (`src/two_sided_stefan.py`)
  - the area-normalised logistic source
  - the run-time mobility γ = |v₀|

  It would bypass the legacy grid-point closure, the $S_T$ input and the periodic wrap.
- **Verification.** Inside `run_2d`, against the §3.2 analytical benchmark, with the strict xfails and the defaults unchanged.
- **Default switch.** Making it the default would be a separate decision after that verification. Curved 2D Cartesian interfaces would follow M18c.
