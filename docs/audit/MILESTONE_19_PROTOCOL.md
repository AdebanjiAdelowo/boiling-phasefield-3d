# M19 protocol (preregistered; NOT executed)

**Status: written for approval only. No M19 code exists and nothing has been run.** M19 is independent of the radial work ([dependency check](M19_DEPENDENCY_CHECK.md)).

## Objective

Add an **opt-in** route to `src/solver.py` `run_2d(mode='heat_flux')` that passes the analytical Cartesian Stefan benchmark of Roccon (2025) §3.2. The defaults and the three strict expected failures stay unchanged.

## Planned change to `src/` (the first aimed at the general heat-flux path)

- **Interface.** A new keyword `planar_cutcell=None` on `run_2d`, taking a `PlanarCutCellOptions` dataclass in a new module, `src/planar_heatflux.py`. Only the opt-in branch is touched.
- **When selected**, for a transversely uniform planar front on a non-periodic $x$-domain, the route:
  - applies the verified planar two-sided cut-cell operator `TwoSidedStefan1D` row-wise. For Roccon's one-sided case the liquid side is held saturated, which reduces it exactly to the M4 one-sided operator (M10)
  - uses a Dirichlet hot wall at $x=0$ and a saturated outlet at $x=L_x$, replacing the periodic wrap
  - advances the phase field by the conservative Allen–Cahn update, with zero phase flux at both ends and the normalised logistic source driven by the computed jump
  - uses a run-time mobility $\gamma=|v_0|$ from the initial computed jump
  - lets the thermal geometry follow the per-row phase-mass front
  - bypasses the legacy grid-point closure, the legacy $S_T$ input and the periodic energy stencil; velocity stays zero for matched density

  The route refuses non-uniform rows, unequal densities, nonzero velocity or surface tension.
- **Unchanged.** All defaults, the legacy path, the mirrored option and every existing test.

## Benchmark (the gate)

| Item | Value |
|---|---|
| Properties | Roccon §3.2, `scripts/heatflux_audit/_common.stefan_params`: $\rho=1$, $c_p=200$, $k=0.005$, $h_{lv}=10^4$, $T_w=10$ K, $T_{\text{sat}}=0$, St = 0.2, matched densities |
| Domain | $L_x=0.2$ m, $N_y=4$ |
| Start | the exact similarity state at $t_0=24.7$ s (as Phase 0), with exact cell averages |
| End | $t=60$ s, with reports at 28, 40 and 60 s |
| Reference | `StefanReference` in `src/stefan1d.py`, an independently verified similarity solution |
| Grids | $N_x\in\{100,141,200,283,400\}$, i.e. $\Delta x$ from 2 mm to 0.5 mm in ratios of about $\sqrt2$ |
| Time step | $\Delta t=0.075\,\Delta x^2/\alpha$, with positivity enforced by the operator |

**Exact checks (every grid).**

- energy residual and phase-mass closure within the round-off bound $4nuX$
- minimum temperature ≥ $T_{\text{sat}}-4nu\,T_w$, i.e. no undershoot
- a single $\phi=1/2$ crossing per row, with all rows bitwise identical
- positivity margin ≥ 0
- no clipping and no velocity rescaling

**Accuracy (relative to the grid-converged error, as M18c and M18d).** For the phase-mass front position, wall heat, latent heat and sensible heat:
$$
e(h)\le2\,e(h_{\min})(h/h_{\min})^2\ \text{on every grid},\qquad \text{fitted order}\in[1.7,\,2.5].
$$
The required order 2 comes from M4 (isolated, 1.97–2.13) and the M11–M16 accumulated metrics. The pointwise interface-flux order is reported with its CI. It is expected to be about 1, and a lower bound below 0.7 is stated as such.

**Comparison with the blocker.** At $N_x=200$, the errors at 28 s and 40 s are reported next to the Phase 0 default-path values (−25.5 %, +23.6 %, −39.0 K).

**Regression.** Full suite: all current tests pass, the 3 strict xfails are unchanged, and the warnings are unchanged. New tests cover the route, its refusal conditions and the default-path invariance (golden values bitwise).

## Decision rule

- **GO** (for considering a default switch, which would be a separate decision): every exact check and every accuracy criterion passes on all five grids, and the regression suite is clean.
- **NO-GO:** otherwise. The default is not changed in M19 in either case.

## Budget

A ceiling is to be set at approval, from a 400-step pilot at $N_x=400$. The estimate is 300–600 CPU s, dominated by the 400-cell grid over 35 s of simulated time.
