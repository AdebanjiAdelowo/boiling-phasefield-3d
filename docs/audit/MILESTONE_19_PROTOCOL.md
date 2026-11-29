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

---

## Amendment A (committed before any M19 code or run; supersedes the sections above where they conflict)

**A0. Grids, step and mobility (aligned with item a).**

- Every gate run uses the README failing case's physical and numerical parameters: Roccon §3.2 properties (`stefan_params`), $L_x=0.2$ m, $N_y=4$, $t_0=24.7$ s, $\varepsilon=1.5\Delta x$, and the `SimParams` default mobility $\gamma=0.1$ m/s. The earlier $\gamma=|v_0|$ is withdrawn.
- **Refinement grids:** $N_x\in\{100,141,200,283,400\}$, with $\Delta t=5\times10^{-4}\,(\Delta x/1\,\text{mm})^2$ s. So $\alpha\Delta t/\Delta x^2=0.0125$ on every grid, and $N_x=200$ uses exactly $\Delta t=5\times10^{-4}$ s.
- **Horizons:** the refinement runs go from $t_0$ to 40 s, giving the report times 28 and 40 s. Case A goes to 60 s.
- **Initialization:** the exact similarity state at $t_0$ as cell averages. Temperature uses `src.cutcell_stefan.similarity_cell_averages`. The phase is the logistic cell averages, mass-matched so that $\Delta x\sum\phi=\delta(t_0)$.

**A1 (item a). Gate case A, the README failing case through the opt-in route.**

- $N_x=200$, $N_y=4$, $\Delta t=5\times10^{-4}$ s, $\gamma=0.1$ m/s, $\varepsilon=1.5$ mm, from $t_0=24.7$ s to 60 s.
- Case A must pass every exact check below over the full 60 s.
- Its state at 40 s must be **bitwise identical** to the $N_x=200$ refinement run (a determinism check).
- Its phase-mass front error at 28, 40 and 60 s must each be ≤ $2\times$ the maximum front error of the $N_x=200$ refinement run over [24.7, 40] s, plus an absolute floor of $10^{-9}$ m. This guards against late-time growth.
- The errors at 28 and 40 s are reported next to the Phase 0 default-path values (−25.5 %, +23.6 %, −39.0 K), for the $\phi=1/2$ crossing (the Phase 0 metric) as well as the phase-mass front.
- **Diagnostic case A-raw (not gated):** the identical Phase 0 input arrays ($\phi_0$ and $T_0$ point-sampled at nodes $x=i\Delta x$), fed verbatim to the route. This records the half-cell convention offset that would otherwise be hidden.

**A2 (item b). Temperature bound (mandatory, every gate run, every step).** The physical minimum of the initial and boundary data is $T_{\text{sat}}$; the maximum is $T_w$. Require
$$
T_{\text{sat}}-\tau\le T\le T_w+\tau,\qquad \tau=4\,n_{\text{steps}}\,u\,(T_w-T_{\text{sat}}),\quad u=2^{-53}.
$$
The minimum and maximum are taken over all cells, rows and steps.

**A3 (item c). Matched densities only.** M19 covers **matched densities only**. The route refuses $\rho_l\neq\rho_v$, nonzero initial velocity and $\sigma\neq0$. This will be stated in the report. No unequal-density case is run.

**A4 (item d). Regrouping log and no front reversal.**

- Every interface control-volume regrouping, in either phase, is logged with step, time, front position, face distance and the group indices before and after.
- Every step must satisfy $s^{n+1}\ge s^n$, where $s$ is the phase-mass front.
- Any decrease is a **protocol violation**. It is reported with its time and size, not absorbed, and it fails the gate.

**A5 (item e). Norm-based flux diagnostic (diagnostic only).** Alongside the pointwise peak relative interface-flux error, report the **time-RMS** of the relative interface-flux error over each run. Its order is reported with its 95 % CI, and it is not gated. The pointwise order is reported with its CI. A lower bound below 0.7 is stated explicitly and not counted as a pass.

**A6 (item f). Accuracy gates with absolute floors (refinement, mandatory).** For each metric, on every grid,
$$
e(h)\le2\,e(h_{\min})\,(h/h_{\min})^2+f ,
$$
and the fitted order (least squares, log e against log h, 5 grids) must lie in $[1.7,\,2.5]$.

| Metric | Definition | Floor $f$ |
|---|---|---|
| Phase-mass front | $\max|s-\delta|$ over records every 0.5 s and at 28 and 40 s | $10^{-9}$ m |
| Wall heat | relative error at 40 s against `cumulative_wall_heat` | $10^{-9}$ |
| Latent heat | relative error at 40 s against `latent_energy` | $10^{-9}$ |
| Sensible heat | relative error at 40 s of $\Delta E_{\text{sens}}$ against `stored_energy` | $10^{-9}$ |

If an error falls below its floor on every grid, it passes by the floor, and its order is reported as not determinable.

**A7. Exact checks (every gate run).**

- energy residual, without an impulse term (sensible + latent − wall heat), ≤ $4nuX$, with $X=$ the stored energy plus the accumulated wall heat
- the prescribed-motion impulse ≤ $4nuX$
- phase-mass closure ≤ $4\,n\,N_x\,u\,\delta(t_0)$
- the A2 temperature bound
- a single $\phi=1/2$ crossing per row at every record
- all rows bitwise identical at every record
- no front reversal (A4)
- no exception from the operator's positivity limit

**A8. Budget.** The total M19 ceiling is **600 CPU s**, including development and smoke runs, pilots, the gate runs, new tests and the final suite. A 400-step pilot at $N_x=400$ is run first. If the projection plus 1.5× headroom plus a 110 s suite reserve exceeds the remaining budget, stop and report; do not cut grids.

**A9. Decision.**

- **GO:** Case A and all five refinement runs pass every exact check and every accuracy gate, and the full suite passes (all tests, the 3 strict xfails unchanged, only the 1 known warning).
- **NO-GO:** otherwise. Defaults are unchanged either way.
