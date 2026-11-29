# M19 opt-in planar cut-cell route for `run_2d(mode='heat_flux')`

**GO.** Every gate run passed every exact check and every accuracy gate of [Amendment A](MILESTONE_19_PROTOCOL.md). Case A, which uses the README failing case's parameters through the new route, passed its determinism and late-time gates. The full suite is clean. **Defaults are unchanged**, and the route is opt-in. **Scope: matched densities only.** The route refuses unequal densities, nonzero velocity, surface tension and non-uniform rows; no unequal-density case was run.

## Provenance

M19 started at `6a5065d`. The protocol amendment (`677b180`) was committed before any M19 code or run.

**`src/` change** (the first aimed at the general heat-flux path):

- a new module, `src/planar_heatflux.py`
- in `src/solver.py`, a new keyword `planar_cutcell=None`, its docstring, and one early dispatch block

The default branch of `run_2d` is textually unchanged below the dispatch block.

**What the route composes** (all existing, verified pieces):

- `TwoSidedStefan1D` (M10–M16), applied row-wise
- `phase_rhs_1d` (`src/stefan1d.py`), with zero end fluxes
- the normalised logistic `source_kernel` (M5–M7)
- a hot Dirichlet wall at $x=0$, with saturated liquid to $L_x$

The thermal geometry follows each row's phase-mass front. The legacy closure, the $S_T$ input and the periodic wrap are bypassed, and nothing is clipped. [Evidence](../../scripts/heatflux_audit/results/milestone_19.json) · [Dependency check](M19_DEPENDENCY_CHECK.md)

## Gate results

**Setup** (Amendment A0). Roccon §3.2 properties, $L_x=0.2$ m, $N_y=4$, $\gamma=0.1$ m/s (the `SimParams` default), $\varepsilon=1.5\Delta x$, $\Delta t=5\times10^{-4}(\Delta x/1\text{ mm})^2$ s, start at $t_0=24.7$ s from exact cell averages. The refinement runs go to 40 s; Case A goes to 60 s.

| $N_x$ | Δx (mm) | Steps | Front max error (m) | Wall heat | Latent | Sensible | Peak flux | RMS flux | Min superheat (K) | Energy | Impulse | Mass | Regroupings | Reversals |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 2.000 | 7650 | 1.33e-6 | 1.44e-4 | 2.84e-4 | 1.27e-3 | 5.0e-3 | 7.1e-4 | 0 (τ = 3e-11) | 1.5e-12 | 4.3e-13 | 5e-17 | 2 | 0 |
| 141 | 1.418 | 15209 | 6.45e-7 | 7.28e-5 | 1.44e-4 | 6.47e-4 | 4.2e-3 | 4.3e-4 | 0 | 4.2e-13 | 3.4e-13 | 3e-17 | 3 | 0 |
| 200 | 1.000 | 30600 | 3.17e-7 | 3.64e-5 | 7.64e-5 | 3.70e-4 | 5.0e-3 | 2.9e-4 | 0 | 3.1e-12 | 4.5e-13 | 7e-17 | 4 | 0 |
| 283 | 0.707 | 61268 | 1.57e-7 | 1.80e-5 | 3.77e-5 | 1.82e-4 | 2.0e-3 | 1.4e-4 | 0 | 1.4e-12 | 1.1e-12 | 1e-16 | 5 | 0 |
| 400 | 0.500 | 122400 | 7.56e-8 | 9.00e-6 | 1.79e-5 | 8.12e-5 | 3.0e-3 | 9.8e-5 | 0 | 7.3e-11 | 5.6e-11 | 6e-15 | 9 | 0 |
| **Case A** (200, to 60 s) | 1.000 | 70600 | 3.95e-7 | 3.05e-5 | 4.46e-5 | 1.12e-4 | 5.0e-3 | 2.3e-4 | 0 | 8.1e-12 | 9.6e-13 | 1e-16 | 9 | 0 |

Heat errors are relative to the exact values at the end of each run. Flux errors are relative.

**Exact checks** (A7), all runs:

- energy, impulse and mass within $4nuX$
- the **temperature bound**: the minimum superheat is exactly 0, against a tolerance τ of order $10^{-10}$; there is no undershoot
- a single crossing per row at every record, with all rows bitwise identical
- **no front reversal** in any step
- no positivity-limit exception

**Regroupings** (A4). All regroupings were logged: 2 to 9 per run, each at the mid-cell threshold (face distance about 0.49997), in the advancing direction.

**Accuracy gates** (A6). Each metric must satisfy $e\le2e_{\min}(h/h_{\min})^2+f$, with the fitted order in [1.7, 2.5].

| Metric | Floor | Max $e$/bound | Order [95 % CI], $R^2$ | Result |
|---|---:|---:|---|---|
| Phase-mass front | 1e-9 m | 0.55 | 2.06 [2.03, 2.08], 1.0000 | pass |
| Wall heat | 1e-9 | 0.50 | 2.00 [1.99, 2.02], 1.0000 | pass |
| Latent heat | 1e-9 | 0.53 | 1.98 [1.87, 2.09], 0.999 | pass |
| Sensible heat | 1e-9 | 0.57 | 1.95 [1.72, 2.18], 0.996 | pass |

No metric fell to its floor.

**Diagnostics** (A5, not gated).

- **Peak pointwise flux:** order 0.51 [**−0.38**, 1.41], $R^2$ = 0.53. **The lower bound is below 0.7, so this is not a pass.** The peak is set by the initial transient and regrouping spikes, and it is non-monotone (N = 200 is above N = 141).
- **Time-RMS relative flux:** order 1.47 [1.19, 1.76].

**Case A gate** (A1).

- Its records at 40 s are **bitwise identical** to the $N_x=200$ refinement run.
- Its front errors are 1.90e-7 m at 28 s, 3.17e-7 m at 40 s and 3.79e-7 m at 60 s, all within the bound of 6.35e-7 m (2 × the refinement maximum plus the floor).

| Time | Default path (Phase 0) | Route: phase-mass front | Route: φ = ½ crossing (the Phase 0 metric) |
|---|---|---|---|
| 28 s | −25.5 % | **+0.0012 %** | −0.018 % |
| 40 s | +23.6 % | **+0.0016 %** | −0.013 % |
| 60 s | — | +0.0016 % | +0.016 % |

The default path's minimum temperature was −39.0 K; the route's is **0 K, with no undershoot**.

**Case A-raw** (diagnostic). The Phase 0 point-sampled arrays at nodes $x=i\Delta x$, fed verbatim, were accepted and passed every exact check. But they give **+3.0 %** at 28 s and +2.1 % at 40 s. This is the predicted half-cell convention offset: those arrays place the front 0.5 Δx ahead under cell-average semantics. Callers must supply cell averages. This applies as an input convention, not an accuracy limit, and is a documentation requirement for the route.

## Cost and regressions

| Item | CPU s |
|---|---:|
| Development smoke and timing | 3.40 |
| Gate runs (pilot projected 197.8) | 143.55 |
| New tests, including one failed attempt | 1.31 |
| Final suite | 82.43 |
| **Total** | **230.69** of 600 |

The failed attempt was a test-construction error: the test helper built `StefanReference`, which refuses unequal densities, before calling the route.

**Final suite: 154 passed, 3 strict expected failures, 1 warning**, against the M18d baseline of 149 passed, 3 xfail, 1 warning. The 5 new tests are in [tests/test_m19_planar_route.py](../../tests/test_m19_planar_route.py). The xfail identities are unchanged, and the warning is the known M18a `IntegrationWarning`.

## Limitations

- **Physical scope.** Matched densities only. Transversely uniform, motionless, planar, one-sided (saturated liquid). One property set (St = 0.2) and one mobility (0.1 m/s).
- **Pointwise flux.** First-order peaks remain, as in all earlier milestones, and their fitted order has a lower bound below 0.7.
- **Regrouping near reversals.** The planar regrouping rule is the one implicated in KD-1. The benchmark front only advances, so KD-1 was not exercised here.
- **Input convention.** The route requires cell-average inputs (Case A-raw).
- **Out of scope.** No flow, curvature, unequal-density expansion or 3D coupling.

## Recommendation and proposed next step (not executed)

**GO** for proposing the route on `main`. That needs your approval. A proposed change set, for a new branch from `main`:

1. **Code.** `main` lacks the route's dependencies, so the branch would add:
   - `src/cutcell_stefan.py`
   - `src/two_sided_stefan.py`
   - `src/planar_heatflux.py`
   - the `planar_cutcell=None` hunk, applied to `main`'s `src/solver.py`. `main` has no `mirrored_stefan`, so the combination check would reduce to `heat_flux_closure`.

   Nothing from the audit harness, the mirrored path or the radial work would be included, and no default would change.
2. **Tests.**
   - `tests/test_m19_planar_route.py`
   - the self-contained parts of `tests/test_two_sided_stefan.py` and `tests/test_cutcell_stefan.py`, after checking that they import nothing from `scripts/`
   - `main`'s existing tests and golden values, kept unchanged

   Its own suite would be run on `main`'s environment.
3. **README changes.**
   - Add a Verification status row: "Opt-in planar cut-cell route (`run_2d(..., planar_cutcell=PlanarCutCellOptions())`), 2-D transversely uniform: verified against the analytical Stefan benchmark for matched densities. Phase-mass front 0.0016 % at t = 40 s against −25.5 %/+23.6 % for the default path; no temperature undershoot; second-order front, wall, latent and sensible heat over five grids."
   - Keep the default-path row as corrected on `docs/readme-stefan-figures`.
   - Change the status table's "Current status" to say the default general path remains unverified, while the opt-in planar route is verified.
   - State the input convention (cell averages) and the scope limits: matched densities, planar, no flow, no surface tension.
   - Retain the curved, unequal-density, pressure-projection and 3D warnings. Use no em dashes in new prose.
4. **Merge order.** `docs/readme-stefan-figures` first, then the route branch, both by your decision. No PR is opened without your instruction.

Stopped; awaiting approval.
