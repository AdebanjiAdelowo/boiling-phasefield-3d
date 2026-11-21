# Milestone 8 · Finest-grid alignment, floating-point drift and coupled alignment

**Decision: GO for M9, within the matched-density planar Stefan benchmark only.** Every GO condition of the frozen M8 rule is met:

- **Finest grid.** At 0.125 mm, the logistic kernel's $\phi=0.5$ front errors stay bounded and fall monotonically over three grids, for two interface widths.
- **Drift.** The phase-mass drift is causally localised to state-update rounding in near-saturated cells, and quantitatively accounted for by absorbed increments.
- **Coupled alignment.** On the coarse grid, eight offsets reproduce the phase-only alignment pattern to 0.047 µm, with no conservation, stability or heat-partition defect.
- **History.** Historical behaviour and the regression tests are unchanged.

**One pre-registered criterion failed and is not gated by the rule: B-reference.** The final state deficit is *not* located where the mass is lost. The super-linear growth form is associated with, not derived from, the growing number of absorbing cells. Coupled alignment was checked on the coarse grid only.

**DO NOT HEADLINE YET.** GO here authorises the next planar milestone, not any broader physical claim.

## 1. Git provenance

| Item | Value |
|---|---|
| Start | `research/heat-flux-closure` at `0ca10e1`, only untracked `.DS_Store` (left alone). Suite verified at 93 passed, 3 strict expected failures |
| `70b226b` | M8 protocol, floors and harness committed before any scientific run. The M7 runner gained an `e2_final` output field; its arithmetic is unchanged |
| Evidence executable | `70b226b`, clean `src/`. Provenance per section of `milestone_8.json` |
| Solver defaults | unchanged (cut-cell kernel default `"logistic"`, `CutCellStefan1D` frozen) |
| Platform | macOS 26.6.2 arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, local CPU only |

[Protocol](MILESTONE_8_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_8.json) · [M7 report](MILESTONE_7_REPORT.md)

## 2. Frozen criteria and floors

Diagnostic floors were computed before any run:

| Diagnostic | Floor |
|---|---:|
| Phase-mass front | $3.55\times10^{-18}$ m |
| $\phi=0.5$ front | $3.5\times10^{-18}$ m |
| Energy | $2.8\times10^{-14}$ J/m² |
| Temperature | $1.8\times10^{-15}$ K |

Every tolerance is at least 10 times its floor. The full criteria are in the protocol. Two results in §5 fall *below* their floor (B2a, and the double-double reference residual), and they are reported as bounded by the floor rather than as measured values.

## 3. Finest-grid alignment

Phase-only runs with the exact analytical rate, logistic kernel, eight offsets per cell, 5 s. The 0.5 and 0.25 mm values are the frozen M7 results.

**$\epsilon/\Delta x=1.5$**

| Grid | max $\lvert e\rvert$ (µm) | mean $e$ at 5 s (µm) | full-cell spread (µm) | max $\lvert$E2 error$\rvert$ (m) | mass residual (m) |
|---|---:|---:|---:|---:|---:|
| 0.5 mm (M7) | 3.845 | +2.227 | 3.462 | $1.30\times10^{-9}$ | $8.6\times10^{-17}$ |
| 0.25 mm (M7) | 2.415 | +1.583 | 1.742 | $3.24\times10^{-10}$ | $7.9\times10^{-15}$ |
| **0.125 mm (A)** | **1.436** | **+0.988** | **0.886** | $8.10\times10^{-11}$ | $3.2\times10^{-14}$ |

**$\epsilon/\Delta x=3.0$**

| Grid | max $\lvert e\rvert$ (µm) | mean $e$ at 5 s (µm) | full-cell spread (µm) | max $\lvert$E2 error$\rvert$ (m) | mass residual (m) |
|---|---:|---:|---:|---:|---:|
| 0.5 mm (M7) | 1.017 | +0.603 | 0.886 | $2.19\times10^{-8}$ | $4.1\times10^{-17}$ |
| 0.25 mm (M7) | 0.736 | +0.529 | 0.444 | $3.24\times10^{-10}$ | $2.7\times10^{-15}$ |
| **0.125 mm (A2)** | **0.485** | **+0.372** | **0.222** | $8.10\times10^{-11}$ | $4.3\times10^{-14}$ |

**Criteria:**

- **A-stable: pass.** Phase stays in $[0,1]$, with one crossing at every sample, and the mass residual is ≤ $4.3\times10^{-14}$ m.
- **A-improve: pass.** At $\epsilon/\Delta x=1.5$, 1.436 < 2.415 µm and 0.886 < 1.742 µm. At 3.0, 0.485 < 0.736 µm and 0.222 < 0.444 µm.
- **A-mass model: pass.** For every row, E2 − exact equals the initial wall truncation plus the exact left-rule quadrature offset, to within $3.2\times10^{-14}$ m (A) and $4.3\times10^{-14}$ m (A2). That is the accumulated mass residual. This confirms the M7 attribution of the E2 error. That error falls fourfold per refinement because $\Delta t\propto\Delta x^2$.

All quantities decrease monotonically. No non-monotonic behaviour was found. Profile distortion and width ratios are in the JSON; they also decrease with $\epsilon/\Delta x$.

**Apparent orders over these three grids**, stated only where $\lvert p_1-p_2\rvert\le0.3$, and never as asymptotic:

| $\epsilon/\Delta x$ | Quantity | $p_1$ (0.5 → 0.25) | $p_2$ (0.25 → 0.125) | Statement |
|---|---|---:|---:|---|
| 1.5 | max $\lvert e\rvert$ | 0.67 | 0.75 | consistent with apparent order ≈ 0.71 |
| 1.5 | mean bias | 0.49 | 0.68 | consistent with apparent order ≈ 0.59 |
| 1.5 | spread | 0.99 | 0.98 | consistent with apparent order ≈ 0.98 |
| 3.0 | max $\lvert e\rvert$ | 0.47 | 0.60 | consistent with apparent order ≈ 0.53 |
| 3.0 | mean bias | 0.19 | 0.51 | **no statement** ($\lvert p_1-p_2\rvert=0.32$) |
| 3.0 | spread | 1.00 | 1.00 | consistent with apparent order ≈ 1.00 |

**What the orders show:**

- **Alignment spread.** The spread, which is the grid-phase oscillation, halves with each refinement at both widths.
- **Bias.** The mean bias converges more slowly, below first order, and is not yet in a clear regime at $\epsilon/\Delta x=3$.
- **Width dependence.** At 0.125 mm, the spread ratio between $\epsilon/\Delta x=3$ and 1.5 is 0.25, matching $(\epsilon/\Delta x)^{-2}$ as on the coarser grids.

## 4. Runtime and budget accounting

| Stage | Projected (CPU s) | Actual (CPU s) | Stage cap |
|---|---:|---:|---:|
| Pilot (timing only) | n/a | 0.8 | n/a |
| A: 0.125 mm, $\epsilon/\Delta x=1.5$ | 160.3 | 154.9 | 200 |
| B: drift diagnostics | 125.9 | 135.2 | 200 |
| C: coupled 8 offsets + phase-only reference | 75.1 | 73.6 | 100 |
| A2: 0.125 mm, $\epsilon/\Delta x=3.0$ | 160.3 | 154.4 | 200 |
| **Total** | | **518.9** | gate 580; authorised 600 |

Every stage passed its gate before starting. No central-kernel batch was run at 0.125 mm.

A full central-kernel finest-grid comparison (8 rows) would cost about 160 CPU s more. Coupled alignment at 0.25 mm (8 cases) would cost about 4.2 × 74 ≈ 310 CPU s, from the M6 fine-to-coarse cost ratio.

## 5. Drift diagnostics and interpretation (0.25 mm, phase-only, diagnostic copies only)

**Hypothesis F, pre-registered (frozen-cell absorption).** A near-saturated cell whose increment falls below $\mathrm{ulp}/2$ stops changing, and that increment is lost every step thereafter. The advancing front keeps adding such cells.

| Criterion | Measurement | Result |
|---|---|---|
| **B-causal** | Compensating only cells with $\phi>1-10^{-6}$ (B2u) cut $\lvert R(5\,\mathrm s)\rvert$ from $7.86\times10^{-15}$ to $1.08\times10^{-17}$ m (725×). Compensating only the complement (B2l) left it at $7.85\times10^{-15}$ m (1.00×). Compensating all cells (B2a) gave $2.2\times10^{-19}$ m. That is below the $3.6\times10^{-18}$ m floor, so it shows only a reduction of at least about 2,200× | **pass** |
| **B-model** | Fully absorbed increments (nonzero increment, unchanged value) account for **98.4%** of the 20 s rounding loss. The $\phi>1-10^{-6}$ band accounts for 100.0% | **pass** |
| **B-growth** | Loss rate against absorbing-cell count: $r^2=0.994$. Absorbing-cell count against front displacement: $r^2=0.995$, rising from 17.5 to 36.0 cells over 20 s. Residual growth exponent 1.72, inside the registered $1.5\pm0.25$. No association with the front's position in its cell ($r^2=0.001$) | **pass** (association only) |
| **B-dt** | Loss per step $4.31$, $4.91$ and $5.22\times10^{-20}$ m at $2\Delta t$, $\Delta t$ and $\Delta t/2$: −12% and +6% relative to $\Delta t$ | **pass** |
| **B-bound** | $\lvert R(20\,\mathrm s)\rvert=9.89\times10^{-14}$ m, below the standard rounding bound $1.40\times10^{-11}$ m (factor 142) | **pass** |
| **B-reference** | Only **14.2%** of the 20 s per-cell deficit (double-double minus float64) lies in the $\phi>1-10^{-6}$ band. By distance from the front: $4.67\times10^{-14}$ m within $[0,5)\epsilon$ on the vapour side and $3.77\times10^{-14}$ m on the liquid side, against $1.3\times10^{-14}$ m at $[20,40)\epsilon$. The deficit totals $9.886\times10^{-14}$ m, which matches −R. The double-double reference's own residual, $-8.7\times10^{-19}$ m, is below the floor | **fail** |

**Interpretation.** These two statements are separated deliberately:

- **Demonstrated causally** (the B2 interventions). The drift is caused by rounding of the float64 state update in near-saturated vapour cells. Removing that rounding there alone removes ≥ 99.86% of it. Removing it everywhere else removes none of it. Almost all of the lost mass consists of increments absorbed completely, because they are smaller than half a unit in the last place of a value near 1. The per-step loss is set by $\mathrm{ulp}(1)$, not by $\Delta t$, which is why the drift per unit time scales with the number of steps.
- **Shown only as association.** The super-linear growth tracks the number of absorbing cells, which grows with the front displacement. The causal B2 test does not establish that this count *drives* the growth form, and the exponent 1.72 is not derived. Hypothesis F's $t^{3/2}$ estimate is only roughly consistent with it.

**Where the deficit ends up.** The loss occurs in the near-saturated band, but the final state difference sits mostly within $5\epsilon$ of the interface. The dynamics must therefore move the difference after it is created. A plausible route is that frozen cells keep a slightly larger $\phi(1-\phi)$ weight and so reweight the normalised source, with Allen–Cahn fluxes then transporting the difference. This was not tested. The pre-registered expectation that the deficit stays where it is lost was wrong.

**Practical consequence.** The drift is a float64 artefact of order $10^{-11}$ of the volume change over 20 s. It is bounded far below the standard error model, and it is not a conservation defect of the discrete scheme. It grows faster than linearly, so long runs or finer time steps should monitor it. A compensated state update is the demonstrated remedy, if one is ever needed. The production scheme was not changed.

## 6. Coupled alignment (0.5 mm, eight offsets, 5 s)

Unchanged M4 operator, logistic kernel, A1 cell-average start, $\gamma$ by the M3 rule per case ($2.733$ to $2.803\times10^{-4}$ m/s). The matched phase-only reference uses the same offsets and the same per-case $\gamma$.

| Offset $f$ | Coupled $e$ (µm) | Coupled − phase-only (µm) | E2 error (µm) | Outward crossings per half | Min vapour superheat (K) | Max energy residual (J/m²) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | +0.453 | +0.044 | +0.045 | 2 | 0.0326 | $5.9\times10^{-12}$ |
| 1/8 | +0.743 | +0.045 | +0.046 | 2 | 0.0326 | $6.3\times10^{-12}$ |
| 1/4 | +2.150 | +0.047 | +0.047 | 2 | 0.0327 | $6.1\times10^{-12}$ |
| 3/8 | +3.581 | +0.042 | +0.042 | 3 | 0.0316 | $6.0\times10^{-12}$ |
| 1/2 | +3.883 | +0.041 | +0.042 | 3 | 0.0316 | $5.9\times10^{-12}$ |
| 5/8 | +3.401 | +0.040 | +0.042 | 3 | 0.0317 | $6.3\times10^{-12}$ |
| 3/4 | +2.475 | +0.040 | +0.042 | 3 | 0.0317 | $6.3\times10^{-12}$ |
| 7/8 | +1.444 | +0.040 | +0.042 | 3 | 0.0317 | $6.3\times10^{-12}$ |

**Criteria:**

- **C-a: pass.** All M3 criteria hold on all eight offsets.
- **C-b: pass.** The worst values are latent 0.0035%, sensible 0.032% and wall 0.0003%, against 0.05%, 0.5% and 0.01%.
- **C-c: pass.** Energy residual is ≤ $6.3\times10^{-12}$ J/m².
- **C-d: pass.** Front symmetry is $3.5\times10^{-18}$ m and phase and temperature reflection are exactly zero. Two crossings at every state, no inward transitions; clipping, rescaling and remap heat are zero.
- **C-e: immaterial.**
  - The largest coupled − phase-only difference is 0.047 µm, against the 0.5 µm ceiling.
  - The spread ratio is 0.999 (3.431 against 3.434 µm).
  - The mean bias is +2.266 µm coupled against +2.224 µm phase-only.

**What thermal feedback adds.** The difference at each offset equals the coupled phase-mass front error (+0.040 to +0.047 µm). That error is the thermal operator's small volume offset, already measured in M6 at +0.045 µm. So thermal feedback adds a uniform displacement of the conserved volume, and leaves the alignment-dependent shape unchanged.

## 7. Comparison with M7

**Confirmed and extended:**

- M7's 0.5 → 0.25 mm improvement continues to 0.125 mm for both widths tested.
- The $(\epsilon/\Delta x)^{-2}$ dependence of the spread holds on the finest grid.
- M7's attribution of the E2 error (initial truncation plus left-rule quadrature) is confirmed to within the mass residual on the finest grid.

**Resolved:**

- The rounding mechanism behind the M7 drift is now localised causally and accounted for quantitatively.
- The M7 phase-only alignment picture holds with thermal feedback on the coarse grid.

**Not changed:** M7's criteria, results and CONDITIONAL GO.

## 8. Regression tests

Full suite after M8: **93 passed and 3 strict expected failures** (251.9 s). M8 changed no solver code. The prescribed-growth golden values and all M1 to M7 tests pass, and no test was modified or weakened. M8 added no new tests: its runners are diagnostic harnesses outside the solver.

## 9. Remaining limitations

- **B-reference failed.** Why the per-cell deficit migrates from the near-saturated band to the interface region is untested.
- **Growth form.** The super-linear exponent (1.72) is empirically associated with the absorbing-cell count, not derived.
- **Coupled alignment** was tested on 0.5 mm only. 0.25 mm would cost about 310 CPU s.
- **Apparent orders** come from three grids at $\Delta t\propto\Delta x^2$, one mobility rule and two widths. They are not asymptotic orders, and the $\epsilon/\Delta x=3$ bias has no consistent order.
- **Horizons** are 5 s for alignment and 20 s for drift. Behaviour over longer runs is extrapolated, not measured.
- **Scope.** Verified scope remains the matched-density, motionless, planar one-phase sharp-interface Stefan components and their phase-field transport. General 2-D diffuse-interface boiling, curved interfaces, two-sided heat transfer, variable-density phase change and 3-D boiling remain unverified. Nothing here validates Roccon's diffuse-interface equations.

## 10. M9 recommendation (awaiting approval)

**GO**, under the frozen rule, for the next *planar-benchmark* milestone. Options, in suggested order:

1. **Close the open drift point cheaply.** Track the per-cell state difference over time in a short diagnostic, to test the source-reweighting explanation of the B-reference failure. About 30 CPU s.
2. **Coupled alignment at 0.25 mm.** About 310 CPU s, separately approved, to confirm that the feedback result holds on a finer grid.
3. **Planning only.** Write the protocol for the first test outside the current scope, for example a manufactured two-sided planar flux or a curved interface, with its own derivation, before any implementation. The physical scope should expand only through such a separately approved, derived protocol.
