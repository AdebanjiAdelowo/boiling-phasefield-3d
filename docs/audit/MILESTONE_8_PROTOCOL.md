# Milestone 8 protocol · Finest-grid alignment, floating-point drift and coupled alignment

**Frozen before any M8 scientific run.** Two things ran first, and neither produced results used by the criteria below:

- a timing-only pilot (1,000 steps per runner, 0.8 CPU s);
- a no-time-stepping computation of diagnostic floors.

The starting point is `0ca10e1` (M7). M1 to M7 evidence and criteria are read, not modified. Solver defaults are unchanged: the cut-cell kernel default stays `"logistic"` and `CutCellStefan1D` is frozen. Scope is the matched-density planar one-phase Stefan benchmark. [M7 protocol](MILESTONE_7_PROTOCOL.md) · [M7 report](MILESTONE_7_REPORT.md)

## 1. Diagnostic resolution floors (float64)

These are computed by `m8 floors`, without time stepping:

| Diagnostic | Floor | How |
|---|---:|---|
| Phase-mass front $\Delta x\sum\phi$ (all three grids) | $3.55\times10^{-18}$ m | $\Delta x\,\mathrm{ulp}(\delta/\Delta x)$; it is the same on every grid because $\Delta x$ halves while the sum doubles |
| $\phi=0.5$ front position | $3.5\times10^{-18}$ m | $\mathrm{ulp}(0.02\ \text{m})$, which dominates the $\phi$-rounding term ($\le3.3\times10^{-19}$ m) |
| Energy per wall area | $2.8\times10^{-14}$ J/m² | $\mathrm{ulp}(200)$ |
| Temperature | $1.8\times10^{-15}$ K | $\mathrm{ulp}(10)$ |
| Unit round-off just below 1 | $1.11\times10^{-16}$ | $1-\mathrm{nextafter}(1,0)$ |

**Rule:** every tolerance below is at least 10 × the floor of the diagnostic it tests.

## 2. Stage A: 0.125 mm logistic-only alignment

**Configuration.** As in M7: phase-only, exact analytical rate, normalised logistic kernel, $\epsilon=1.5\Delta x$, $\Delta x=0.125$ mm, $\Delta t=7.8125\times10^{-6}$ s ($\alpha\Delta t/\Delta x^2=0.0125$), 640,000 steps, 5 s. $\gamma$ follows the M3 rule at alignment A (`gamma_rule`). Eight offsets $f=0,\tfrac18,\dots,\tfrac78$ of the finest cell are used, with $\gamma$ held at the A value. The estimator definitions (E1 to E3, width, distortion) and the late window [0.5, 5] s are as in M7. Comparison is with the M7 logistic $\epsilon/\Delta x=1.5$ groups at 0.5 and 0.25 mm. No central-kernel rows are run.

**Criteria:**

- **A-stable.** Phase stays in $[-10^{-8},1+10^{-8}]$, there is one crossing at every sample, and $\lvert$mass residual$\rvert\le10^{-12}$ m. The floor is $3.6\times10^{-18}$ m.
- **A-improve.** $\max\lvert e\rvert$ and the full-cell spread are both strictly smaller than the M7 0.25 mm values (2.415 µm and 1.742 µm). Any non-monotonic quantity among max $\lvert e\rvert$, mean bias and spread across the three grids is reported as such.
- **A-mass model.** For every row, $\lvert\mathrm{E2}(5\,\mathrm s)-\delta_{\text{exact}}-(\tau_0+q_{LR})\rvert\le10^{-12}$ m. Here $\tau_0=\Delta x\sum\phi_0-\delta_0$ is the initial wall truncation, computed directly. $q_{LR}=\Delta t\sum_kU(t_0+k\Delta t)-[\delta(t_1)-\delta(t_0)]$ is the exact left-rule quadrature offset of the prescribed rate. This tests the M7 attribution of the E2 error.
- **Order statement.** For each of max $\lvert e\rvert$, mean bias and spread, form $p_1=\log_2(q_{0.5}/q_{0.25})$ and $p_2=\log_2(q_{0.25}/q_{0.125})$. An apparent order is stated only if $\lvert p_1-p_2\rvert\le0.3$, and then only as "consistent with apparent order $\approx\bar p$ over these three grids". It is never stated as asymptotic.

**Stage A gate.** Stages B and C run only if A-stable and A-improve pass, and the budget gate (§5) permits. Otherwise M8 stops after Stage A and reports.

## 3. Stage B: drift mechanism (phase-only, diagnostic-only, 0.25 mm)

Alignment A, logistic, $\epsilon=1.5\Delta x$, M7 $\gamma$. The production update is not modified. Every variant below is a diagnostic copy.

| ID | Run | Horizon |
|---|---|---|
| B1 | float64 state with per-step statistics, plus a double-double reference state | 20 s |
| B2u / B2l / B2a | TwoSum error of the state update carried (compensated) only for cells with $\phi>1-10^{-6}$ (**u**), only for the complement (**l**), or for all cells (**a**) | 5 s |
| B4 | float64 with statistics at $\Delta t/2$ and $2\Delta t$ | 5 s |

**B1 statistics, binned every 0.25 s:**

- the rounding loss $-\Delta x\sum\mathrm{err}$ (exact TwoSum);
- the loss in the $\phi>1-10^{-6}$ band;
- the mass of fully absorbed increments ($\mathrm{inc}\ne0$, $\mathrm{fl}(\phi+\mathrm{inc})=\phi$);
- the number of absorbing cells $N_{abs}$, the band population, and the number of cells at exactly 1.0;
- the number of nonzero updates;
- the band mean $\lvert\mathrm{inc}\rvert/(\mathrm{ulp}/2)$;
- the vapour volume, and the front's fractional position within its cell.

At 20 s, the per-cell deficit (reference − float64) is reported by distance from the front in units of $\epsilon$.

**Hypothesis F (frozen-cell absorption), stated before running.** When a near-saturated cell's increment falls below $\mathrm{ulp}(\phi)/2$, the cell stops changing. Its unabsorbed increment, of order $\mathrm{ulp}/2$ whatever $\Delta t$, is then lost every step. The advancing front keeps adding such cells, so $N_{abs}$ grows with the front displacement. The loss per step grows roughly as $\propto U t\propto t^{1/2}$, so $R\propto t^{3/2}$, and the loss per step is roughly independent of $\Delta t$.

**Criteria:**

- **B-causal.** B2u reduces $\lvert R(5\,\mathrm s)\rvert$ by ≥ 100× relative to float64, while B2l reduces it by < 10×. B2a reduces it by ≥ 100×. The 100× target, $\approx8\times10^{-17}$ m, is about 22 times the $3.6\times10^{-18}$ m floor.
- **B-model.** The fully absorbed increments account for 80% to 120% of the total rounding loss over 20 s.
- **B-growth.** Two results are reported as association, not cause: $r^2(\text{loss rate},N_{abs})\ge0.8$; and the residual growth exponent within $1.5\pm0.25$, with $N_{abs}$ growing with the front displacement.
- **B-dt.** The per-step loss at $\Delta t/2$, $\Delta t$ and $2\Delta t$ (5 s) agrees within ±30%.
- **B-bound.** $\lvert R(20\,\mathrm s)\rvert$ does not exceed the standard rounding bound $\Delta x\,(\mathrm{ulp}(1)/2)\sum_k N^{(k)}_{\ne0}$, where $N^{(k)}_{\ne0}$ is the number of cells updated with a nonzero increment at step $k$. A violation would indicate a defect, not rounding.
- **B-reference.** At least 90% of the per-cell deficit lies in cells with $\phi>1-10^{-6}$.

**Outcome:**

- **explained:** B-causal, B-model and B-bound pass;
- **bounded:** B-causal and B-bound pass;
- otherwise **incompletely characterised**.

Correlations are never presented as causal. Only B2 is an intervention.

## 4. Stage C: coarse coupled alignment

Coupled solver at 0.5 mm, $\Delta t=1.25\times10^{-4}$ s, 5 s, with:

- the unchanged M4 operator;
- `cut_source_kernel="logistic"`;
- A1 cell-average initialisation;
- M3 physical parameters;
- $\gamma$ by the M3/M4 benchmark rule on each case's initial arrays.

The same eight offsets are used, with $t_0$ from $\delta_A+f\Delta x$. A matched phase-only reference uses the same offsets and the same per-case $\gamma$. Raw coupled trajectories are checkpointed before scoring.

**Criteria (each offset):**

- **C-a.** All M3 criteria, with unchanged thresholds.
- **C-b.** $\lvert$latent$\rvert\le0.05\%$, $\lvert$sensible$\rvert\le0.5\%$ and $\lvert$wall$\rvert\le0.01\%$. These are about 10 times the M6 coarse A/B values.
- **C-c.** Maximum physical and update energy residuals ≤ $10^{-8}$ J/m², which is ≥ $10^5$ × the floor.
- **C-d.**
  - M3 reflection check;
  - minimum vapour superheat > $10^{-12}$ K, which is ≥ 500 × the floor;
  - exactly two crossings at every stored state, and no inward transition;
  - clipping, rescaling and remap heat identically zero.
- **C-e.** Thermal feedback is judged **immaterial** if two conditions hold:
  - $\max_f\lvert e_{\text{coupled}}(f)-e_{\text{phase}}(f)\rvert\le\max(0.5\,\mu\mathrm m,\ 0.25\times$ the phase-only 5 s spread$)$;
  - the coupled/phase-only 5 s spread ratio lies in [0.75, 1.25].

## 5. Budgets, gates and early stopping

| Stage | Pilot projection (CPU s) | Stage cap |
|---|---:|---:|
| A (8 rows, 640,000 steps) | 160.3 | 200 |
| B (B1 20 s with reference; B2 ×3; B4 ×2) | 125.9 | 200 |
| C (8 coupled cases plus phase-only reference) | 75.1 | 100 |
| A2, optional ($\epsilon/\Delta x=3.0$ at 0.125 mm, 8 rows) | 160.3 | 200 |

- **Ledger and gate.** Every stage records its measured CPU in the `milestone_8.json` ledger, pilot included. A stage starts only if its projection is within its stage cap and ledger + projection ≤ **580 CPU s**. The 600 s authorisation leaves a 20 s margin. Otherwise a `stopped_<stage>` record is written, and M8 stops with the completed stages reported. An unexecuted stage is never treated as a pass.
- **Order:** pilot → floors → A → (gate) B → C → A2.
- **A2.** This is the only addition that measures $\epsilon/\Delta x$ dependence at 0.125 mm. It runs only if the gate still permits after C and A-stable passed. Its criteria are A-stable, and improvement over the M7 0.25 mm $\epsilon/\Delta x=3$ group (max $\lvert e\rvert$ 0.736 µm, spread 0.444 µm).
- **Early stopping.** Phase-only runs have no physical stop. Coupled runs keep the M3 stop rules. A stopped coupled case fails C-a, and M8 then reports NO-GO evidence for that case.

## 6. Decision rules for M9

- **GO:** A-stable, A-improve and A-mass model pass; B is **explained**, or **bounded** by the error model; C-a to C-d pass, and C-e is immaterial or attributed; the regression suite is unchanged (93 passed, 3 strict expected failures, plus any new tests).
- **CONDITIONAL GO:** the logistic kernel stays sound in the planar setting, but B is only bounded or incompletely characterised, or C-e is material without a conservation, stability or heat-partition failure, or a stage was not run within budget.
- **NO-GO:** A-improve fails (worsening under refinement) or A-stable fails; or B-bound is violated, or compensation does not remove the drift (B2a < 100×); or C-a to C-d fail on conservation, stability or heat partition.
