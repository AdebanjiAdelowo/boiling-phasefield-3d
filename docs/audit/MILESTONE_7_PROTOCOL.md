# Milestone 7 protocol · Default kernel, alignment sensitivity and phase-mass drift

**Pre-registered before the timing pilot and before any M7 experiment.** The starting point is `1204011` (M6). M1 to M6 documents and result files are read, not rewritten. The M4 thermal operator `CutCellStefan1D` is unchanged. Scope remains the matched-density, motionless, planar one-phase Stefan benchmark. Curved geometries, two-sided heat transfer, variable density and 3-D boiling are out of scope. [M6 protocol](MILESTONE_6_PROTOCOL.md) · [M6 report](MILESTONE_6_REPORT.md)

## 1. Default switch (amendment A2, approved)

`MirroredStefanOptions.cut_source_kernel` now defaults to `"logistic"`. The option affects only the cut-cell pathway, `thermal_operator="cutcell"`. `"central"` remains available explicitly. No other defaults change: thermal operator, legacy pathway, prescribed growth, closures, mobility, width and initialisation helpers are all as before.

To keep the M4 harness reproducing M4, `scripts/heatflux_audit/m4.py` now passes `cut_source_kernel="central"` explicitly. The two existing tests that relied on the old default now pass it explicitly too, so they test exactly what they did before. The M5 and M6 harnesses already named their kernels.

The new default is verified only for the matched-density planar one-phase Stefan benchmark. It is not validated for general 2-D or 3-D boiling.

**Verification V (pass required):**

| ID | Check |
|---|---|
| V1 | `MirroredStefanOptions().cut_source_kernel == "logistic"` |
| V2 | A 1 s coarse cut-cell run with explicit `"central"` reproduces the SHA-256 of φ and T recorded at `1204011` with the old default. The default run reproduces the pre-switch `"logistic"` digests |
| V3 | 5 s coarse-A coupled run (cell-average start). Explicit `"central"` equals the M4 sensitivity record, and the default equals the M6 K2 record, bit for bit in front, vapour volume, sensible change, wall heat, mass change and energy residual |
| V4 | The legacy pathway is unaffected by the option |
| V5 | Full suite: all pass, with only the three recorded strict expected failures. Prescribed-growth golden values unchanged |

## 2. Alignment sensitivity (phase-only, exact analytical rate)

**Set-up.** This is the M5 harness arithmetic: one half-domain per row, batched `phase_rhs_1d`, normalised source driven by $\rho\dot\delta(t)$ evaluated left-rule, and zero phase flux at both ends.

| Grid | $\Delta x$ (mm) | $\Delta t$ (s) | Steps for 5 s | $\gamma$ (m/s) |
|---|---:|---:|---:|---|
| coarse | 0.5 | $1.25\times10^{-4}$ | 40,000 | $2.820270\times10^{-4}$ (M4/M5) |
| fine | 0.25 | $3.125\times10^{-5}$ | 160,000 | $2.808869\times10^{-4}$ (M4/M5) |
| finest | 0.125 | $7.8125\times10^{-6}$ | 640,000 | M3 rule at alignment A (`gamma_rule`, which reproduces the two values above exactly) |

The step keeps the M3 explicit thermal number 0.0125 ($\Delta t\propto\Delta x^2$). The horizon is 5 s for every grid.

**Offsets.** The front starts at $\delta_A+f\Delta x$ with $f\in\{0,\tfrac18,\dots,\tfrac78\}$ (8 offsets spanning one full cell of that grid). $t_0$ is the corresponding similarity time. $\gamma$ is held at the grid's alignment-A value, so only the geometric alignment changes. The offsets $f\in\{0,\tfrac14,\tfrac12,\tfrac34\}$ must reproduce the M5 offset-block rows bit for bit (invariant check).

| Group | coarse | fine | finest |
|---|---|---|---|
| logistic, $\epsilon/\Delta x=1.5$ | ✓ | ✓ | ✓ |
| central, $\epsilon/\Delta x=1.5$ (reference) | ✓ | ✓ | ✓ (gated, §4) |
| logistic, $\epsilon/\Delta x=2.0$ and $3.0$ | ✓ | ✓ | no |

**Error definitions.** All are sampled every 0.05 s:

- $e(f,t)$: the $\phi=0.5$ crossing (E1) minus $\delta_{\text{exact}}(t)$.
- Phase-mass front error: E2 − exact.
- Logit-reconstruction error: E3 − exact.
- Effective width: $\epsilon_{\text{eff}}/\epsilon$.
- Profile distortion: the weighted RMS of $s_i+\psi_i-\delta_{E3}$ over the band $10^{-3}<\phi<1-10^{-3}$, where $\psi=\epsilon\,\mathrm{logit}\,\phi$ and the weights are $\phi(1-\phi)$. It is zero for an exact logistic.

Statistics are computed per group over the eight offsets and over the late window $t\in[0.5,5]$ s:

- maximum $\lvert e\rvert$;
- mean $e$ and mean $\lvert e\rvert$ at 5 s;
- spread $S=\max_t[\max_f e-\min_f e]$ over the late window, and its 5 s value;
- maximum $\lvert$E2 error$\rvert$;
- mass residual, phase range and crossing count.

**Acceptance:**

- **A1 (bounded).** On every grid that is run, for logistic at $\epsilon/\Delta x=1.5$: $\max\lvert e\rvert\le0.25\times$ the central kernel's mean $\lvert e\rvert$ at 5 s on the same grid.
- **A2 (improves under refinement).** For logistic at $\epsilon/\Delta x=1.5$, both $\max\lvert e\rvert$ and $S$ decrease strictly from coarse to fine, and from fine to finest if finest is run.
- **A3 (phase mass).** For every logistic row, $\max\lvert$E2 error$\rvert\le10^{-8}$ m. Phase stays in $[-10^{-8},1+10^{-8}]$ with one crossing at every sample.

Ratios between grids are reported as observed ratios only. No asymptotic order is claimed from three or fewer grids.

## 3. Phase-mass drift

**Configuration.** Phase-only, alignment A, $\epsilon=1.5\Delta x$, $\gamma$ as above, exact analytical rate.

**Precision settings:**

- The state is float64, unless stated.
- `np.longdouble` is float64 on this arm64 platform, so it is not a higher-precision option.
- Higher precision is provided by a **double-double state**: $\phi=\phi_{hi}+\phi_{lo}$, updated by error-free TwoSum with the same float64 right-hand side evaluated on $\phi_{hi}$.
- Lower precision is a **float32 state**, with the right-hand side evaluated in float32 and diagnostics in float64.

**Residual definitions** (metres, per half), with $R=\Delta x\sum\phi^n-\Delta x\sum\phi^0-\sum_k\Delta t\,\Delta x\sum_iM_i^k/\rho$:

| Name | How the sums are formed | Meaning |
|---|---|---|
| `naive` | `np.sum` and a running `+=` (the M5/M6 diagnostic) | diagnostic as reported in M6 |
| `compensated` | `math.fsum` for $\sum\phi$, Kahan accumulation for the injected mass | actual evolution error of the float64 state |
| `rounding` | Kahan sum of $-\Delta x\sum_i\mathrm{err}_i$, where TwoSum gives $\mathrm{err}_i=(\phi_i+\mathrm{inc}_i)-\mathrm{fl}(\phi_i+\mathrm{inc}_i)$ exactly | state-update rounding |
| `telescoping` | Kahan sum of $\Delta x\sum_i\mathrm{inc}_i-\Delta t\,\Delta x\sum_iM_i$ | flux-divergence and product rounding of the right-hand side |
| `double_double` | `compensated` for the double-double state | evolution error without state-update rounding |

Here `naive` − `compensated` is the diagnostic summation error. The identity `compensated` ≈ `rounding` + `telescoping` is checked; its closure is reported.

**Runs:**

| ID | Grid | Kernel | $\Delta t$ | Horizon | State |
|---|---|---|---|---|---|
| D1 | fine | logistic | $\Delta t$ | 5 s | float64 + double-double |
| D2 | fine | central | $\Delta t$ | 5 s | float64 + double-double |
| D3 | fine | logistic | $\Delta t/2$ | 5 s | float64 |
| D4 | fine | logistic | $2\Delta t$ | 5 s | float64 |
| D5 | fine | logistic | $\Delta t$ | 5 s | float32 |
| D6 | coarse | logistic | $\Delta t$ | 5 s | float64 |
| D7 | fine | logistic | $\Delta t$ | **20 s** | float64 (long horizon, separate stage) |

Kernel normalisation and interface reconstruction enter none of these residuals by construction. The injected mass is the sum of the actual source, and no estimator is involved. This is stated, and tested through the attribution identity.

**Classification** of a residual series uses a linear fit ($R^2$), sign consistency over the last 80% of samples, and the exponent $b$ of $\lvert R\rvert\propto t^b$ for $t\ge1$ s:

- **linear:** $R^2\ge0.9$, sign-consistent and $0.8\le b\le1.2$;
- **random-walk-like:** not sign-consistent, or $0.3\le b\le0.7$;
- otherwise **other systematic**.

**Acceptance (drift explained, M):**

- **M1.** The attribution closure is ≤ $10^{-18}$ m at every sample (D1 to D4, D6, D7).
- **M2.** $\lvert$`double_double`$\rvert$ at 5 s is ≤ 1% of $\lvert$`compensated`$\rvert$ (D1, D2). Removing state-update rounding removes the drift.
- **M3.** The D5 float32 $\lvert$`compensated`$\rvert$ at 5 s is ≥ $10^{6}$ × D1's. The defect scales with unit round-off (the ratio of unit round-offs is about $5.4\times10^8$).
- **M4.** In D7, $\max\lvert$`compensated`$\rvert$ is ≤ $10^{-10}$ × the analytical volume change over 20 s.

If M1 to M4 pass, the drift is classified as floating-point state-update rounding with no conservation defect of the scheme. If M2 or M3 fails, the cause is reported as unexplained.

## 4. Budget, pilot, gating and early stopping

- **Pilot.** Each runner first executes 1,000 steps (alignment batches on all three grids and the drift variants). Cost is extrapolated linearly to the planned steps. The result is recorded with the projection.
- **Ledger and gate.** Every stage adds its measured CPU to a ledger in `milestone_7.json`. A stage starts only if ledger + projected cost ≤ **290 CPU s**, leaving a margin within the authorised 300 s. Otherwise the harness records a `stopped_<stage>` entry with the projection, and that stage is not run.
- **Stage order:** pilot → history (V3) → alignment coarse and fine → drift (D1 to D6) → drift_long (D7) → alignment finest.
- **Finest grid.** If the full finest batch (16 rows) does not fit, the finest stage is not run. The projected cost is reported, and a reduced or staged plan is proposed for approval. Rows are not silently dropped.
- **Early stopping inside a phase-only run.** A row that loses single-crossing geometry or leaves the phase range is recorded as such, and the rest of the batch continues. Phase-only runs have no physical stop.

## 5. Decision rules (as authorised)

- **GO:** V1 to V5 pass, A1 to A3 pass on all three grids including finest, and M1 to M4 pass.
- **CONDITIONAL GO:** V passes and the default is sound in the verified setting, but alignment or drift is incompletely characterised. Examples: finest not run within budget, or an A or M criterion fails without implicating a defect.
- **NO-GO:** V fails (reproducibility broken), alignment errors fail to improve under refinement (A2 fails on every available grid pair), or the drift persists with the double-double state (M2 fails), indicating a numerical defect.
