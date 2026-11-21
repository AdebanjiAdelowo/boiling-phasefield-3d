# Milestone 7 · Default kernel, alignment sensitivity and phase-mass drift

**Decision: CONDITIONAL GO for M8.**

**Default switch.** The switch to the logistic source kernel on the cut-cell pathway preserves historical behaviour. Explicit `central` reproduces M4, and the new default reproduces M6, bit for bit over 5 s coupled runs.

**Alignment.** Over a full grid cell (eight offsets), the logistic kernel's $\phi=0.5$ front error is bounded and decreases from 0.5 to 0.25 mm. Its full-cell alignment spread is nearly the same as the central kernel's. The 15× ratio reported in M6 came from sampling only two alignments.

**Drift.** The fine-grid phase-mass drift is entirely state-update rounding:

- removing that rounding with a double-double state removes the drift;
- a float32 state multiplies it by $8\times10^8$;
- over 20 s it stays at $2\times10^{-11}$ of the volume change.

**Why it is conditional.** The 0.125 mm grid could not be run within the budget. Two pre-registered criteria (A3 and M1) failed, without implicating a defect: one comes from initial-condition truncation, the other from a closure tolerance set below the float64 representation floor of the diagnostic. The drift's super-linear growth is characterised but not fully explained.

**DO NOT HEADLINE YET.** The scope is unchanged.

## 1. Repository state and commits

| Item | Value |
|---|---|
| Start | `research/heat-flux-closure` at `1204011`, only untracked `.DS_Store` (left alone). Suite verified at 86 passed, 3 strict expected failures |
| `897d971` | Default switch (amendment A2), its tests and the M7 protocol, committed before the pilot |
| Evidence executable | `897d971`, clean `src/`. Provenance per section of `milestone_7.json` |
| Platform | macOS 26.6.2 arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1. `np.longdouble` is float64 here. Local CPU only |
| M1 to M6 evidence | read only, not rewritten |

[Protocol](MILESTONE_7_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_7.json) · [M6 report](MILESTONE_6_REPORT.md)

## 2. Default-switch verification

**The change.** `MirroredStefanOptions.cut_source_kernel` now defaults to `"logistic"`. The option is read only when `thermal_operator="cutcell"`. The legacy thermal pathway, prescribed growth, closures and every other default are unchanged. The option's docstring states that the default is verified only for the matched-density planar one-phase Stefan benchmark.

To keep historical reproduction, the M4 harness and the two earlier tests that relied on the old default now pass `"central"` explicitly. The M5 and M6 harnesses already named their kernels.

| Check | Result |
|---|---|
| V1 default is `"logistic"` | pass |
| V2 explicit `"central"` reproduces the φ and T SHA-256 recorded at `1204011` with the old default; default reproduces the pre-switch `"logistic"` digests | pass |
| V3 5 s coarse-A coupled run | explicit `"central"` = M4 sensitivity record, and default = M6 K2 record, **bit for bit** in front, vapour volume, sensible change, wall heat, mass change and energy residual, with identical record counts. Pass (17.9 CPU s) |
| V4 legacy pathway independent of the option | pass |
| V5 full suite | pass, see §8 |

## 3. Timing pilot

Each runner ran 1,000 steps, with cost extrapolated linearly:

| Stage | Rows | Cost per step | Steps | Projected CPU s |
|---|---:|---:|---:|---:|
| Alignment, 0.5 mm | 32 | 0.25 ms | 40,000 | 10.1 |
| Alignment, 0.25 mm | 32 | 0.42 ms | 160,000 | 66.8 |
| **Alignment, 0.125 mm** | 16 | 0.46 ms | 640,000 | **294.5** |
| Drift D1 to D6 | 1 per run | 0.05 to 0.11 ms | | 63.5 |
| Drift D7, 20 s | 1 | 0.05 ms | 640,000 | 29.7 |
| History (V3) | | | | 12.0 |
| **Total** | | | | **476.6** |

**Stopped:** the 0.125 mm stage alone would exceed the 290 CPU s gate. It was run last, as registered. The harness refused it (187 s spent + 295 s projected = 482 s) and recorded the refusal.

The other stages used 187.8 CPU s in total: pilot 1.4, history 17.9, alignment 75.5, drift 61.3, 20 s drift 31.2, exploratory 0.5.

## 4. Alignment sensitivity (phase-only, exact rate, eight offsets $f=0,\tfrac18,\dots,\tfrac78$, 5 s)

$e$ is the $\phi=0.5$ front minus the analytical front. Spread is the largest difference across offsets at any time in [0.5, 5] s.

| Grid | Kernel, $\epsilon/\Delta x$ | max $\lvert e\rvert$ (µm) | mean $e$ at 5 s (µm) | spread (µm) | spread at 5 s (µm) | max $\lvert$E2 error$\rvert$ (m) | $\epsilon_{\text{eff}}/\epsilon$ | distortion RMS (µm) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0.5 mm | logistic 1.5 | 3.845 | +2.227 | 3.462 | 3.435 | $1.3\times10^{-9}$ | 0.991 | 12.1 to 12.2 |
| | central 1.5 | 22.919 | −20.921 | 3.706 | 3.741 | $1.3\times10^{-9}$ | 0.992 | 27.4 to 28.0 |
| | logistic 2.0 | 2.236 | +1.314 | 1.973 | 1.946 | $1.3\times10^{-9}$ | 0.996 | 7.2 |
| | logistic 3.0 | 1.017 | +0.603 | 0.886 | 0.868 | $2.2\times10^{-8}$ | 0.999 | 3.4 |
| 0.25 mm | logistic 1.5 | 2.415 | +1.583 | 1.742 | 1.685 | $3.2\times10^{-10}$ | 0.985 | 10.0 to 10.1 |
| | central 1.5 | 14.522 | −13.535 | 1.831 | 1.582 | $3.2\times10^{-10}$ | 0.988 | 19.6 |
| | logistic 2.0 | 1.489 | +1.022 | 0.990 | 0.961 | $3.2\times10^{-10}$ | 0.993 | 6.1 to 6.2 |
| | logistic 3.0 | 0.736 | +0.529 | 0.444 | 0.433 | $3.2\times10^{-10}$ | 0.998 | 3.0 |

**Invariant check.** The offsets $f\in\{0,\tfrac14,\tfrac12,\tfrac34\}$ reproduce the M5 offset-block rows bit for bit for both kernels on both grids, although the batches were composed differently. Every row kept phase within its bounds with one crossing per sample. Mass residuals were at most $1.1\times10^{-16}$ m (coarse) and $8.4\times10^{-15}$ m (fine).

**Criteria:**

- **A1 (bounded): pass.** Max $\lvert e\rvert$ is 3.845 µm against 0.25 × 20.921 = 5.230 µm (coarse), and 2.415 µm against 3.384 µm (fine).
- **A2 (improves under refinement), coarse to fine: pass.** Max $\lvert e\rvert$ fell 3.845 → 2.415 µm, and the spread 3.462 → 1.742 µm. Fine to finest was **not run**.
- **A3: fail on one row.** In the coarse logistic $\epsilon/\Delta x=3$ group, max $\lvert$E2 error$\rvert$ is $2.19\times10^{-8}$ m against the $10^{-8}$ m ceiling. This equals the initial truncation of the sampled logistic at the wall: $\Delta x\sum\phi_0-\delta_0=2.06\times10^{-8}$ m, computed directly, against $\epsilon e^{-\delta/\epsilon}=2.07\times10^{-8}$ m. It is an initial-condition offset from a wide interface close to the wall, not an evolution mass error.

  Everywhere else, the E2 error ($1.3\times10^{-9}$ m coarse, $3.2\times10^{-10}$ m fine, both kernels) matches the first-order left-rule time quadrature of the prescribed rate, $\approx\tfrac{\Delta t}{2}[U(t_0)-U(t_1)]$. It falls by 4× when $\Delta t$ falls by 4×.

**Findings:**

- **The full-cell spread is the same for both kernels.** On the coarse grid it is 0.93× the central kernel's, and on the fine grid 0.95×. M6's A/B ratios (16.6 coarse, 0.16 fine) came from two samples of an oscillation of the same amplitude. The central kernel's coarse A/B pair happened to fall at nearly equal phases of it.
- **The kernel changes the bias, not the oscillation.** Its mean error is +2.2 µm (coarse) and +1.6 µm (fine), against −20.9 and −13.5 µm for the central kernel.
- **Profile distortion.** The width is about 1% sharper than nominal, and the distortion RMS is 10 to 12 µm. Both are smaller than with the central kernel, and both shrink as $\epsilon/\Delta x$ grows.

## 5. Refinement trends

Ratios from 0.5 to 0.25 mm, logistic, $\epsilon/\Delta x=1.5$:

| Quantity | Ratio |
|---|---:|
| max $\lvert e\rvert$ | 0.63 |
| mean $e$ | 0.71 |
| spread | 0.50 |

At fixed $\Delta x$, the spread falls close to $(\epsilon/\Delta x)^{-2}$ on both grids. From $\epsilon/\Delta x=1.5$, the ratios are 0.57 at 2.0 and 0.26 at 3.0, against 0.56 and 0.25 for $(\epsilon/\Delta x)^{-2}$. These are observed ratios from two grid spacings. **No asymptotic order is claimed.** The 0.125 mm grid needed to test one was not run.

## 6. Long-horizon mass residuals

Phase-only runs, alignment A, $\epsilon=1.5\Delta x$. Final values are at the end of each horizon, in metres.

| Run | Horizon | naive | compensated | state-update rounding | RHS telescoping | double-double | growth exponent $b$ | class |
|---|---|---:|---:|---:|---:|---:|---:|---|
| D1 fine, logistic, $\Delta t$ | 5 s | $-7.87\times10^{-15}$ | $-7.86\times10^{-15}$ | $-7.85\times10^{-15}$ | $5.6\times10^{-22}$ | $-2.2\times10^{-19}$ | 1.48 | other systematic |
| D2 fine, central, $\Delta t$ | 5 s | $-8.41\times10^{-15}$ | $-8.40\times10^{-15}$ | $-8.39\times10^{-15}$ | $-1.5\times10^{-22}$ | $-2.2\times10^{-19}$ | 1.61 | other systematic |
| D3 fine, $\Delta t/2$ | 5 s | $-1.67\times10^{-14}$ | $-1.67\times10^{-14}$ | $-1.67\times10^{-14}$ | $-6.4\times10^{-22}$ | | 1.57 | other systematic |
| D4 fine, $2\Delta t$ | 5 s | $-3.44\times10^{-15}$ | $-3.45\times10^{-15}$ | $-3.45\times10^{-15}$ | $-1.4\times10^{-21}$ | | 1.55 | other systematic |
| D6 coarse, $\Delta t$ | 5 s | $-4.19\times10^{-17}$ | $-4.10\times10^{-17}$ | $-4.05\times10^{-17}$ | $-1.4\times10^{-20}$ | | 1.55 | random-walk-like |
| D7 fine, $\Delta t$ | **20 s** | $-9.87\times10^{-14}$ | $-9.89\times10^{-14}$ | $-9.89\times10^{-14}$ | $9.0\times10^{-22}$ | | 1.72 | other systematic |

On the fine grid the residual is sign-consistent and strongly trended ($R^2$ = 0.95 to 0.97), but it grows faster than linearly ($b\approx1.5$ to 1.7). The 20 s value is 3.1 times a linear extrapolation from 5 s. The coarse residual is not sign-consistent.

## 7. Floating-point diagnostics

- **Diagnostic summation versus evolution.** `naive` − `compensated` is at most $1.4\times10^{-17}$ m (D1), and $1.4\times10^{-16}$ m over 20 s (D7). This is the diagnostic's own summation error. The `compensated` residual is the actual evolution error of the float64 state. M6 was therefore reporting real state drift, not a diagnostic artefact.
- **Attribution.** The exact TwoSum state-update rounding carries the whole compensated residual. Right-hand-side telescoping and product rounding contribute at most about $10^{-20}$ m. The closure of `compensated` = `rounding` + `telescoping` was 2.2 to $3.4\times10^{-18}$ m.

  **M1 fails as written**, since its ceiling was $10^{-18}$ m. Each volume is a correctly rounded `fsum` scaled by $\Delta x$, so its representation floor is $\Delta x\,\mathrm{ulp}(\sum\phi)=3.55\times10^{-18}$ m on both grids. The ceiling was set below what the diagnostic can resolve. The measured closure lies within that floor.
- **Precision dependence.**
  - **M2 passes.** The double-double state reduced the 5 s residual by $2.8\times10^{-5}$ (logistic) and $2.6\times10^{-5}$ (central).
  - **M3 passes.** The float32 state raised it by $8.1\times10^8$, close to the unit round-off ratio $5.4\times10^8$.
- **Time-step dependence.** The loss per step is roughly constant: $4.3\times10^{-20}$ m at $2\Delta t$, $4.9\times10^{-20}$ at $\Delta t$ and $5.2\times10^{-20}$ at $\Delta t/2$. The drift per unit time therefore scales with the number of steps. That is consistent with per-update rounding, and not with a truncation error of the time integration, which would fall with $\Delta t$.
- **Kernel normalisation and interface reconstruction.** By construction neither enters the residual: the injected mass is the sum of the actual source, and no estimator is involved. The near-identical D1 and D2 values confirm the kernel shape is immaterial.
- **Where the rounding happens** (exploratory, not pre-registered; 4,000 steps, 0.5 CPU s). The loss is concentrated in the near-saturated vapour band $1-10^{-6}<\phi\le1-10^{-12}$, where increments are comparable to $\mathrm{ulp}(1)$. On the fine grid, 69,620 cell updates had their increment absorbed entirely. The coarse grid had none. Over those first steps the net rounding was slightly positive, opposite to the long-run trend. The localisation supports a rounding-absorption mechanism near $\phi\approx1$. The super-linear growth and the sign onset are not yet explained.
- **M4 passes.** Over 20 s, max $\lvert$compensated$\rvert$ is $2.0\times10^{-11}$ of the analytical volume change, against the $10^{-10}$ ceiling.

**Conclusion on drift.** The scheme has no conservation defect. Its discrete mass identity is exact, and the drift disappears when the state update is error-free. What remains is float64 state-update rounding, localised near $\phi\approx1$, scaling with step count and precision. It does not amount to exact conservation. The residual grows super-linearly and should be monitored on longer or finer runs.

## 8. Regression tests

Full suite: **93 passed and 3 strict expected failures** (206.0 s). This is the 86 from M6 plus 7 new tests. The prescribed-growth golden values and all M1 to M6 tests pass unchanged. No existing test was weakened: the two edited tests now name `"central"`, so they test exactly what they did before.

New tests:

- **`tests/test_m7_default_kernel.py`** checks:
  - the logistic default;
  - explicit `central` against the pre-switch fingerprints, bitwise;
  - phase-mass consistency for both kernels;
  - legacy-path independence.
- **`tests/test_m7_alignment_invariants.py`** checks:
  - that batched rows are bitwise independent of batch composition and order;
  - per-offset phase mass, single crossing and phase bounds.

Reproduction:

```sh
.venv/bin/python -m scripts.heatflux_audit.m7 pilot
.venv/bin/python -m scripts.heatflux_audit.m7 history
.venv/bin/python -m scripts.heatflux_audit.m7 alignment coarse fine
.venv/bin/python -m scripts.heatflux_audit.m7 drift
.venv/bin/python -m scripts.heatflux_audit.m7 drift_long
.venv/bin/python -m scripts.heatflux_audit.m7 alignment finest   # refused by the gate at ~295 CPU s
.venv/bin/python -m pytest tests -q -rxX
```

## 9. Limitations

- **Refinement and convergence.** Two grid spacings only. Refinement trends are observed ratios, and no convergence order is established. The 0.125 mm grid is unrun.
- **Coupled alignment.** The alignment study is phase-only with the exact rate. Coupled alignment was checked only for the two M3 alignments (in M6).
- **Unexplained drift features.** The super-linear growth of the fine-grid rounding residual, and its early-time sign, are not explained. The 20 s horizon does not bound longer runs.
- **Two criteria failed as written.** A3 and M1 failed. The failures are attributed, with a direct computation for A3 and the representation floor for M1. They were not re-scored.
- **Scope.** The default and every result apply to the matched-density, motionless, planar one-phase sharp-interface Stefan components and their phase-field transport. General 2-D diffuse-interface boiling, curved interfaces, two-sided heat transfer, variable-density phase change and 3-D boiling remain unverified.

## 10. Recommended M8 scope (awaiting approval)

**CONDITIONAL GO**, staying in the planar benchmark:

1. **Finest-grid alignment, staged.** Run the 0.125 mm alignment study as its own approved budget of about 300 CPU s for 16 rows over 5 s. A reduced first stage (8 logistic offsets, about 150 s) would give a third point for the bias and the spread.
2. **Mechanism of the residual growth.** Use the TwoSum harness to bin the rounding loss by $\phi$ band over the 20 s run. Test a mathematically neutral reformulation as a diagnostic only, for example evolving $1-\phi$ in the vapour bulk or using a compensated state update. Do not change the solver default without a separate decision.
3. **Coupled multi-offset check.** On the coarse grid only (about 6 CPU s per case), confirm that the phase-only alignment picture holds with thermal feedback.

Physical scope should not expand on the basis of these numerical tests.
