# Milestone 6 · Logistic-kernel reassessment and coupled confirmation

**Decision on the kernel: recommend `cut_source_kernel="logistic"` (K2) as the new default for cut-cell runs.** The code default is left as `"central"` (K1, M4) pending your approval.

**M7 recommendation: CONDITIONAL GO.**

- **Re-scoring.** Under the prospectively amended M6 criteria, the post-hoc re-scoring of the frozen M5 phase-only evidence passes for K2. The original M5 result stays CONDITIONAL GO.
- **Coupled confirmation.** This used the unchanged M4 thermal operator and cell-average initialisation. K2 passed every pre-registered non-regression criterion (N1 to N8) on all four M3 cases. It reduced the five-second $\phi=0.5$ displacement error from between −1.79% and −1.03% to between −0.04% and +0.18%. Heat partition, conservation, symmetry and bounds were unchanged within round-off.
- **What remains.** Two bounded discrepancies keep M7 conditional:
  - on the coarse grid, the A/B alignment spread of the front is 1.70 µm, about 15 times K1's;
  - the fine-grid phase-mass residual shows a small systematic round-off drift.
- **Scope.** **DO NOT HEADLINE YET.** Everything here concerns the matched-density planar sharp-interface Stefan components and their phase-field transport.

## 1. Provenance

| Item | Value |
|---|---|
| Starting state | `research/heat-flux-closure` at `6217cf9`, only untracked `.DS_Store`. Suite verified at 85 passed, 3 strict expected failures |
| Protocol, thresholds and harness frozen | `db8199c`, before any M6 simulation |
| Evidence executable | `db8199c` with a clean `src/`, recorded per JSON section. The coupled stage ran from the working tree after a post-processing fix to `scripts/heatflux_audit/m6.py` (§5). `src/` was unchanged |
| Platform | macOS 26.6.2 arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, local CPU |
| Files read, not written | `milestone_5.json`, `milestone_4.json`, all M1 to M5 documents |

[Protocol](MILESTONE_6_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_6.json) · [M5 report](MILESTONE_5_REPORT.md) · [M4 report](MILESTONE_4_REPORT.md)

## 2. Original M5 versus amended M6 criteria

**This is a post-hoc re-scoring of M5 evidence, not a new validation.** The amended definitions were written after the M5 values were known.

| Criterion | M5 definition | M5 outcome, K2 | M6 definition | M6 outcome, K2 | M6 outcome, K1 |
|---|---|---|---|---|---|
| Gap reduction ≥ 50% (final and maximum, four cases) | as left | pass (83% to 98%) | unchanged | pass | n/a (relative to K1) |
| E1 displacement reduced, K rows | as left | pass | unchanged | pass | n/a |
| Phase bounds, one crossing per sample | as left | pass | unchanged | pass | pass |
| Phase mass | ≤ $10^{-15}$ m | **fail** ($8.9\times10^{-15}$) | **A:** ≤ $10^{-12}$ m | pass ($8.9\times10^{-15}$) | pass ($1.06\times10^{-14}$) |
| Alignment | offset-block spread ≤ K1 | **fail** (3.43 vs 3.23 µm; 1.66 vs 1.52 µm) | **B:** A/B spread ≤ $0.25\bar\ell$ | pass | pass |
| **Overall** | | **CONDITIONAL GO (stands)** | | **pass** | pass |

**Frozen B thresholds** use the E1 position error at elapsed 5 s from the frozen M5 K-block rows. The harness asserts these values:

| Resolution | $\bar\ell$ (K1 mean lag) | Ceiling | $S_{K2}$ | $S_{K1}$ | $S_{K2}/S_{K1}$ |
|---|---:|---:|---:|---:|---:|
| Coarse | 22.548 µm | 5.637 µm | 1.694 µm | 0.102 µm | **16.6** |
| Fine | 13.735 µm | 3.434 µm | 0.197 µm | 1.223 µm | 0.161 |

K2 passes B with room to spare in absolute terms. On the coarse grid, however, its alignment spread is much larger *relative* to K1's. This is because K1's coarse lag happens to be nearly alignment-independent. The supplementary M5 offset-block spreads are unchanged: 3.43 vs 3.23 µm (coarse) and 1.66 vs 1.52 µm (fine).

## 3. Phase-mass residual history (new diagnostic)

The eight K1 and K2 K-block rows were re-run with the residual sampled every 0.05 s. **All eight reproduce the M5 final residual and final gap bit for bit.** Cost: 12.5 CPU s.

| Row | Final residual (m) | Max $\lvert$residual$\rvert$ (m) | Linear trend (m/s) | $R^2$ | Systematic? |
|---|---:|---:|---:|---:|---|
| Coarse K1 A / B | $+1.4\times10^{-17}$ / $-1.6\times10^{-17}$ | $3.8$ / $2.9\times10^{-17}$ | $+4\times10^{-18}$ / $-5\times10^{-18}$ | 0.30 / 0.56 | no / no |
| Coarse K2 A / B | $-4.2\times10^{-17}$ / $-6.4\times10^{-17}$ | $4.2$ / $6.8\times10^{-17}$ | $-7\times10^{-18}$ / $-1.1\times10^{-17}$ | 0.80 / 0.91 | no / yes |
| Fine K1 A / B | $-8.4\times10^{-15}$ / $-8.1\times10^{-15}$ | $8.4$ / $8.1\times10^{-15}$ | $-1.66$ / $-1.61\times10^{-15}$ | 0.96 / 0.95 | yes / yes |
| Fine K2 A / B | $-7.9\times10^{-15}$ / $-7.5\times10^{-15}$ | $7.9$ / $7.5\times10^{-15}$ | $-1.57$ / $-1.51\times10^{-15}$ | 0.97 / 0.96 | yes / yes |

The fine-grid residual drifts linearly and negatively for **both** kernels at almost the same rate. It is a kernel-independent floating-point accumulation over 160,000 updates, plausibly a rounding bias when small increments are added to $\phi\approx1$ in the vapour bulk. That cause is not isolated here. Extrapolated linearly, the drift reaches the $10^{-12}$ m ceiling after about 600 s of simulated time. **Passing criterion A at 5 s does not establish exact mass conservation**, and longer runs should monitor it.

## 4. Coupled comparison

Four M3 cases, 5 s each, with identical settings except the kernel:

- unchanged M4 operator;
- A1 cell-average start;
- $\epsilon=1.5\Delta x$;
- $\gamma=U_*$ from the initial arrays;
- M3 grids and steps.

The K1 rerun **reproduces the M4 sensitivity records bit for bit** in its final front, vapour volume, sensible change, wall heat, mass change and energy residual. That confirms the default path is the verified M4 path. Values below are for the right half; mirror symmetry is exact.

| Case | Kernel | E1 displacement | E1 position (µm) | E2 position (µm) | Latent | Sensible | Wall | E1 − E2 gap (µm) | Min vapour superheat (K) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse A | K1 | −1.756% | −22.62 | +0.045 | +0.0033% | −0.0305% | +0.0003% | −22.67 | 0.0374 |
| | K2 | **−0.040%** | **+0.45** | +0.045 | +0.0033% | −0.0305% | +0.0003% | +0.41 | 0.0326 |
| Coarse B | K1 | −1.794% | −22.51 | +0.047 | +0.0035% | −0.0322% | +0.0003% | −22.56 | 0.0367 |
| | K2 | **+0.052%** | **+2.15** | +0.047 | +0.0035% | −0.0322% | +0.0003% | +2.10 | 0.0327 |
| Fine A | K1 | −1.026% | −14.37 | +0.011 | +0.0008% | −0.0074% | +0.0001% | −14.38 | 0.0182 |
| | K2 | **+0.175%** | **+1.79** | +0.011 | +0.0008% | −0.0074% | +0.0001% | +1.78 | 0.0158 |
| Fine B | K1 | −1.047% | −13.20 | +0.011 | +0.0008% | −0.0073% | +0.0001% | −13.21 | 0.0187 |
| | K2 | **+0.061%** | **+1.59** | +0.011 | +0.0008% | −0.0073% | +0.0001% | +1.58 | 0.0158 |

**Conservation and safeguards (K2, worst case):**

- maximum physical energy residual $9.97\times10^{-11}$ J/m², update residual $2.14\times10^{-11}$ J/m²;
- phase-mass residual $7.9\times10^{-15}$ kg/m², per-step volume–flux mismatch $1.4\times10^{-17}$ m;
- front symmetry $3.5\times10^{-18}$ m, with phase and temperature reflection differences exactly zero;
- temperature in $[T_{sat},9.929]$ K, phase in $[0,1]$;
- exactly two crossings at every stored state, no inward transition;
- clipping, velocity rescaling and saturation-remap heat identically zero;
- maximum stored rate error 0.15%.

Outward crossings per half were 2, 2, 6 and 5 for K2, against 2, 2, 5 and 5 for K1. In fine A the corrected front reaches one more cell centre within 5 s.

**Why the heat partition is unchanged.** In the coupled path the thermal operator sees the phase field only through $\delta_V=\Delta x\sum\phi$. With either normalised kernel, the conservative phase update gives $\delta_V^{n+1}=\delta_V^n+\Delta t\,q_\Gamma/(\rho h_{lv})$ exactly (M4 derivation §6). The kernel shape therefore changes the profile and its $\phi=0.5$ level, but not the thermal inputs, apart from round-off. The measured latent and sensible relative errors of K1 and K2 differ by at most $4\times10^{-13}$. A new regression test fixes this property.

**Alignment sensitivity.** The M3 five-second alignment checks pass for both kernels. The coupled A/B spread of the E1 position error was:

- **K2:** 1.697 µm (coarse) and 0.198 µm (fine);
- **K1:** 0.112 µm and 1.170 µm.

The ratios are 15.1 (coarse) and 0.17 (fine), matching the phase-only re-score. The signed A − B differences in displacement error were 0.093 and 0.115 percentage points for K2, against 0.038 and 0.020 for K1, all far below the 2-point M3 ceiling.

**Non-regression criteria** (the protocol's tolerances):

| | N1 M3 criteria | N2 front ≥ 2× better | N3 phase mass | N4 heat partition | N5 energy | N6 symmetry | N7 bounds and safeguards | N8 alignment |
|---|---|---|---|---|---|---|---|---|
| Coarse A | pass | pass (44×) | pass | pass | pass | pass | pass | pass |
| Coarse B | pass | pass (34×) | pass | pass | pass | pass | pass | pass |
| Fine A | pass | pass (5.9×) | pass | pass | pass | pass | pass | pass |
| Fine B | pass | pass (17×) | pass | pass | pass | pass | pass | pass |

## 5. Execution record and budget

The first coupled attempt (119.5 CPU s) completed all eight trajectories. It then failed in my post-processing: the safeguard counters were read from `records[0]`, the initial state, which does not carry them. No results had been written. The fix reads the counters from the advanced states only and checkpoints each kernel's raw trajectories (`coupled_raw_K2`, `coupled_raw_K1`) before scoring. The physics code was not touched. The rerun took 117.8 CPU s: 60.5 for K2 and 57.3 for K1.

The K1 rerun gate ($2\times$ measured K2 ≤ 280 s) was met. Total M6 numerical cost was about 250 CPU s (re-score < 1, residual history 12.5, failed attempt 119.5, coupled 117.8), within the five-minute authorisation.

## 6. Regression tests

Full suite: **86 passed and 3 strict expected failures** (102.8 s). The prescribed-growth golden values, M1 to M5 tests and the M4 cut-cell tests are unchanged and pass. The three recorded strict failures persist.

The new test, `tests/test_m6_kernel_neutrality.py`, checks a 2 s coupled run on a coarse grid. Between kernels it requires the vapour volume to agree to $10^{-14}$ m and the sensible and wall heat to agree to $10^{-11}$ J/m². It also requires the logistic kernel to halve the $\phi=0.5$ gap, with energy closure and positivity.

Reproduction:

```sh
.venv/bin/python -m scripts.heatflux_audit.m6 rescore
.venv/bin/python -m scripts.heatflux_audit.m6 residual
.venv/bin/python -m scripts.heatflux_audit.m6 coupled
.venv/bin/python -m pytest tests -q -rxX
```

## 7. Limitations

- **Post-hoc re-scoring.** The amended phase-only criteria were defined with the M5 results in view. Only the residual history and the coupled confirmation were pre-registered experiments.
- **Coarse alignment spread.** K2's coarse A/B spread (1.7 µm) is within the absolute ceiling but 15 times K1's. Its remaining error is a grid-phase oscillation, characterised only over two alignments plus the M5 offset block.
- **Fine-grid round-off drift.** The phase-mass residual drifts systematically (about $-1.6\times10^{-15}$ m/s) for both kernels. It is not yet explained beyond plausible rounding bias, and it is untested beyond 5 s.
- **Limited resolution and settings.** There are two grids, one $\epsilon/\Delta x$ and one mobility rule, so no convergence order is available for the residual front error.
- **Scope.** Verified scope is the matched-density, motionless, planar one-phase sharp-interface Stefan components. Phase-field transport accuracy is characterised only in that planar setting. General 2-D diffuse-interface boiling, variable-density phase change and 3-D boiling remain **unverified**. Nothing here validates Roccon's diffuse-interface equations.

## 8. Recommendation for M7 (awaiting approval)

**CONDITIONAL GO.**

1. **Default change.** On approval, change the default `cut_source_kernel` to `"logistic"` for cut-cell runs only, keeping `"central"` for M4 reproduction. Record the change as a protocol amendment.
2. **The bounded discrepancies, before any geometry expansion:**
   - characterise K2's grid-phase oscillation over a denser set of alignments and a third resolution (0.125 mm), with a short timing pilot first;
   - run the fine-grid residual to a longer horizon, or with compensated summation in a diagnostic copy, to establish whether the drift is purely round-off.
3. **Then scope.** Only then consider a first curved-interface or two-sided test, with a separate protocol.
