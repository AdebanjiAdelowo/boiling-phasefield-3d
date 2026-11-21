# Milestone 6 protocol · Logistic-kernel reassessment and coupled confirmation

**Frozen before any M6 simulation.** The starting point is `6217cf9`, which recorded M5 as CONDITIONAL GO. The M1 to M5 records, including `milestone_5.json` and its original evaluation, are not rerun or modified. The M4 thermal operator `CutCellStefan1D` is unchanged. Scope remains the matched-density, motionless, planar one-phase Stefan benchmark. [M5 protocol](MILESTONE_5_PROTOCOL.md) · [M5 report](MILESTONE_5_REPORT.md) · [M4 derivation](MILESTONE_4_DERIVATION.md)

**Disclosure.** The amended criteria below are defined after the M5 results were known. The re-scoring in §3 is therefore a **post-hoc re-scoring of M5 evidence**, not an independent validation. The only new experiments are the residual-history diagnostic (§4) and the coupled confirmation (§5). Their criteria are fixed here before they run.

## 1. Kernels compared

| Name | Option | Definition |
|---|---|---|
| K1 (M4 kernel, baseline) | `cut_source_kernel="central"` | weight $\lvert\phi_{i+1}-\phi_{i-1}\rvert$, normalised so that $\Delta x\sum M=q_\Gamma/h_{lv}$ |
| K2 (candidate) | `cut_source_kernel="logistic"` | weight $\phi_i(1-\phi_i)$, same normalisation |

## 2. Original M5 versus amended M6 phase-only criteria

| | M5 (historical, unchanged) | M6 (amended, prospective) |
|---|---|---|
| Gap reduction | 5 s gap and maximum gap each reduced ≥ 50% vs K1, four cases | unchanged |
| E1 displacement | reduced on every K row | unchanged |
| Bounds and geometry | phase in $[-10^{-8},1+10^{-8}]$, one crossing per half at every sample | unchanged |
| Phase mass | $\lvert$residual$\rvert$ ≤ $10^{-15}$ m | **A:** max $\lvert$phase-mass-derived front residual$\rvert$ ≤ $10^{-12}$ m over all candidate rows |
| Alignment | 5 s gap spread over offsets $f\in\{0,\tfrac14,\tfrac12,\tfrac34\}$ ≤ K1 spread | **B:** see below |

**Definition of A.** The residual is $\Delta x\sum\phi^n-\Delta x\sum\phi^0-\sum_k\Delta t\,\Delta x\sum M^k/\rho_v$, in metres, as recorded in M5 (`mass_residual_m`). The ceiling equals the M3 mass limit at unit density. Passing it is not a proof of exact conservation: it bounds accumulated round-off. §4 reports the residual's growth at both resolutions and whether it drifts systematically.

**Definition of B.** For a resolution $g\in\{$coarse, fine$\}$ and kernel $K$, let

$$
e_K^g(a)=\text{E1 position}-\delta_{\text{exact}}\quad\text{at elapsed }5\text{ s, alignment }a\in\{A,B\},
$$

taken from the frozen M5 K-block rows `K?_A` and `K?_B` (`position_error_m["e1"]`). This is the only elapsed time at which M5 recorded the E1 position error for both alignments.

- **Spread:** $S_K^g=\lvert e_K^g(A)-e_K^g(B)\rvert$.
- **Reference lag:** $\bar\ell^g=\tfrac12\left(\lvert e_{K1}^g(A)\rvert+\lvert e_{K1}^g(B)\rvert\right)$.
- **Criterion:** $S_{K2}^g\le0.25\,\bar\ell^g$ on each resolution.

The M5 offset block (L) is not part of B. It is reported as supplementary.

**Frozen thresholds** (computed from `milestone_5.json`, phase_only section, provenance `84ced09`, and asserted by the M6 harness):

| Resolution | $e_{K1}(A)$ (µm) | $e_{K1}(B)$ (µm) | $\bar\ell$ (µm) | Ceiling $0.25\bar\ell$ (µm) |
|---|---:|---:|---:|---:|
| Coarse (0.5 mm) | −22.5987 | −22.4965 | 22.5476 | **5.6369** |
| Fine (0.25 mm) | −14.3468 | −13.1235 | 13.7352 | **3.4338** |

**Consistency of B.** The definition uses only recorded quantities, at one common elapsed time. Both alignments share grid, kernel and mobility rule. B can therefore be computed consistently from the data, and no change of definition is needed. The candidate-to-baseline spread ratio $S_{K2}/S_{K1}$ is reported even if B passes. K1 is evaluated under A, B and the bounds criteria. Criteria defined relative to K1 do not apply to K1 itself.

## 3. Re-scoring

The harness reads the frozen M5 rows and reports:

- the original M5 outcome, as recorded and unchanged: CONDITIONAL GO, with alignment and mass failing;
- the amended M6 outcome for K2 and for K1.

No M5 file is written. K2 proceeds to §5 only if all M6 phase-only criteria pass.

## 4. Residual history diagnostic (new, phase-only)

This re-runs the eight M5 K-block rows: K1 and K2, alignments A and B, both resolutions. It uses the same batched arithmetic, recording the mass residual every 0.05 s. **Reproduction check:** the final residual and final gap must equal the M5 values bit for bit.

Reported for each row: the residual time series, its maximum absolute value, and a least-squares linear trend with $R^2$. A trend with $R^2\ge0.9$ and a consistent sign over the last 80% of samples is called systematic round-off drift. This classification describes the residual. It is not an acceptance criterion.

## 5. Coupled confirmation (only if §3 passes for K2)

**Configuration:** the four M3 cases (coarse and fine, A and B) for 5 s. Physical parameters, grids, time steps, $\epsilon=1.5\Delta x$ and the start times are as in M3. The unchanged M4 operator is used, with M5 amendment A1 cell-average initialisation. $\gamma=U_*$ is derived from the initial arrays as in the M4 sensitivity variant. The runs use `track_cell_crossings=True` and `energy_residual_limit=1e-5`, scored by the unchanged `m3.summarize` and `m3.compare_alignments`.

**Runs.** K2 runs first. Then K1 is rerun under identical settings. The K1 rerun must reproduce the M4 sensitivity records bit for bit in its final front, vapour volume, sensible change, wall heat and energy residual. If the measured cost of K2 plus the projected cost of K1 would exceed 280 CPU s, K1 is not rerun, and the frozen M4 sensitivity records are the comparator. That choice is stated in the report.

**Non-regression tolerances.** Each applies to K2 on every case, against K1 on the same case.

| ID | Quantity | Tolerance |
|---|---|---|
| N1 | All M3 criteria (unchanged thresholds) | pass |
| N2 | Front, E1 ($\phi=0.5$) | $\lvert$displacement error$\rvert_{K2}\le0.5\,\lvert\cdot\rvert_{K1}$, and $\lvert$position error$\rvert$ reduced |
| N3 | Phase mass | $\lvert$E2 − exact$\rvert_{K2}\le\lvert\cdot\rvert_{K1}+0.1$ µm; per-step volume–flux mismatch ≤ $10^{-15}$ m; M3 mass residual ≤ $10^{-12}$ kg/m² |
| N4 | Heat partition | $\lvert$latent$\rvert$, $\lvert$sensible$\rvert$, $\lvert$wall$\rvert$ relative errors each ≤ K1 value + 0.1 percentage point |
| N5 | Total energy | max $\lvert$physical$\rvert$ and $\lvert$update$\rvert$ residual ≤ $10^{-8}$ J/m² (the verified M3/M4 tolerance) |
| N6 | Mirror symmetry | M3 reflection check: front ≤ $10^{-11}$ m, phase ≤ $10^{-11}$, temperature ≤ $10^{-9}$ K, paired events |
| N7 | Bounds and safeguards | minimum vapour superheat > 0; temperature and phase within M3 bounds; exactly two crossings at every stored state; no inward transitions; clipping, rescaling and saturation-remap heat identically zero |
| N8 | Alignment | M3 alignment checks pass. Report $\lvert e(A)-e(B)\rvert$ of the coupled E1 position error and its ratio to K1 |

**Regression.** The full suite must pass with only the three recorded strict expected failures, and the prescribed-growth golden values must be unchanged.

## 6. Decision rule

- **Recommend K2 as the new default** only if §3 passes, N1 to N8 pass on all four cases, and the regression suite passes. The code default is changed only after your approval.
- If §3 passes but any N criterion fails, K2 stays opt-in and the failure is reported. A failure of N5, N6 or N7 attributable to the kernel is reported as a regression.
- **M7 recommendation:**
  - **GO:** K2 meets everything, and the remaining limitations are scope only.
  - **CONDITIONAL GO:** bounded discrepancies remain, for example the coarse alignment-spread ratio.
  - **NO-GO:** conservation, bounds or symmetry regress.

## 7. Budget

Estimated cost: re-scoring < 1 s; residual history 10 to 15 CPU s (eight rows); coupled K2 60 to 100 CPU s; K1 rerun 60 to 100 CPU s. Projected total 130 to 215 CPU s, under the authorised five minutes. Local CPU only, no GPU.
