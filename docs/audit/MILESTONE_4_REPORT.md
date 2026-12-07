# Milestone 4 · Conservative moving cut-cell thermal interface

**Decision: CONDITIONAL GO.** The new sharp-interface operator passed every isolated test, and it removed the M3 failure in the M3 local replay. In the unchanged five-second M3 protocol, all eight coupled trajectories (four cases, two initial-temperature variants) completed. The physical bookkeeping errors relative to the analytical increments were at most 0.014% (latent), 0.16% (sensible) and 0.002% (wall heat). Energy residuals stayed at or below $1.1\times10^{-10}$ J/m². No temperature fell below saturation, and no clipping or velocity rescaling was used.

The pre-registered GO rule required every criterion in both variants. One criterion failed in two primary cases: the stored instantaneous rate exceeded the 15% tolerance at the **first update only**. This is attributed to reading M3's cell-centre initial values as finite-volume cell averages. The finite-volume-consistent variant passed every criterion in all four cases. The remaining systematic error is a $\phi=0.5$ lag of 13 to 23 µm behind the conservative vapour volume, which is within thresholds. It is attributed to phase transport, not to the thermal operator. **DO NOT HEADLINE YET.** The operator is a labelled sharp-interface benchmark operator and is not a discretisation of the diffuse Eqs. (9) to (11).

## 1. Recovery and provenance

| Item | Value |
|---|---|
| Branch and starting HEAD | `research/heat-flux-closure` at `babf701`, with only the pre-existing untracked `.DS_Store` |
| Recovered suite | 67 passed and 3 strict expected failures (58.8 s), matching the M3 report |
| Operator, protocol and derivation commit | `590e477`, committed before any five-second coupled trajectory |
| Executable for all M4 evidence | `590e477` with a clean `src/` (recorded per section in the JSON) |
| Platform | macOS 26.6.2 arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, pytest 9.2.0, local CPU |

The M1, M2 and M3 reports, the M3 JSON records and the strict expected-failure tests are unchanged. [Derivation and pre-registration](MILESTONE_4_DERIVATION.md) · [M4 results](../../scripts/heatflux_audit/results/milestone_4.json) · [M3 report](MILESTONE_3_REPORT.md)

## 2. Derivation summary

The [derivation](MILESTONE_4_DERIVATION.md) defines the stored energy as sensible heat over the vapour volume plus $\rho h_{lv}\delta$. It shows that the moving-boundary transport term vanishes at a saturated interface. The resulting discrete operator holds:

- **Unknowns.** Full-cell average superheats.
- **Interface control volume (ICV).** $[j\Delta x,\delta]$, with volume $V\in[0.5,1.5)\Delta x$. Cut cells thinner than $0.5\Delta x$ are merged with the upstream cell.
- **Interface flux.** A Dirichlet conductance $q_\Gamma=2k\theta_\Gamma/V$ with $\theta=0$ at the actual interface. The same $q_\Gamma$ supplies the phase source $M$ (normalised on the $\lvert\nabla\phi\rvert$ kernel so that $\Delta x\sum M=q_\Gamma/h_{lv}$), the displacement, the latent transfer and the single thermal sink. No $S_T$ term is added.
- **Re-partition.** A linear profile that vanishes at the interface shares the ICV energy as it moves.

This yields the exact per-step identity $E^{n+1}-E^n=\Delta t\,q_w$ per half. Under $\Delta t\le\rho C_pV/[k(1/d+2/V)]$, which is $0.09375\,\Delta x^2/\alpha$ at the merge threshold, every update is a non-negative combination. Temperatures below saturation therefore cannot occur, and none are clipped.

In the coupled path the thermal cut follows $\delta_V=\Delta x\sum\phi$. This value obeys the same mass balance exactly, so the measured flux mismatch was at most $1.4\times10^{-17}$ m.

## 3. Isolated operator verification

These are standalone runs of `CutCellStefan1D` without a phase field. The superheat starts from the exact similarity cell averages unless stated. Each step checks energy and bounds. Errors are signed, relative to each run's own analytical increment.

| Test | Grid (mm) | Events | Result |
|---|---|---|---|
| Stationary interface, linear profile | 0.5, 0.25; $\alpha$ = 0.3, 0.567, 0.817 | fixed front | One-step change ≤ $1.5\times10^{-14}$ K. $q_\Gamma=k\theta_w/\delta$ to $1.5\times10^{-12}$ relative |
| Stationary, relaxation from cold vapour, 40 s | 0.5, 0.25 | fixed front | Converged to the linear state within $2.7\times10^{-11}$ K. Energy residual ≤ $9.3\times10^{-11}$ J/m² |
| Moving within one cell, 0.4 s | 0.5 | none | Displacement +0.015%. Step residual $6.2\times10^{-14}$ J/m² |
| Interface crossing a face, 0.4 s | 0.5 | 1 face | $q_\Gamma$ change across the event $2.3\times10^{-6}$ relative. Minimum vapour superheat $4.8\times10^{-10}$ K |
| ICV split at a cell centre, 0.4 s | 0.5 | 1 split | $q_\Gamma$ change $2.3\times10^{-6}$ relative |
| Merge threshold below the step bound | 0.5, $\alpha_{\min}$ = 0.1, 0.02 | oscillating merges | Minimum −1.12 K and −1.38 K. Rate errors of $10^2$ to $10^3$. The constructor refuses this setting |
| Merge threshold within the bound | 0.5, $\alpha_{\min}$ = 0.5, 0.25 | 6 splits | Positive. Results agree to 0.0003 percentage points |

**Repeated crossings, $t$ = 2 to 12 s, two alignments** (B shifted by a quarter coarse cell):

| $\Delta x$ (mm) | Alignment | Face / split events | Displacement error | Sensible error | Observed order | Max $q_\Gamma$ change at events | Max step residual (J/m²) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1.0 | A / B | 6 / 7 | +0.0250% / +0.0244% | −0.0231% / −0.0232% | | $1.2$ / $1.8\times10^{-4}$ | $3.7\times10^{-14}$ |
| 0.5 | A / B | 13 / 12 | +0.0062% / +0.0061% | −0.0065% / −0.0071% | 2.02 / 1.99 | $2.9$ / $3.1\times10^{-5}$ | $3.4\times10^{-14}$ |
| 0.25 | A / B | 25 / 25 | +0.0015% / +0.0015% | −0.0017% / −0.0015% | 2.00 / 2.04 | $7.8$ / $7.3\times10^{-6}$ | $3.7\times10^{-14}$ |

Every vapour cell stayed strictly above saturation and below the wall value. Over 10 s the cumulative energy residual was at most $2.2\times10^{-11}$ J/m². No inward event occurred. On the M3 window (30 to 35 s) with cell-average starts, the displacement errors were 0.013%, 0.0033% and 0.0008%, and the sensible errors −0.12%, −0.031% and −0.0074%, at 1, 0.5 and 0.25 mm. Observed orders were 1.97 to 2.13. Operator cost was 19 to 24 µs per step.

**Point-value start.** M3's cell-centre exact values are an inconsistent finite-volume state in the cut cell. Read as averages, they still give accurate five-second results: displacement −0.014% at 0.5 mm, +0.0003% at 0.25 mm. But the **first-step** rate error is 58% at 0.5 mm and 1.3% at 0.25 mm. This motivated the pre-registered second variant.

## 4. M3 local replay

The M3 coarse-A legacy trajectory was re-run to elapsed 1.795750 s, and the stored state was replayed.

| Quantity at $x=+17.250$ mm | Legacy M2 stencil, same state | Cut-cell operator, same state | M4 coupled trajectory, same instant |
|---|---:|---:|---:|
| Edge-cell superheat now (K) | $9.603\times10^{-6}$ | $9.603\times10^{-6}$ | 0.042099 (exact cell average 0.042205) |
| Interface sink (W/m²) | 0.292135 (assigned share) | $4.94\times10^{-4}$ ($q_\Gamma$, from the near-zero head) | 2.717171 (exact 2.717116) |
| Conduction in (W/m²) | 0.281131 | 0.346298 (into the ICV) | 2.725326 |
| Next-step superheat (K) | **−4.151910 × 10⁻⁶** (reproduces M3) | **+4.42 × 10⁻⁴** | positive; trajectory minimum 0.0188 K |
| ICV positivity margin | n/a | 0.911 | n/a |

The legacy step reproduces the recorded undershoot exactly. Applied to the same degraded state, the operator's sink scales with the local thermal head and the cell stays positive. On its own trajectory the cell is within 0.25% of its exact average, and $q_\Gamma$ is within 0.002% of the analytical interface flux. $\delta_V$ is within 0.21 µm of the analytical front, and the energy residual is $1.8\times10^{-12}$ J/m². The replay used 3.4 CPU s for the legacy run and 1.6 CPU s for the M4 run.

## 5. Unchanged M3 protocol rerun

All eight trajectories completed 5.000 s. Errors are at five seconds, per half, using each case's own analytical start. Both halves gave identical values. The front is the interpolated $\phi=0.5$ crossing. "Gap" is the crossing minus the conservative vapour volume.

**Primary variant: unchanged M3 initial arrays.**

| Case | Front sim / exact (mm) | Position | Displacement | Latent | Sensible | Wall | Max stored rate error | Outward crossings per half | Gap (µm) | Max energy residual (J/m²) | Min vapour superheat (K) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse A | 18.105498 / 18.128283 | −0.126% | −1.768% | −0.014% | +0.159% | +0.002% | **58.28%** (first update) | 2 | −22.60 | $5.6\times10^{-12}$ | 0.0188 |
| Coarse B | 18.221574 / 18.244071 | −0.123% | −1.793% | +0.000% | +0.008% | +0.001% | 4.93% | 2 | −22.50 | $5.5\times10^{-12}$ | 0.0367 |
| Fine A | 18.113940 / 18.128283 | −0.079% | −1.024% | +0.000% | −0.001% | +0.000% | 1.31% | 5 | −14.35 | $1.05\times10^{-10}$ | 0.0182 |
| Fine B | 18.230917 / 18.244071 | −0.072% | −1.043% | −0.002% | +0.027% | +0.000% | **33.28%** (first update) | 5 | −13.12 | $1.03\times10^{-10}$ | 0.0186 |

**Sensitivity variant: exact cell-average start, same $\phi_0$.**

| Case | Front sim / exact (mm) | Position | Displacement | Latent | Sensible | Wall | Max stored rate error | Outward crossings per half | Gap (µm) | Max energy residual (J/m²) | Min vapour superheat (K) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse A | 18.105658 / 18.128283 | −0.125% | −1.756% | +0.003% | −0.031% | +0.000% | 0.11% | 2 | −22.67 | $5.8\times10^{-12}$ | 0.0374 |
| Coarse B | 18.221559 / 18.244071 | −0.123% | −1.794% | +0.003% | −0.032% | +0.000% | 0.15% | 2 | −22.56 | $5.9\times10^{-12}$ | 0.0367 |
| Fine A | 18.113912 / 18.128283 | −0.079% | −1.026% | +0.001% | −0.007% | +0.000% | 0.11% | 5 | −14.38 | $1.05\times10^{-10}$ | 0.0182 |
| Fine B | 18.230871 / 18.244071 | −0.072% | −1.047% | +0.001% | −0.007% | +0.000% | 0.06% | 5 | −13.21 | $1.03\times10^{-10}$ | 0.0187 |

**Criteria (unchanged thresholds).**

| Check | Primary | Sensitivity |
|---|---|---|
| Front position ≤ 0.25%, displacement ≤ 5% | pass, all four | pass, all four |
| Latent ≤ 5%, sensible ≤ 20%, wall ≤ 1% | pass, all four | pass, all four |
| Energy ≤ $10^{-8}$ J/m², mass ≤ $10^{-12}$ kg/m² | pass. Max physical $1.05\times10^{-10}$, update $2.1\times10^{-11}$, mass $8.4\times10^{-15}$ | pass |
| Reflection | pass. Front difference ≤ $3.5\times10^{-18}$ m, paired events | pass |
| Geometry, no clipping or rescaling | pass | pass |
| Temperature and phase bounds | pass. Temperature in $[T_{sat},9.93]$ K, phase in $[0,1]$ | pass |
| Alignment sensitivity, A − B at 5 s | pass. Coarse 0.025 / 0.014 / 0.151 pp, fine 0.019 / 0.003 / 0.028 pp (displacement / latent / sensible) | pass. Coarse 0.038 / 0.000 / 0.002, fine 0.020 / 0.000 / 0.000 pp |
| Repeated crossings | **fail in coarse A and fine B** on the 15% rate sub-check only. Counts, direction, completion and budgets pass | pass, all four |

**Rate excursion.** The 58.28% and 33.28% values occur at the first stored update only. From 0.05 s onward the maximum deviation was at most 0.063% in every case. At every crossing event it was at most $5.6\times10^{-5}$. The sensitivity variant, which differs only in the initial superheat, shows at most 0.15% at its first update. The excursion is therefore an initial-state inconsistency between point values and cell averages. It is not a dynamical property of the operator.

**Energy drift.** The physical residual grows roughly linearly with step count, from $1.1\times10^{-11}$ at 1 s to $1.05\times10^{-10}$ J/m² at 5 s on the fine grids. It is identical across alignments and initial variants and stays far below the threshold. It is consistent with floating-point accumulation over 160,000 steps of an $O(10^2)$ J/m² total. No physically secular drift was found.

**Cost.** The four primary cases used 66.4 CPU s and the four sensitivity cases 100.4 CPU s, on a loaded machine. Attribution used 6.0 CPU s. The total stayed under the five-minute ceiling.

## 6. Heat partition: M3 versus M4

At the common elapsed time 2.20 s, signed errors were as follows (M4 primary; sensitivity in brackets where different):

| Case | M3 position | M4 position | M3 displacement | M4 displacement | M3 latent | M4 latent | M3 sensible | M4 sensible | M3 min temperature (K) | M4 min vapour superheat (K) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse A | +0.163% | −0.069% | +4.53% | −2.16% | +6.83% | −0.035% (+0.005%) | −64.09% | +0.36% (−0.061%) | −0.043 | +0.019 |
| Coarse B | +0.146% | −0.075% | +4.01% | −2.44% | +6.71% | −0.002% | −63.64% | +0.026% (−0.062%) | −0.042 | +0.037 |
| Fine A | +0.112% | −0.060% | +3.32% | −1.65% | +4.89% | 0.000% | −46.54% | −0.002% (−0.015%) | −0.098 | +0.018 |
| Fine B | +0.107% | −0.057% | +3.00% | −1.80% | +4.96% | −0.006% | −47.12% | +0.061% (−0.015%) | −0.097 | +0.019 |

The heat partition went from a 46% to 64% sensible deficit in M3 to errors below 0.4% in M4. The M3 latent excess and front over-advance came from the probed rate (the M3 frozen-field attribution). Both are gone. Latent heat now matches the analytical increment to within 0.035%.

The front has changed sign: it lags by 1.0% to 2.4% of the displacement. It lags the conservative vapour volume as well as the exact front, so its source is the profile, not the heat.

**Front-lag attribution** (labelled diagnostic, not scored). The same conservative Allen–Cahn update, kernel, mobility and width were driven by the **exact analytical** interface rate, with no thermal coupling. At 5 s, $\phi=0.5$ lagged the vapour volume by 22.6 µm (coarse) and 14.35 µm (fine). The displacement errors were −1.68% and −1.07%. The coupled runs gave −22.6 and −14.35 µm, and −1.77% and −1.02%. The vapour volume itself stayed within 0.001 µm of exact. The front lag is therefore a property of phase transport under the |∇φ| source with $\gamma=U_*$ and $\epsilon=1.5\Delta x$. At like alignment it reduced from −1.77% to −1.02% between the two grids. Two grids give no asymptotic order.

## 7. Regression tests

Full suite after M4: **77 passed and 3 strict expected failures** (208.6 s, loaded machine). The legacy prescribed-growth golden values, M1 probe closure, M2 coupling and M3 repeated-crossing records pass unchanged. The three strict expected failures still fail as recorded: two legacy closure defects and the M2 stencil's below-saturation cooling. The legacy path is unchanged by construction: the default `thermal_operator="legacy"` follows the original code, with its shared tail factored into a helper without arithmetic changes.

New tests:

- `tests/test_cutcell_stefan.py` checks the exact linear steady state, the one-step energy identity and positivity on random data, flux continuity across a split, conservation and convergence over repeated crossings, refusal of a merge threshold beyond the step bound, and a short coupled run that is bitwise symmetric with zero remap heat.
- `test_cutcell_repeated_crossings_preserve_temperature_bounds` passes on the configuration of the legacy strict failure, extended from 1.24 to 1.3 s to include the second crossing.

Reproduction from the repository root:

```sh
.venv/bin/python -m scripts.heatflux_audit.m4 operator
.venv/bin/python -m scripts.heatflux_audit.m4 replay
.venv/bin/python -m scripts.heatflux_audit.m4 study
.venv/bin/python -m pytest tests -q -rxX
```

## 8. Limitations

- **Benchmark operator, not the paper's discretisation.** The operator discretises the sharp one-phase Stefan problem. It agrees with Roccon's diffuse model only through the integrated mass and energy identities of the derivation (§3). No claim is made about a finite-$\epsilon$ discretisation of Eqs. (9) to (12).
- **Scope.** The verified scope is planar, transversely uniform, matched density and heat capacity, motionless, one-phase, with saturated liquid. Curvature, two-sided conduction, condensation, density change and 2-D or 3-D geometry are untested. The ICV construction is one-dimensional.
- **Upper bound at splits.** The upper temperature bound is checked numerically at splits, not proven there (derivation §7).
- **Rate scoring.** The rate check used by M3 counts the first update. Under the unchanged array start it fails in two cases.
- **Front lag.** The φ = 0.5 front lag is within threshold but systematic. Convergence has been observed on two grids only.
- **Mobility.** $\gamma$ still comes from the M1 probe at $t_0$. That probe is no longer used in the update.
- **CPU timings.** These come from a loaded shared machine. They are budgets, not benchmarks.

## 9. Scientific qualification

The evidence supports one claim: for the matched-density planar Stefan benchmark, a conservative moving cut-cell thermal interface with a Dirichlet saturation conductance and one shared interface flux:

- conserves total energy to round-off;
- stays above saturation through repeated cell crossings without correction;
- reproduces the analytical heat partition at second order in isolation;
- removes the M3 sensible deficit and undershoot in the coupled solver.

It does not support claims about general 2-D boiling, curved interfaces, density expansion or 3-D phase change.

## 10. Recommendation for M5 (awaiting approval)

Under the pre-registered rule the outcome is a **CONDITIONAL GO**. M5 should address the two remaining discrepancies and should not expand the geometry:

1. **Initial-state consistency.** Decide, as a protocol amendment requiring approval, whether the finite-volume cell-average start becomes the standard initialisation for cut-cell runs. Alternatively, score the rate criterion from the second update.
2. **Phase-profile transport lag.** Keep the thermal operator fixed and study why the $\phi=0.5$ crossing lags the conservative volume under the exact rate. Candidates are the discrete source kernel, the mobility $\gamma/U$ and $\epsilon/\Delta x$. Use the phase-only harness, and pre-register criteria for the gap rather than the thermal errors.

A third grid at 0.125 mm (twice the cells and four times the steps of the fine grid) would be needed to estimate an order for the lag. Its cost should be timed with a short pilot before approval. General 2-D extension should wait until the lag is understood.
