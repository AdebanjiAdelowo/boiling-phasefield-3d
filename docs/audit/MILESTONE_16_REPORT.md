# M16 long-duration planar Stefan robustness, material sensitivity and initial-flux accuracy

**GO for M17, subject to approval.** Within the tested matched-density planar envelope, the evidence is sufficient to close the planar verification campaign. Section 12 lists the remaining limitations.

## Provenance

M16 started from `3d1ce61` on `research/heat-flux-closure` with a clean tree. The M1–M15 evidence and `src/` were unchanged, and remain unchanged at the end of M16. No M15 campaign was rerun.

| Commit | Content |
|---|---|
| `522b947` | Derivation, protocol and code, frozen before any production comparison |
| `81ce32b` | Code fix that does not affect criteria: JSON non-finite values |
| `1034af9` | Stage A evidence |
| `4cb59af` | Stage C evidence |
| `18f01bb` | Code fix that does not affect criteria: list/tuple sign comparison |
| `decbde2` | Stage D evidence |
| `b0a566d` | Stage E evidence |
| `caf3a16` | Stage F evidence, post-processing, tests and this report |

Supporting documents: [Derivation](MILESTONE_16_DERIVATION.md) · [Protocol](MILESTONE_16_PROTOCOL.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_16.json)

**Baseline:** 120 passed and 3 strict expected failures, in 75.98 CPU s.

**Failed runs** (both ledgered, and both rerun unchanged in criteria):

- Stage A attempt 1 computed correctly but could not be saved. A no-turn diagnostic produced `inf`, which the strict JSON writer rejected.
- Stage D attempt 1 stopped before any case. The reproduced reference signs (tuples) were compared with JSON lists.

## 1. Independent reference qualification (Stage A)

The M15 forward solver was reused unchanged and requalified over each full horizon. All seven configurations passed. The interface turns emerge from fixed wall schedules. No motion is prescribed.

| Case | Turn times (s) | Excursion $\epsilon$ (m) | Min $|J|$ outside windows | Min flux (W/m²) | $U$: position / flux / turn time | Energy residual |
|---|---|---:|---:|---:|---|---:|
| **B0L** | 0.3753, 0.8336, 1.3658, 1.8417, 2.3636, 2.8434 | 0.0780 | 0.123 | 1.047 | 1.3e-12 m / 1.4e-11 W/m² / 1.0e-12 s | 1.1e-11 |
| KC4 | 0.4951, 0.8472 | 0.0855 | 0.064 | 1.941 | 5.6e-13 / 9.6e-12 / 1.3e-12 | 4.6e-12 |
| AD | 0.3612, 0.8315 | 0.0622 | 0.135 | 1.074 | 9.1e-13 / 1.2e-11 / 7.8e-13 | 4.1e-12 |
| SL | 0.3419, 0.8309 | 0.0300 | 0.148 | 0.874 | 5.1e-13 / 1.2e-11 / 6.2e-13 | 2.9e-12 |
| SH | 0.4172, 0.8603 | 0.1434 | 0.116 | 1.362 | 1.7e-12 / 1.6e-11 / 8.6e-13 | 6.1e-12 |
| CQ | none (0.25 s) | 0.0553 | 0.589 | 1.942 | 7.4e-14 / 4.6e-12 / none | 3.3e-12 |
| CL | none (0.25 s) | 0.0309 | 0.075 | 2.000 | 7.5e-14 / 6.9e-12 / none | 5.0e-12 |

- **B0L sign pattern.** The six reversals alternate $+\to-$, $-\to+$ three times, with turn slopes of at least 4.97 W/(m² s), so none is a tangency. The sampled sign-change counts equal the event counts in every case.
- **Physical admissibility.** Across all configurations the front stays in [0.4905, 0.6434] m, both phases remain present, and the walls stay strictly signed ($g_1\ge0.391$ K, $g_2\le-0.327$ K).
- **Residuals.** The physical-coordinate heat-equation residual is at most $2.8\times10^{-7}$ K/s. The Stefan residual is at most $7.9\times10^{-9}$ W/m².
- **Ladder trend.** For B0L the $N=16$ flux difference is $1.1\times10^{-10}$ W/m². `rtol` $10^{-10}\to10^{-11}$ gives $9.4\times10^{-11}\to1.4\times10^{-11}$. So the 3.1 s uncertainty is about as small as the 1.1 s M15 estimate, and it was measured, not assumed.
- **CL corner layer.** CL's flux difference before 0.01 s is $9.6\times10^{-10}$ W/m², the incompatible-corner layer. It is reported separately as preregistered.
- **Margins.** Every $U$ is at least $10^6$ below its limit.
- **Benchmarks.** The Neumann and receding-wave benchmarks are recovered.
- **Static identity (C1).** It holds to a relative residual of $2.3\times10^{-13}$ over 288 cases, with linear profiles exact.
- **Solver warning.** The loosest temporal rung ($N=40$, `rtol` $10^{-10}$, B0L) emitted SciPy overflow warnings in its finite-difference Jacobian heuristic, with 931 Jacobian re-evaluations. The solve completed with status 0 and its differences follow the ladder trend. This is a solver-heuristic observation, not a reference defect.

**Invariance found during screening** (derivation §2). At fixed diffusivities, Stefan numbers and flux data, conductivity is not an independent parameter except through the temperature-specified liquid forcing $k_1A$. A $(k_2,C_2)\times2$ case reproduces B0 within $3\times10^{-12}$ m, which is the solver-tolerance level (now a test). KC4 therefore changes $(k_1,C_1)$.

## 2. Long-duration verification (B0L, nine grids)

Stages D and E passed on all nine grids: $N=32,33,35,64,66,70,128$ (principal) plus 132 and 140 (priority 5). In every case:

- the computed flux jump reversed exactly six times, alternating correctly
- there was no spurious reversal and no zero contact
- the coupled phase-mass signs were $[+,-,+,-,+,-,+]$

| N | D max $|\Delta t|$ (µs) | E turn errors 1–6 (µs) | E max mass / half-height / logit error (mm) | E max near-turn net error (W/m²) | E max energy residual (J/m²) | E latent error (J/m²) | Strict traversals fwd / back | Merged switches |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 32 | 125.9 | +42.9, +116.1, +64.9, +97.1, +70.7, +93.7 | 0.0650 / 0.277 / 0.189 | 7.0e-04 | 5e-14 | 2.6e-04 | 7 / 6 | 13 / 13 |
| 33 | 106.7 | +30.2, +106.2, +55.9, +87.2, +62.1, +82.3 | 0.0607 / 0.284 / 0.182 | 6.4e-04 | 1e-13 | 2.4e-04 | 8 / 7 | 13 / 14 |
| 35 | 95.3 | +31.0, +94.5, +51.4, +77.8, +56.6, +73.6 | 0.0539 / 0.271 / 0.172 | 5.7e-04 | 7e-14 | 2.2e-04 | 10 / 8 | 13 / 14 |
| 64 | 29.6 | +10.7, +29.5, +14.4, +23.2, +16.1, +22.0 | 0.0162 / 0.189 / 0.139 | 1.8e-04 | 1e-13 | 6.5e-05 | 14 / 12 | 27 / 27 |
| 66 | 27.9 | +10.3, +27.8, +13.9, +21.8, +15.4, +20.8 | 0.0153 / 0.184 / 0.136 | 1.7e-04 | 2e-13 | 6.1e-05 | 15 / 13 | 27 / 27 |
| 70 | 24.8 | +6.3, +24.8, +12.9, +19.5, +14.2, +18.6 | 0.0136 / 0.175 / 0.131 | 1.5e-04 | 1e-13 | 5.4e-05 | 17 / 14 | 29 / 29 |
| 128 | 7.8 | +2.7, +7.7, +3.5, +6.0, +4.0, +5.8 | 0.0041 / 0.111 / 0.086 | 6.2e-05 | 2e-12 | 1.6e-05 | 29 / 24 | 58 / 58 |
| 132 | 7.4 | +2.1, +7.3, +3.5, +5.7, +3.9, +5.5 | 0.0038 / 0.108 / 0.084 | 3.0e-04 | 2e-12 | 1.5e-05 | 30 / 25 | 60 / 60 |
| 140 | 6.8 | +2.2, +6.7, +2.8, +5.1, +3.3, +5.2 | 0.0034 / 0.103 / 0.080 | 2.0e-04 | 2e-12 | 1.4e-05 | 33 / 27 | 64 / 64 |

Against their frozen tolerances, every gated quantity had a margin of at least about 200×. The largest values were:

| Quantity | Largest value | Tolerance |
|---|---:|---:|
| Reversal error | 126 µs | 25 ms |
| Accumulated heat error | $5.2\times10^{-4}$ J/m² | 0.03 |
| Profile error at any turn or terminal | 0.11% | 3% |
| Phase-mass front error | 0.065 mm | 3.9 mm |
| Latent error | $2.6\times10^{-4}$ J/m² | 0.0156 |

The near-turn net error was at most $7.0\times10^{-4}$ W/m², against a tolerance of 0.15.

**Conservation and bounds.**

- Maximum global and phase residuals over the whole run were at most $2\times10^{-12}$ J/m², with local residuals at most $10^{-17}$.
- Coupled phase-mass closure was at most $6\times10^{-13}$ m.
- $\phi\in[7.7\times10^{-21},\,1+1.4\times10^{-14}]$, with a single crossing at every step.
- $T_1\le1.6866$ K against an envelope of 1.6993 K, and $T_2\ge-0.4892$ K against −0.4929 K. There was no clipping.

## 3. Material-property sensitivity (KC4, AD; $N=32,33,64$)

All of KC4 and AD passed in D and E. In each case both reversals emerged, with no extras.

| Case | E turn errors at N = 32 / 33 / 64 (µs) | E max mass error at 32 → 64 (mm) | D peak net flux at 32 / 64 | Max heat error (J/m²) |
|---|---|---:|---:|---:|
| KC4 ($k_2/k_1=4$) | (+9.3, +116.9) / (+12.9, +107.1) / (+3.5, +29.1) | 0.0376 → 0.0095 | 0.0234 / 0.0117 | 3.7e-04 |
| AD ($\alpha_2/\alpha_1=8/3$) | (+47.9, +125.9) / (+33.9, +118.3) / (+11.8, +36.1) | 0.0594 → 0.0148 | 0.0195 / 0.0098 | 4.3e-04 |

The peak flux errors follow the initial-curvature law $ku''V/3$ of each configuration. For KC4 the liquid term is $k_1u_1''=$ constant, because $k_1b_1$ is unchanged.

For KC4 at $N=32$, the reference trajectory does not strictly traverse a face backwards, so the conditional traversal criterion did not apply. The numerical run recorded 2 forward and 0 backward traversals.

## 4. Stefan-number sensitivity (SL, SH)

| Case | $\mathrm{St}_1,\mathrm{St}_2$ | E turn errors at N = 32 / 33 / 64 (µs) | E max mass error at 32 → 64 (mm) | D peak net flux at 32 / 64 |
|---|---|---|---:|---:|
| SL ($H=8$) | 0.398, 0.179 | (+88.6, +140.5) / (+96.1, +139.1) / (+22.0, +37.8) | 0.0444 → 0.0111 | 0.0117 / 0.0059 |
| SH ($H=2$) | 1.875, 0.609 | (−44.7, +51.6) / (−34.7, +48.0) / (−8.9, +12.9) | 0.0859 → 0.0203 | 0.0469 / 0.0234 |

- The initial flux error scales with $v_0$: SL ($v_0=0.125$) halves it and SH ($v_0=0.5$) doubles it. This is as predicted, because $u''\propto s'$.
- In SL the excursion is about one coarse cell (0.03 m). The front makes a single traversal each way at $N=32$, which still satisfies the criterion.
- SH is the only case with an early first turn under coupling.

All errors fell by about 4× from 32 to 64.

## 5. Initial-flux error attribution (Stage C)

**Mechanism** (derivation §3). The production interface flux $q_G=2k\bar u/V$ treats the interface control-volume mean as the value of a linear profile at the centroid. For exact averages the error is exactly $k u''V/3+ku'''V^2/12+\dots$:

- The identity holds to $2.3\times10^{-13}$ relative error (C1).
- On every exact-average Stage C run, $e(0)$ equals $k_ju_j''V_j/3$ within $10^{-9}$ W/m², which passes the gate. The $N=32$ net value $0.75\Delta x$ is $V=\Delta x$. At $N=33$ and $35$, $V=\Delta x/2$ halves the coefficient.

The cause is therefore the reconstruction formula, scaled by alignment and thin-cell grouping through $V/\Delta x\in[\tfrac12,\tfrac32)$. Exact cell-average initialization exposes it at its full size. The front itself forces the curvature, through $u''=\pm s'q/(k\alpha)$.

| Candidate mechanism | Finding |
|---|---|
| Reconstruction formula | **Primary.** First order, exactly $ku''V/3$; exact for linear profiles. |
| Interface alignment and thin-cell grouping | Set $V$. The fitted $e(0)$ order of 0.68 is alignment-confounded. Normalised by $V/\Delta x$ it is exactly first order. |
| Initialization | Exact averages realise the full error. Centroid point values (CQP) lower $e(0)$ by 25%, for example $8.79\times10^{-3}$ against $1.17\times10^{-2}$ at $N=64$. They add an initial liquid energy offset of $-1.5\times10^{-5}$ J/m² at $N=64$, which scales as $\Delta x^2$, and reduce the accumulated heat error by about 20%. |
| Cut-cell averaging | Part of the same formula: the true average of a curved profile meeting the linear-profile assumption. |
| Linear initial profile (CL) | $e(0)=1.4\times10^{-13}$, but a comparable error appears within one step. The moving front immediately forces $u''\ne0$, as the incompatible-corner layer. CL accumulates about 25% less heat error than CQ. |

**Decomposition** (C3, CQ at $N=64$; values in W/m²):

| Time (s) | Total liquid error | Reconstruction of exact averages | Prediction |
|---:|---:|---:|---:|
| 0 | 7.81e-3 | 7.81e-3 | 7.81e-3 |
| 1.4e-4 | 4.67e-3 | 7.83e-3 | 7.83e-3 |
| 1.5e-3 | 1.35e-3 | 7.99e-3 | 7.99e-3 |
| 0.0151 | 5.0e-4 | 9.66e-3 | 9.66e-3 |
| 0.157 | 1.5e-4 | 9.02e-3 | 9.20e-3 |

The evolved numerical state is not the exact average. Within a few interface-cell diffusion times it relaxes to a much more accurate flux, while the same reconstruction applied to exact averages stays first order. The initial error is therefore an initialization-mismatch transient of the evolved state.

**Measured separately on CQ** (prescribed, $N=32\to64\to128$):

| Quantity | Values | Order |
|---|---|---:|
| Initial instantaneous net error | 0.0234 → 0.0117 → 0.0059 | 1 |
| Early-window maximum | equals the initial value | 1 |
| Maximum after the early window | 9.0e-3 → 4.4e-3 → 2.1e-3 | 0.97 |
| Early-window integrated net error | 8.1e-5 → 9.9e-6 → 1.2e-6 | 3.0 |
| Accumulated net heat | 2.0e-4 → 5.2e-5 → 1.2e-5 | 2.0 |
| Implied early position shift, $\int_{\text{early}}e/H$ | 2.0e-5 → 2.5e-6 → 3.1e-7 m | 3 |

In the coupled CQ runs, the accumulated heat error is about half the prescribed value. The coupled phase-mass error at 0.25 s is $2.9\times10^{-5}$, $7.0\times10^{-6}$ and $1.65\times10^{-6}$ m, which is order 2. The early-window share of the accumulated heat error falls from 41% to 10% (CQ), and from 16% to 4% (B0L over 3.1 s).

**Preregistered classification.** The rule gives "persistent first-order": the post-window maximum is not at most $\tfrac12|e(0)|$, and its order of 0.97 is below 1.5.

**Interpretation.** The post-hoc switch analysis (`m16_spikes.py`, 3.75 CPU s, CQ at $N=64$ and 128) shows the following:

- The largest post-window error occurs *on a grouping-switch step* on both grids.
- At the switch, the redistributed interface control volume again carries an exact-average-like mean, so the first-order error reappears.
- It then decays with e-fold times of $0.06$–$0.85$ interface-cell diffusion times. That is tens of steps, so errors outside a five-step window are still about first order (0.0031 → 0.0016 W/m²).

So the first-order peaks persist as repeated short transients at regrouping, not as a lasting offset. Integrated, they are second order, and so are the heat, front and reversal errors. The initial transient's integrated contribution is third order and does not contribute materially to the accumulated error over long horizons.

**Possible improvement (proposed only; not adopted or tested).** Replace $q_G=2k\bar u/V$ with the one-sided quadratic through $u(0)=0$, the interface control-volume mean and the upstream cell mean. This is second order for smooth profiles. Its positivity limit, conservation of the redistributed energy, and the grouping-switch behaviour would need a separate derivation and verification milestone.

## 6. Cycle-by-cycle error accumulation (B0L coupled)

Cycles are the forcing periods [0,1), [1,2) and [2,3) s.

| N | Max phase-mass error per cycle (µm) | Endpoint error per cycle (µm) | Max half-height error (µm) | Signed / absolute net-heat increment per cycle (J/m²) | Shape deviation at cycle ends |
|---:|---|---|---|---|---|
| 32 | 65.0, 43.7, 38.9 | −4.9, −16, −18 | 253, 267, 277 | (−1.9e-5, −4.4e-5, −9.5e-6) / (4.3e-4, 3.1e-4, 3.1e-4) | 4.2e-3, 5.0e-3, 5.2e-3 |
| 64 | 16.2, 10.7, 9.4 | −0.87, −3.6, −4.3 | 154, 186, 189 | (−3.5e-6, −1.1e-5, −2.7e-6) / (1.1e-4, 7.8e-5, 7.7e-5) | 5.1e-3, 5.5e-3, 5.5e-3 |
| 128 | 4.06, 2.71, 2.38 | −0.24, −0.91, −1.1 | 102, 110, 111 | (−9.5e-7, −2.7e-6, −6.3e-7) / (2.7e-5, 2.0e-5, 2.0e-5) | 5.8e-3, 5.6e-3, 5.7e-3 |

The alignment-variant grids behave in the same way. On all nine grids:

- The **maximum phase-mass error decreases** from cycle 1 to cycle 3. It is classified as bounded, and no superlinear flag was raised. The cycle-1 maximum includes the initial transient.
- The **endpoint error drifts slowly and sub-linearly** (−4.9 → −16 → −18 µm at $N=32$). It stays more than 3× below the per-cycle maximum.
- The **absolute heat error** per cycle is constant after cycle 1 ($3.1\times10^{-4}$ J/m² at $N=32$), so the absolute accumulated error grows linearly. The **signed** increments are all negative and 7–30× smaller. Advancing and retreating phases therefore cancel substantially in the signed sum. That cancellation is not counted as per-cycle accuracy: the absolute increments are reported, and they converge at second order.
- **Energy residual** per cycle: $\le2\times10^{-12}$ J/m², with a slight increase over the cycles from round-off accumulation. **Phase-mass closure**: $\le6\times10^{-13}$ m.
- **Reversal-time errors** per event show no growth over the six events. At $N=128$ they are 2.7, 7.7, 3.5, 6.0, 4.0 and 5.8 µs. Odd turns (front maxima) are more accurate than even turns (front minima).
- **Interface-profile deformation** relative to an equilibrium logistic profile of equal mass is $\le5.8\times10^{-3}$ in $\phi$. It is steady over cycles and does not depend on $\Delta x$, which is expected since $\varepsilon=1.5\Delta x$. The half-height estimator carries this offset, which explains its slow convergence.

Against the independent reference, the numerical front shows no physical-versus-numerical drift beyond these bounded, refining errors.

## 7. Cut-cell grouping behaviour

For B0L there were 13, 27 and 58 merged switches per phase at $N=32$, 64 and 128, all logged with time, cell fraction, velocity, errors before and after, and the predicted jump.

- The **largest flux-error jump** at a switch is $7.7\times10^{-3}$, $3.9\times10^{-3}$ and $1.9\times10^{-3}$ W/m², which is first order.
- **Measured jump against the exact-average prediction** $|v|q\Delta x/(3\alpha)$: median 0.37–0.92, maximum 1.10–1.26. The jumps are therefore explained by the derived reconstruction error at the instantaneous speed. Near turns, where $v\to0$, the jumps vanish (minimum ratio $10^{-8}$ to $10^{-5}$ of the prediction).
- **Switches near turns** occurred only at $N=132$ (2) and 140 (4), near mid-cell, as in M15. They raised the windowed net error to $3.0\times10^{-4}$ W/m², but the turn times were not degraded.
- **No cumulative effect** was found:
  - per-cycle front errors decrease
  - signed heat does not ratchet
  - there is no spurious motion, no spurious reversal and no undershoot
- **Free coupled turns close to faces** occurred without forcing: 0.002 cells ($N=33$, turn 3), 0.004 ($N=66$), 0.006 ($N=64$, turn 5) and 0.009 ($N=132$). Their timing errors (for example +55.9 µs at $N=33$) are not outliers.

No hysteresis or tolerance was introduced.

## 8. Refinement evidence

These are least-squares slopes over the actual $\Delta x$ of the nine B0L grids. They are observed on this benchmark, not demonstrated general orders.

| Quantity | D | E |
|---|---:|---:|
| Initial instantaneous net flux | 0.68 (alignment-confounded; first order after $V/\Delta x$ normalisation) | 0.68 |
| Post-window maximum net flux | 0.99 | 0.96 |
| Accumulated net heat | 2.01 | 2.00 |
| Reversal time (maximum over 6) | 1.94 | 1.93 |
| Terminal profile | 2.01 | 1.99 |
| Phase-mass front | – | 2.00 |
| Half-height front (diagnostic) | – | 0.68 |
| Logit front (diagnostic) | – | 0.56 |

Within each level, the coupled turn-time error spread across alignments fell from at most 21.7 µs to 4.7 µs to 1.1 µs. The secondary configurations show about 4× reductions from 32 to 64 in turn time, heat and phase-mass error.

## 9. Computational cost

The ceiling was 900 CPU s. The ledger in the evidence file has 19 entries.

| Item | CPU s |
|---|---:|
| Baseline suite | 75.98 |
| Reference screens and conductivity screen | 5.45 |
| Development checks, $N=12$ smoke runs and warning probes | 35.56 |
| Stage A: failed attempt and rerun | 33.63 + 33.48 |
| Stage C | 39.42 |
| Stage D: failed attempt and run | 1.19 + 95.77 |
| Stage E | 198.45 |
| Stage F (priority 5, all four cases executed) | 235.78 |
| Post-processing, spike diagnostic, test development | 18.84 |
| Final suite | 80.37 |
| **Total** | **853.92** |

No case was unexecuted.

## 10. Regression results

The final suite gave **126 passed and 3 strict expected failures**: the 120 baseline tests plus 6 new ones in [tests/test_m16_robustness.py](../../tests/test_m16_robustness.py). The xfail identities are unchanged.

The suite covers:

- one-sided M4 and M6 kernel reproducibility
- the M10 isolated operator
- the M11–M15 benchmarks, including the M15 forward reference and coupled golden values
- the prescribed-growth golden values

All passed, and no existing test was modified. `src/` and the production defaults are unchanged.

The new tests cover:

- the B0L six-reversal reference (golden turns)
- conductivity invariance
- the static truncation identity
- the $t=0$ error law on two alignments
- SH coupled golden reproducibility

## 11. Answer on closing the matched-density planar campaign

Across M10–M16 the evidence now covers:

- the analytical Neumann (advancing) and receding (solidification) benchmarks
- inverse-constructed and independently solved forward references
- one to six genuine reversals
- five material and Stefan-number regimes, with $\mathrm{St}_1$ from 0.40 to 1.88, $k_2/k_1$ up to 4 and $\alpha_2/\alpha_1$ up to 2.67
- up to 3.1 s and three forcing cycles
- three resolution levels with three alignments each

Throughout, conservation is at round-off, there are no spurious reversals, and the accumulated quantities refine at about second order. The one systematic first-order effect, the interface-flux reconstruction, is now derived, measured and shown to be integrally second order with bounded per-cycle effect.

**Assessment: sufficient to close planar matched-density verification of the coupled thermal operator for the tested envelope.** The limitations below should be carried forward as known properties, not open defects.

## 12. Remaining scientific limitations

- **First-order peak flux errors.** These occur at $t=0$ and at every grouping switch, with size $|v|q\Delta x/(3\alpha)$. They are short-lived and integrally second order, but they bound any pointwise-flux accuracy claim.
- **Exact face contact under coupling.** Not tested. Free turns came within 0.002 cells.
- **Lagged walls.** Wall values are evaluated at the start of each step (first order in time) and were not isolated.
- **Slow-converging estimators.** The half-height and logit front estimators converge at about 0.6–0.7, because of a resolution-independent profile deformation of about $6\times10^{-3}$ in $\phi$. The phase-mass front is the second-order quantity.
- **Limited forcing.** One wall-forcing family (period 1 s, liquid-side amplitude). The largest excursion was 0.14 m, and there were at most three cycles.
- **Out of scope.** Unequal densities, curvature and 3D remain untested, by design.
- **Solver warning.** One SciPy Jacobian-heuristic warning occurred on the loosest reference rung.

## Recommendation for M17

**GO**, subject to approval. Options, in priority order:

1. **Close the planar campaign** with a consolidated verification summary across M10–M16. This needs no new numerics.
2. **Optionally**, a separately preregistered milestone to derive and verify the proposed second-order interface-flux reconstruction against the M15 and M16 references, without changing production defaults until it is verified.

Curved interfaces, unequal densities and 3D boiling need separate authorization.
