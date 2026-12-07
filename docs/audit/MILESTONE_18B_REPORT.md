# M18b independent forward cylindrical reference and wall-driven reversal verification

**GO for M18c, subject to approval.** The reference gate, the geometric-conservation gate and all 12 prescribed-motion cases passed, refinement was monotone, and nothing was left unexecuted. The verified claim covers the **isolated** cylindrical operator with **prescribed** motion taken from an independently solved forward problem. It is **not** a coupled free-boundary production simulation.

## Provenance

M18b started from `53a5a85` on `research/heat-flux-closure` with a clean tree.

- The baseline suite gave 132 passed, 3 strict expected failures and 1 warning (the known M18a `IntegrationWarning`), in 80.20 CPU s.
- The M17 planar closure documents and M1–M18a evidence are intact.
- `src/` was unchanged throughout M18b (only the M18a file `src/radial_stefan.py` differs from M17).

| Commit | Content |
|---|---|
| `a5bea54` | Reference code and its qualification criteria |
| `1e33df4` | Stage A evidence and the frozen comparison protocol, **before** any production comparison |
| next commit | Stage C evidence |

Supporting documents: [Derivation](MILESTONE_18B_DERIVATION.md) · [Protocol](MILESTONE_18B_PROTOCOL.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_18b.json) · [M18c proposal](MILESTONE_18C_RADIAL_PHASEFIELD_PROPOSAL.md)

## 1. Independent reference qualification

`scripts/heatflux_audit/radial_forward_reference.py` is a front-fixed cylindrical solver:

- **Equations.** The $\xi$ and $\eta$ maps carry the radial terms $\alpha\theta_\xi/(rW)$ and the coordinate-motion terms. The front evolves by $Hs\dot s=F_0-F_1$.
- **Method.** Chebyshev collocation with Radau IIA.
- **Energy.** Exact $r$-weighted polynomial integrals give the energies and cell inventories.
- **Quantities.** It distinguishes the flux density $q$ from the heat flow per radian $F=rq$; the total per unit length is $2\pi F$.
- **Independence.** It shares only the collocation helper with M15 and imports nothing from `src/` (a test enforces this).

**Ladders.** For W1 the flow differences were $N=24$: 6.9e-12, $N=32$: 1.4e-12, and `rtol` $10^{-10}$/$10^{-11}$: 3.8e-11/6.1e-12. The resulting uncertainties:

| Quantity | W1 | W2 | Limit |
|---|---:|---:|---:|
| Position (m) | 6.0e-13 | 7.6e-13 | 1e-7 |
| Flow (W/(m·rad)) | 6.1e-12 | 2.7e-12 | 1e-6 |
| Turn time (s) | 1.8e-12 | 9.2e-13 | 1e-5 |
| Inventory | 4.4e-15 | 3.9e-15 | 1e-8 |

**Other checks.**

- **Steady $\ln r$ front:** drift 2.9e-15 m, flows exact to 5.0e-13.
- **Planar limit with the geometric correction:** run on the M15 B0 data on $[R,R+1]$, the front difference from the planar reference is 6.95e-5 m at $R=10^3$ and 6.95e-6 m at $R=10^4$. The ratio is **9.995**, consistent with the $O(1/R)$ term $\alpha\theta_r/r$.

## 2. Analytical radial benchmark recovery

The M18a line-source problems were solved as identical physical problems: the same annulus, the positive-age exact initial data, and exact traces.

| Case | Position (m) | Interface flows | Cell inventories | Profile | Sensible | Energy residual | Displacement sign |
|---|---:|---:|---:|---:|---:|---:|---|
| RA (melting, high κ) | 2.2e-14 | 1.7e-13 | 4.7e-16 | 1.1e-13 | 6.0e-15 | 4.0e-13 | + (correct) |
| RB (melting, low κ) | 3.3e-14 | 5.3e-13 | 6.0e-16 | 1.2e-13 | 3.6e-15 | 1.2e-12 | + |
| RS (solidification) | 3.3e-14 | 3.6e-13 | 4.5e-16 | 1.1e-13 | 4.6e-15 | 5.1e-13 | + (outward, with H < 0) |

All values are at $N=40$, `rtol` $10^{-12}$. All passed.

## 3. Wall-driven reference behaviour

Configurations were selected by a documented reference-only screen (derivation §5). The first family, with purely quadratic starts, was **inadmissible**: its walls fell below saturation and its flows turned negative. It was replaced by log-plus-quadratic profiles, and W2's amplitude was lowered for admissibility.

| Case | Turns (s) | Turn radii (m) | Slopes | Min $\lvert J\rvert$ outside windows | Front range (m) | Min flows | Walls (K) | Residuals |
|---|---|---|---|---:|---|---|---|---|
| W1 [0.2, 1.2], $s_0=0.6$, A = 0.6 | 0.37737 (+→−), 0.75952 (−→+) | 0.65744, 0.63163 | −2.42, +2.21 | 0.055 | 0.600–0.669 | 0.794, 0.985 | 0.886 to 2.109; −0.408 to −0.289 | PDE 2.0e-7, Stefan 1.5e-9, energy 1.5e-12 |
| W2 [0.1, 1.1], $s_0=0.3$, A = 0.4 | 0.27630, 0.65896 | 0.33678, 0.30549 | −1.33, +1.43 | 0.033 | 0.300–0.362 | 0.177, 0.340 | 0.201 to 1.036; −0.339 to −0.201 | PDE 1.5e-7, Stefan 1.7e-9, energy 5.2e-13 |

Both are genuine sign changes, and the sampled sign-change counts equal the event counts. Both phases stay present, the front stays at least 0.1 m from the walls, and the phase signs hold.

## 4. Prescribed-motion thermal verification (Stage C)

The pilot projected 129.0 CPU s and the campaign used 86.48. Flow errors are maxima over the run. Individual flows are relative to their reference values; the net error is absolute, with tolerance $0.05F_{\max}$.

| Case | N | $\kappa\Delta r$ | Peak inner / outer flow error | Peak net (tolerance) | Near-turn net | Reversal errors (µs) | Max heat error | Terminal profile | Energy | Strict crossings fwd / back | Switches (near turn) |
|---|---:|---|---|---|---:|---|---:|---:|---:|---:|---:|
| W1 | 32 | 0.047–0.052 | 0.409 / 0.481 % | 1.3e-2 (9.0e-2) | 3.4e-4 | +136.6, +121.9 | 2.4e-4 | 0.032 % | 6e-15 | 4 / 1 | 4 (0) |
| W1 | 33 | 0.045–0.051 | 0.591 / 0.400 % | 1.4e-2 | 3.3e-4 | +136.1, +121.8 | 2.3e-4 | 0.030 % | 1e-14 | 3 / 1 | 4 (0) |
| W1 | 35 | 0.043–0.048 | 0.467 / 0.364 % | 1.3e-2 | 2.9e-4 | +120.6, +106.3 | 2.0e-4 | 0.027 % | 9e-15 | 3 / 1 | 4 (0) |
| W1 | 64 | 0.023–0.026 | 0.200 / 0.278 % | 6.1e-3 | 8.8e-5 | +36.2, +30.5 | 6.1e-5 | 0.0080 % | 2e-14 | 7 / 2 | 6 (0) |
| W1 | 66 | 0.023–0.025 | 0.348 / 0.205 % | 7.6e-3 | 2.4e-4 | +34.0, +36.8 | 5.7e-5 | 0.0075 % | 2e-14 | 6 / 2 | 9 (2) |
| W1 | 70 | 0.021–0.024 | 0.236 / 0.182 % | 6.4e-3 | 7.3e-5 | +30.0, +26.8 | 5.1e-5 | 0.0067 % | 2e-14 | 6 / 2 | 9 (0) |
| W1 | 128 | 0.012–0.013 | 0.155 / 0.101 % | 3.7e-3 | 2.1e-5 | +8.6, +8.1 | 1.5e-5 | 0.0020 % | 3e-14 | 12 / 3 | 17 (0) |
| W1 | 132 | 0.011–0.013 | 0.103 / 0.114 % | 3.2e-3 | 2.1e-5 | +8.5, +7.4 | 1.4e-5 | 0.0019 % | 3e-14 | 13 / 4 | 15 (0) |
| W1 | 140 | 0.011–0.012 | 0.118 / 0.091 % | 3.2e-3 | 1.8e-5 | +7.5, +7.0 | 1.3e-5 | 0.0017 % | 4e-14 | 13 / 4 | 18 (0) |
| W2 | 32 | 0.086–0.104 | 0.684 / 0.451 % | 7.6e-3 (4.5e-2) | 2.2e-4 | +154.3, +151.2 | 1.7e-4 | 0.058 % | 7e-15 | 3 / 1 | 4 (0) |
| W2 | 64 | 0.043–0.052 | 0.205 / 0.240 % | 3.3e-3 | 6.4e-5 | +44.5, +44.7 | 4.1e-5 | 0.014 % | 7e-15 | 6 / 2 | 8 (0) |
| W2 | 128 | 0.022–0.026 | 0.099 / 0.139 % | 1.5e-3 | 1.6e-5 | +11.1, +11.2 | 1.0e-5 | 0.0035 % | 2e-14 | 12 / 4 | 16 (0) |

**Across all 12 cases:**

- **Reversals.** Both reversals were reproduced in order, with no spurious event and no zero contact. The net sign agreed with the reference outside the turn windows.
- **Accuracy.**
  - Profile error at turns, mid-horizon and end at most 0.17 % (W2, N = 32).
  - Terminal sensible error at most 0.04 %.
  - Wall heats within tolerance.
- **Conservation and stability.**
  - Global, phase and local residuals at most 4e-14, 2.3e-14 and 3.5e-18 J/(m·rad).
  - Prescribed-motion impulse accounted for explicitly (at most 1.14e-4 in magnitude).
  - Phase energy signs held, with $\max|\theta|$ inside the envelope.
  - Positivity margin at least 0.200.
  - The front traversed faces both ways wherever the reference did.
- **Warnings.** No warnings occurred during Stage C.

## 5. Reversal-time accuracy

All reversal errors are small positive delays.

| Case | $N=32$ (µs) | $N=128$ (µs) | Fitted order |
|---|---:|---:|---:|
| W1 | 137 / 122 | 8.6 / 8.1 | 2.00 |
| W2 | 154 / 151 | 11.1 / 11.2 | 1.89 |

The alignment spread of the maximum reversal error for W1 fell from 16.0 to 6.8 to 1.1 µs across the three levels. The worst error, 154 µs, is 160× below the 25 ms tolerance.

## 6. Radial geometric energy conservation

The isolated operator was checked at $N=32$ on [0.2, 1.2] over 400 steps:

| Motion | Saturated field | Energy identity (exact annular latent) | Signs | Planar $Hs\Delta s$ gap avoided |
|---|---|---:|---|---:|
| Advancing | exactly 0 | 5.8e-16 | held | 3.1e-5 |
| Receding | exactly 0 | 5.0e-16 | held | 3.1e-5 |
| Reversal through zero speed | exactly 0 | 9.2e-16 | held | 1.5e-4 |
| Face crossings both ways | exactly 0 | 7.3e-16 | held | 2.8e-4 |
| Thin cut cells (front within $10^{-15}$ of a face, alternating) | exactly 0 | 7.8e-16 | held | ≈ 0 |

In the wall-driven runs, the cumulative planar-approximation gap is 3.9e-6 J/(m·rad) at $N=32$, falling to 2.5e-7 at $N=128$. The operator accounts for it exactly. The M18a thin-cell positivity fix is preserved, and no clipping or correction is used.

## 7. Refinement and alignment behaviour

Least-squares slopes over the actual Δr (W1 nine grids, W2 three). They are benchmark-specific.

| Quantity | W1 | W2 |
|---|---:|---:|
| Initial instantaneous flow error | 0.98 | 1.44 |
| Post-window ($t>10\Delta r^2/\alpha_{\min}$) relative flow error | 0.93 | 0.82 |
| Peak flow error | 1.00 | 1.15 |
| Accumulated heat | 2.00 | 2.01 |
| Reversal time | 2.00 | 1.89 |
| Terminal profile | 2.00 | 2.03 |
| Energy residual | −1.05 | −0.22 |

The energy residual grows mildly with step count; it is round-off accumulation at about $10^{-14}$. The W2 initial-error slope of 1.44 is alignment-confounded, because it depends on $V$, as in M16: N = 32 and N = 64 share the same outer initial error of 1.44e-3.

**The M18a pattern persists under wall-driven reversals:** pointwise flows are about first order, and accumulated heat, reversal time and profile are about second order.

## 8. Curvature sensitivity

| | W1 | W2 |
|---|---|---|
| Front radii (m) | 0.60–0.67 | 0.30–0.36 |
| $\kappa$ (1/m) | 1.5–1.7 | 2.8–3.3 |
| $\kappa\Delta r$ at N = 32 / 128 | 0.05 / 0.013 | 0.10 / 0.026 |
| Peak flow error, N = 32 → 128 | 0.48 → 0.16 % | 0.68 → 0.14 % |
| Reversal error, N = 32 → 128 | 137 → 8.6 µs | 154 → 11.2 µs |
| Max switch jump, N = 32 | 4.1e-3 | 2.3e-3 |
| Min positivity margin | 0.200 | 0.201 |

Doubling the curvature at fixed Δr changed the errors by up to about 1.4× at $N=32$, and much less at $N=128$. The differences shrink with $\kappa\Delta r$.

This is consistent with the M18a derivation: the log-distance reconstruction removes the leading curvature term, so the residual is dominated by the speed term $\dot sVF/(3\alpha)$. It does not separate physical from discrete curvature effects completely, because W1 and W2 also differ in forcing amplitude and initial flows. The physical curvature effect is carried in the reference, whose turn radii and times differ between W1 and W2.

## 9. Cut-cell grouping near reversals

There were 114 switches across all cases, each logged with time, radius, face distance, velocity, errors before and after, margin and the running energy residual.

- **Location.** Switches occur at the mid-cell merge threshold, with face distance about 0.4997–0.49999 cells.
- **Size.** The largest flow-error jump is 4.4e-3 (W1, N = 33), against a limit of $0.05\min|F|\approx0.04$.
- **Near reversals.** Only two switches fell within ±0.025 s of a turn (W1, N = 66, at 0.7387 and 0.7803 s). The interface speed there was ±0.018 m/s, and the jumps were 1.0e-4 and 1.5e-4, about 15× smaller than switches away from turns. That matches the jump's proportionality to $|\dot s|$ (M16, M18a).
- **Effect.** The windowed net error there rose to 2.4e-4, against 8.8e-5 at N = 64, but the reversal times were not degraded (+34.0/+36.8 µs).
- **No defects.** There were no spurious sign changes, the energy residual did not jump, and the margins stayed at least 0.20. No hysteresis was used.

## 10. Quadrature-warning investigation

The M18a evidence is unchanged. The M18a static identity was recomputed three ways:

| Method | Identity residual | Steady error | Warnings |
|---|---:|---:|---:|
| Original adaptive `quad` | 4.94e-12 | 1.55e-14 | 2158 `IntegrationWarning` (round-off) |
| 40-point Gauss–Legendre in $u=\ln(r/s)$ | 4.33e-12 | 1.38e-14 | 0 |
| Closed forms of $\int u^ne^{2u}du$ | 1.49e-10 | 4.3e-13 | 0 (cancellation for thin cells) |

Two independent quadratures give the same level, so the M18a identity residual is **not quadrature-limited**. Its floor of about 4e-12 comes from double-precision evaluation in the operator, which divides by a small $M_1$ in the log offsets. The warning reflected `quad` being asked for `epsabs=1e-16`, which it cannot certify. It was harmless for the result.

Higher-precision arithmetic was not available: `mpmath` is not installed, NumPy's `longdouble` is float64 on this platform, and no new package was installed. A new test asserts that the Gauss–Legendre route is warning-free and accurate to 1e-11.

The known M18a warning still appears once in the full suite. It is shown, not suppressed.

**Stage A warnings.** Stage A recorded two `RuntimeWarning: overflow encountered in multiply`. They come from SciPy's finite-difference Jacobian heuristic in the loose-tolerance reference rungs, as in M16. All solves completed with status 0, and nothing was suppressed.

## 11. Computational cost

| Item | CPU s |
|---|---:|
| Baseline suite | 80.20 |
| Line-source recovery development | 0.99 |
| Screening (3 attempts) | 16.42 |
| Quadrature development | 0.58 |
| Smoke and geometry development | 2.13 |
| Stage A | 13.87 |
| Stage C, including pilot | 86.89 |
| Switch inspection | 0.6 |
| New tests | 1.53 |
| Final suite | 80.12 |
| **Total** | **283.33** of 750 |

No case was unexecuted.

## 12. Regression results

The final suite gave **139 passed, 3 strict expected failures and 1 warning**: 132 plus 7 new tests in [tests/test_radial_forward_reference.py](../../tests/test_radial_forward_reference.py). The warning is the known M18a one.

The suite covers:

- all planar M1–M17 tests
- M18a steady exactness, error identity, planar limit and solidification golden values
- the thin-cell positivity behaviour of the remap, exercised by the geometric tests
- the three xfail identities, which are unchanged

The production defaults and `src/` are unchanged.

## 13. Remaining limitations

- **Prescribed motion only.** The operator's own jump never drives the front, and there is no phase field.
- **Narrow configuration set.** Two wall-driven configurations of one forcing family (period 1 s, inner-wall amplitude) and one material set ($k=(1,2)$, $C=(2,3)$, $H=4$). Only melting-type inner phases were wall-driven; solidification was tested analytically only (RS, M18a and §2).
- **Geometry and curvature range.** Cylindrical only, with $\kappa\Delta r\le0.104$. Curvature and forcing were varied together, not independently.
- **Short horizon.** 1.1 s with two reversals.
- **Pointwise flows.** First-order peaks remain, as in planar.
- **Out of scope.** Spheres, Cartesian curved cut cells, unequal densities and 3D.

## 14. Recommended M18c scope

**GO**, subject to approval, for radial phase-field work following the [M18c proposal](MILESTONE_18C_RADIAL_PHASEFIELD_PROPOSAL.md). Phase-only verification comes first, with coupling only after its gates. The key issues to settle are:

- area-weighted source normalisation
- the curvature offset between the mass front and the half-height front, which to leading order the proposal estimates as $s_V-c\approx\pi^2\kappa\varepsilon^2/6$
- possible discrete curvature-driven drift of the radial conservative Allen–Cahn

Stopped; awaiting approval.
