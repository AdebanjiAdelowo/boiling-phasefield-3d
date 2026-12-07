# M18c radial phase-field transport and coupling (with pre-work)

**NO-GO under the preregistered rule.** One mandatory accuracy criterion, near-turn net-flux asymptotic consistency, failed in both coupled configurations. Every other gate passed:

- the offset law
- the normalisation, drift and phase-only gates
- all exact checks of all 10 coupled cases
- five of the six coupled accuracy metrics in both configurations

The failure has two identified causes (§6). Neither is a conservation, stability or reversal defect, but the frozen rule is applied as written.

## Provenance

M18c started at `e84447f` on `research/heat-flux-closure` with a clean tree. The baseline is the archived M18b final suite: 139 passed, 3 strict xfail, 1 known warning. `src/` is unchanged.

| Commit | Content |
|---|---|
| `f1e91f9` | Pre-work |
| `fa1b583` | Protocol, frozen before any M18c stage |
| next | Stages S, D and P |
| next | Stage C |

The branch was pushed to `origin` as a backup at `e84447f`, before any M18c work. No PR was opened and nothing was merged. The two tracked PDFs were already on `origin/main` and byte-identical, and the Roccon paper is not tracked.

Supporting documents: [Protocol](MILESTONE_18C_PROTOCOL.md) · [Proposal](MILESTONE_18C_RADIAL_PHASEFIELD_PROPOSAL.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_18c.json) · [Pre-work evidence](../../scripts/heatflux_audit/results/milestone_18c_pre.json) · [run_2d blocker note](RADIAL_WORK_AND_RUN2D_BLOCKER.md)

## 1. Pre-work: curvature isolation (W3) and fitted orders

W3 uses W1's geometry (annulus [0.2, 1.2] m, $s_0=0.6$) with W2's forcing ($A=0.4$ K). The reverse was ill-posed: W2's geometry with $A=0.6$ was inadmissible in the M18b screen, because its inner wall fell below saturation.

W3's reference qualified, with turns at 0.47667 s and 0.73438 s and uncertainty ≤ 6e-12. It has a weak retreat of about 5 mm. All 15 prescribed runs (W1, W2 and W3 on $N=32,45,64,90,128$) passed every M18b criterion, with no warnings. The W1 and W2 rows at 32, 64 and 128 are the archived M18b rows; the other grids are new runs of the same code.

**Error ratios (forcing and curvature):**

| Quantity | W3/W1 (forcing only) | W2/W3 (curvature only) |
|---|---|---|
| Pointwise flux | **1.000** on all grids. The peak is at $t=0$ and W3 shares W1's initial state | 1.42 at N = 32, then 0.87–0.99 |
| Accumulated heat | 0.84 | 0.80 |
| Reversal timing | 1.07–1.15 | 0.99–1.37 |
| Profile | 0.96–0.97 | **1.79–1.86** on every grid |

**The W2 coarse-grid 1.42× in pointwise flux comes from alignment, not from curvature or forcing.** The initial inner-cell width is $V/\Delta r=1.4$ for W2 and 0.8 for W1 at N = 32. On the grids where both are 1.0 (N = 45 and 90), W2/W1 is 0.984 and 0.992. The profile error is the one quantity with a genuine geometric factor, about 1.8× and grid-independent.

**Fitted orders.** Least squares on log e against log h over $h\in[1/128,1/32]$, 5 grids. Values are order [95 % CI], with $R^2$.

| Quantity | W1 | W2 | W3 |
|---|---|---|---|
| Pointwise flux | 0.85 [0.68, 1.02], 0.988 | 1.12 [0.70, 1.53], 0.961 | 0.85 [0.68, 1.02], 0.988 |
| Accumulated heat | 2.00 [1.99, 2.01], 1.000 | 2.01 [2.00, 2.02], 1.000 | 2.00 [2.00, 2.01], 1.000 |
| Reversal timing | 1.99 [1.90, 2.07], 0.999 | 1.88 [1.58, 2.17], 0.993 | 2.01 [1.98, 2.03], 1.000 |
| Profile | 2.00 [2.00, 2.00], 1.000 | 2.03 [1.99, 2.07], 1.000 | 2.00 [1.99, 2.02], 1.000 |

The wide pointwise-flux intervals reflect alignment scatter: $V/\Delta r$ varies with $N$.

## 2. Conventions and the offset law (stage S)

The profile is $\phi=\tfrac12[1+\tanh(d/2\varepsilon)]$ with $d=c-r$ (so $\phi=1$ inside) and $\varepsilon=1.5\Delta r$. For the untruncated logistic, $s_V^2=c^2+\pi^2\varepsilon^2/3$, so
$$
s_V-c=\tfrac{\pi^2}6\kappa\varepsilon^2\big[1-\tfrac{\pi^2}{12}(\kappa\varepsilon)^2+\dots\big].
$$

| $\kappa\varepsilon$ | Relative residual from the leading term | Predicted $-(\pi^2/12)(\kappa\varepsilon)^2$ | Quadrature against closed form | Axis-truncation bound |
|---:|---:|---:|---:|---:|
| 0.005 | −2.056e-5 | −2.056e-5 | 4.5e-12 | 1.0e-9 |
| 0.01 | −8.223e-5 | −8.225e-5 | 0 | 1.0e-9 |
| 0.02 | −3.288e-4 | −3.290e-4 | 0 | 1.0e-9 |
| 0.05 | −2.048e-3 | −2.056e-3 | 1.3e-9 | 2.4e-9 |
| 0.1 | −8.119e-3 | −8.225e-3 | 2.72e-5 | 3.04e-5 |

The residual slope against $\kappa\varepsilon$ is **1.996** (gate $2\pm0.1$), and its ratio to the prediction is 0.987–1.000 (gate [0.9, 1.1]). Truncating at the axis removes $\varepsilon^2e^{-c/\varepsilon}$ of mass, which gives the bound in the last column.

The offset law is verified to leading order, and the residual scales as $(\kappa\varepsilon)^2$. Finite-annulus offsets for all production grids, including the inner tail, are in the evidence file. For example, W2 at N = 32 has a true offset of 0.006057 m against a leading value of 0.006024 m.

## 3. Source normalisation (stage S)

Both tests ran on W1 at N = 32 for 2000 steps.

| Test | Area-weighted | Planar | Round-off bound |
|---|---:|---:|---:|
| Phase-only mass error | 1.0e-16 | 2.1e-4 (**0.96 % of injected**) | 4.5e-12 |
| Coupled energy residual (no impulse term) | 7.5e-16 | **1.09e-3** | 1.2e-10 |
| Coupled motion impulse | −6e-17 | −1.09e-3 | — |

The planar rule $S=\dot s\,w/(\Delta r\sum w)$ delivers $\dot s\,\bar r_w$ instead of $s\dot s$, where $\bar r_w$ is the kernel's area-weighted mean radius. It mis-injects phase mass, and in coupling the energy budget then fails by exactly the resulting motion impulse. **The area-weighted rule conserves mass and energy to round-off.**

## 4. Curvature drift without a source (stage D)

Mass is conserved to ≤ 1.5e-14. Bounds and a single crossing held in all 12 runs.

| Geometry | N | ε/h | κε | κh | Half-height drift (m) | Late rate (m/s) | Final $c_{1/2}-s_V$ | Continuum $-(s_V-c)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W1 | 32 | 1.5 | 0.078 | 0.052 | +2.38e-4 | +1.6e-4 | −5.876e-3 | −5.994e-3 |
| W1 | 64 | 1.5 | 0.039 | 0.026 | +7.53e-5 | +3.0e-5 | −1.466e-3 | −1.504e-3 |
| W1 | 128 | 1.5 | 0.020 | 0.013 | +1.88e-5 | +2.1e-6 | −3.854e-4 | −3.764e-4 |
| W1 | 32 | 3.0 | 0.156 | 0.052 | +1.63e-4 | +1.5e-4 | −2.462e-2 | −2.363e-2 |
| W1 | 128 | 3.0 | 0.039 | 0.013 | +1.81e-5 | +7.2e-6 | −1.499e-3 | −1.504e-3 |
| W2 | 32 | 1.5 | 0.156 | 0.104 | +5.01e-4 | +3.5e-4 | −1.224e-2 | −1.182e-2 |
| W2 | 128 | 1.5 | 0.039 | 0.026 | +4.02e-5 | +4.5e-6 | −7.304e-4 | −7.521e-4 |
| W2 | 32 | 3.0 | 0.313 | 0.104 | +4.58e-4 | +3.7e-4 | −5.276e-2 | −4.484e-2 |

All 12 runs are in the evidence file.

- **Direction.** The discrete radial update drifts the shape fronts **outward** relative to the exactly conserved mass front.
- **Scaling.** The total drift is close to **0.18 κh²**, ranging over 0.146–0.197 κh² for both geometries, all grids and both widths. It is essentially independent of ε, so it is a discrete-curvature effect.
- **Behaviour in time.** It is a relaxation to a discrete equilibrium, not secular motion. The late-time rate falls from about 1e-4 to about 2e-6 m/s as the number of relaxation times grows from 5 to 21.
- **Final offset.** The relaxed half-height offset matches the continuum $\pi^2\kappa\varepsilon^2/6$ within 2–4 %, except at $\kappa\varepsilon=0.31$ (18 %).

## 5. Phase-only transport with the reference rate (stage P, the gate before coupling)

W1 and W2 ran on five grids each. All passed.

- **Mass.** Mass closure ≤ 2.3e-14, and $|s_V-s_{\text{left rule}}|$ ≤ 3.4e-14.
- **Bounds.** A single crossing everywhere; $\phi\in[0,1]$ within round-off.
- **Mass-front error** (the left-rule time quadrature):

| Case | $s_V$ error at N = 32 → 128 | Order [95 % CI] |
|---|---|---|
| W1 | 1.86e-5 → 1.16e-6 m | 2.0000 [1.9999, 2.0000] |
| W2 | 1.99e-5 → 1.25e-6 m | 2.0000 [1.9999, 2.0000] |

  Every grid is within $2e(h_{\min})(h/h_{\min})^2$ (ratio ≤ 0.50).
- **Diagnostic fronts.** The half-height error (6.1 → 0.41 mm for W1) is the curvature offset. With the $\pi^2\kappa\varepsilon^2/6$ correction it drops to 0.30 → 0.11 mm, an order of about 0.75: the remainder is the drift of §4.

## 6. Coupled results (stage C)

The pilot projected 189.5 CPU s and the run used 118.0. Errors are maxima over the run, and each side is scored separately.

| Case | N | κh | Peak inner / outer flow error | Near-turn net | Reversal errors (µs) | Max heat error | Profile | $s_V$ error (mm) | Half-height / logit (mm) | Energy | Impulse | Mass | Min margin | Switches (near turn) |
|---|---:|---|---|---:|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| W1 | 32 | 0.047–0.052 | 0.409 / 0.481 % | 3.2e-4 | +60.8, +142.8 | 1.95e-4 | 0.092 % | 0.0529 | 6.11 / 6.19 | 5e-15 | 7e-16 | 3e-16 | 0.202 | 4 (0) |
| W1 | 45 | 0.033–0.037 | 0.365 / 0.282 % | 1.8e-4 | +29.6, +76.6 | 9.95e-5 | 0.046 % | 0.0269 | 3.11 / 3.12 | 6e-15 | −1e-15 | 7e-16 | 0.201 | 7 (0) |
| W1 | 64 | 0.023–0.026 | 0.202 / 0.278 % | 8.1e-5 | +16.3, +35.7 | 4.93e-5 | 0.023 % | 0.0133 | 1.54 / 1.54 | 1e-14 | 3e-16 | 3e-16 | 0.201 | 6 (0) |
| W1 | 90 | 0.017–0.019 | 0.184 / 0.140 % | 4.1e-5 | +8.3, +18.3 | 2.48e-5 | 0.012 % | 0.0067 | 0.80 / 0.78 | 4e-14 | −3e-15 | 1e-15 | 0.201 | 10 (0) |
| W1 | 128 | 0.012–0.013 | 0.155 / 0.100 % | 2.1e-5 | +3.7, +9.1 | 1.23e-5 | 0.0057 % | 0.0033 | 0.41 / 0.39 | 8e-14 | −9e-14 | 2e-14 | 0.200 | 17 (0) |
| W2 | 32 | 0.086–0.104 | 0.684 / 0.435 % | 2.7e-4 | +72.0, +179.9 | 1.40e-4 | 0.205 % | 0.0723 | 12.7 / 12.7 | 2e-15 | 5e-17 | 8e-17 | 0.203 | 4 (0) |
| W2 | 45 | 0.061–0.074 | 0.359 / 0.286 % | 1.5e-4 | +40.6, +102.3 | 7.00e-5 | 0.103 % | 0.0362 | 6.24 / 6.32 | 3e-15 | −2e-16 | 1e-16 | 0.202 | 7 (0) |
| W2 | 64 | 0.043–0.052 | 0.205 / 0.240 % | 7.4e-5 | +22.9, +49.5 | 3.45e-5 | 0.050 % | 0.0179 | 3.06 / 3.10 | 9e-15 | 4e-16 | 4e-16 | 0.202 | 8 (0) |
| W2 | 90 | 0.031–0.037 | 0.182 / 0.141 % | **8.9e-5** | +11.7, +29.0 | 1.75e-5 | 0.025 % | 0.0091 | 1.56 / 1.56 | 9e-15 | −4e-17 | 3e-16 | 0.201 | 12 (**2**) |
| W2 | 128 | 0.022–0.026 | 0.100 / 0.139 % | 1.9e-5 | +5.7, +12.4 | 8.62e-6 | 0.012 % | 0.0045 | 0.78 / 0.77 | 5e-15 | 4e-16 | 5e-16 | 0.201 | 16 (0) |

**Exact checks: all 10 cases pass.**

- Both reversals in order, with no zero contacts.
- Net sign agreement outside the windows.
- Phase-mass motion signs $[+,-,+]$.
- Energy ≤ 8e-14 with **no impulse term**; the coupled impulse itself is ≤ 9e-14.
- Phase mass ≤ 2e-14.
- Positivity margin ≥ 0.200.
- A single crossing, and $\phi$ bounds.

No warnings occurred during Stage C.

**Accuracy tolerances.** The protocol rule is $e(h)\le Ke(h_{\min})(h/h_{\min})^p$ on every grid, with a fitted order $\ge p-0.3$.

| Metric | $p$, $K$ | W1 order [CI] | W1 max e/bound | W2 order [CI] | W2 max e/bound | Result |
|---|---|---|---:|---|---:|---|
| Pointwise flux (each side) | 1, 3 | 0.85 [0.68, 1.02] | 0.33 | 1.12 [0.70, 1.53] | 0.41 | pass |
| **Near-turn net flux** | **1, 3** | 2.02 [1.84, 2.19] | **1.29** | 1.70 [0.49, 2.92] | **1.21** | **FAIL** |
| Accumulated heat | 2, 2 | 2.00 [1.99, 2.01] | 0.50 | 2.01 [2.00, 2.02] | 0.51 | pass |
| Reversal timing | 2, 2 | 2.00 [1.92, 2.08] | 0.52 | 1.91 [1.67, 2.14] | 0.58 | pass |
| Profile | 2, 2 | 2.01 [1.99, 2.03] | 0.50 | 2.03 [2.00, 2.05] | 0.52 | pass |
| Mass front $s_V$ | 2, 2 | 2.00 [1.99, 2.01] | 0.50 | 2.00 [1.99, 2.02] | 0.50 | pass |

**Why the near-turn criterion failed.**

1. **The tolerance was mis-specified.** I preregistered $p=1$, but my own justification stated that the leading term is proportional to $|\dot s|$, which vanishes at a turn. W1 converges at order 2.02. A one-sided bound that extrapolates the finest error at first order is violated by any metric converging faster than $p$: the coarse errors exceed $3e_{\min}(h/h_{\min})$. This is a flaw in the form of the criterion, not evidence of inaccuracy.
2. **A turn at the regrouping threshold (W2, N = 90).** The second turn sits 0.495 cells from a face, at the mid-cell merge threshold. The front regrouped twice while moving at about ±0.012 m/s. The flow-error jumps were only 8.7e-6 and 1.7e-5, but the windowed net error stayed at 8.9e-5, about 2× the second-order trend (N = 64 gives 7.4e-5). A **post-hoc, labelled** check with $p=2$, $K=2$, not used for the decision, passes W1 everywhere (ratios ≤ 0.55) but **still fails W2 at N = 90** (ratio 1.18). The turn-at-threshold effect is real. It is bounded in absolute terms (8.9e-5 W/(m·rad) against flows of about 0.3–1) and does not affect the reversal time (+29.0 µs, on trend).

**Other coupled observations.**

- **Comparison with prescribed motion.** Coupled reversal errors are smaller than prescribed ones for the first turn (W1, N = 128: +3.7 against +8.6 µs) and similar for the second (+9.1 against +8.1 µs).
- **Diagnostic fronts.** Half-height and logit errors are dominated by the curvature offset (6.1 mm at N = 32, 0.41 mm at N = 128 for W1). Thermal geometry follows $s_V$, whose error converges at order 2.00.

## 7. Cost and regressions

| Item | CPU s |
|---|---:|
| Push checks and W3 screen | 2.1 |
| Pre-work isolation and fits | 68.86 |
| Note and checks | 0.5 |
| M18c smoke (non-protocol) | 1.97 |
| Stage S | 2.34 |
| Stage D | 7.89 |
| Stage P | 10.23 |
| Stage C, including pilot | 118.66 |
| Inspection | 0.4 |
| New tests | 3.96 |
| Final suite | 101.26 |
| **Total** | **318.17** of 750 |

The baseline suite was not rerun; the archived M18b result is the baseline.

**Final suite: 145 passed, 3 strict expected failures, 1 warning**, against the M18b baseline of 139 passed, 3 xfail, 1 warning. The 6 new tests are in [tests/test_radial_phasefield.py](../../tests/test_radial_phasefield.py). The xfail identities are unchanged. The one warning is the known M18a `IntegrationWarning`, visible and unsuppressed. `src/` and the production defaults are unchanged.

## 8. Limitations

- **The decision criterion failed.** As stated in §6.
- **Mobility and width.** One mobility ($\gamma=|v_0|$) and one width ($\varepsilon=1.5\Delta r$) for coupling. Width was varied only in the drift study.
- **Configurations.** Two wall-driven configurations and one material set, with a 1.1 s horizon.
- **Pre-work realism.** W3's reversal is weak (5 mm retreat).
- **Diagnostic fronts.** The half-height and logit fronts carry the curvature offset plus an O(κh²) discrete relaxation drift. Only $s_V$ is verified as a position.
- **Scope.** Cylinder only, and an audit-harness implementation, not `src/`.

## 9. Recommendation

**NO-GO** for the next milestone under the frozen rule. Do not start it.

Proposed resolution, subject to approval: a short, separately preregistered follow-up that does **not** re-score M18c.

- Redefine the near-turn tolerance prospectively. The required order would follow the derivation ($p=2$ near turns), with a **two-sided** consistency test so that faster convergence cannot fail spuriously.
- Run an alignment sweep that deliberately samples turns near the mid-cell merge threshold (several $N$ around 90 for W2, without forcing the trajectory). This would characterise how much a turn at the regrouping threshold raises the near-turn net error.

If that follow-up passes, the radial phase-field coupling could be accepted and M19 (the first `run_2d` change, per the blocker note) considered.

Stopped; awaiting approval.
