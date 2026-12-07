# Planar Stefan verification summary (Phase 0 to M16)

This document consolidates the evidence produced on `research/heat-flux-closure` from the Phase 0 audit through M16. It changes no historical report or result file. Each number below cites the milestone report that states it and the archived result file it comes from. Machine-checked values are listed in [milestone_17.json](../../scripts/heatflux_audit/results/milestone_17.json) under `claims`.

Related documents:

- [Limitations register](PLANAR_VERIFICATION_LIMITATIONS.md)
- [Scientific qualification](PLANAR_VERIFICATION_QUALIFICATION.md)
- [Second-order reconstruction proposal](SECOND_ORDER_FLUX_RECONSTRUCTION_PROPOSAL.md)
- [M18 curved-interface proposal](MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md)

## 1. What was verified, in one paragraph

The general heat-flux pathway of the library solver (`run_2d(mode="heat_flux")`) failed its Stefan benchmark in Phase 0 and **remains unverified**. It is still the production default.

What is now verified is narrower. A separate, opt-in, sharp-interface **conservative moving cut-cell thermal operator** was verified:

- first one-sided (M4), inside the mirrored planar Stefan path of `src/mirrored_stefan.py`
- then two-sided (M10), as `src/two_sided_stefan.py`

It was also verified coupled to the conservative Allen–Cahn phase field with a normalised logistic source kernel. That coupling covers:

- one-sided: M4–M9, in `src/`
- two-sided: M11–M16, through an audit-harness driver in `scripts/heatflux_audit/` that composes production `src/` routines

All of this evidence is for matched densities, planar interfaces and no flow, against analytical, inversely constructed and independently computed forward references.

## 2. Progression, including failures and amended criteria

| Stage | Decision | What happened |
|---|---|---|
| Phase 0 ([baseline](PHASEFIELD_CONTINUATION_BASELINE.md)) | DO NOT HEADLINE | `run_2d(mode="heat_flux")` failed an extruded Stefan reconstruction: −25.5 % at 28 s, +23.7 % at 40 s, minimum T −39 K, 51 φ = 0.5 crossings at 60 s. At least four independently sufficient causes were identified: closure consistency, the inherited mobility, a spurious S_T, and the boundary-value set-up. The README's historical 5.7 % / 24 % / −0.97 K figures could not be reproduced. |
| M1 | GO (isolated) | The legacy closure integrates to about 0.168 of the exact rate. A probe closure gave +1.61 %, +0.82 % and +0.42 % errors on the frozen mirrored benchmark. The latent-source analysis showed the legacy Eq. (11) input creates $3.1\times10^{-5}$ J/m of spurious energy. |
| M2 | CONDITIONAL GO | Coupled mirrored path. Displacement error +5.13 % → +2.36 %. The heat partition was wrong: coarse sensible change had the wrong sign, and the fine grid was −43 %. A first sink prototype undershot to −0.026 K at a cell crossing. |
| **M3** | **NO-GO** | All four 5 s cases stopped at 2.23–2.88 s with a newly activated cell cooling to −0.1 K. Sensible deficit 46–64 %. Diagnosed as an interface sink independent of the edge cell's thermal head. |
| M4 | CONDITIONAL GO | New conservative cut-cell operator, with a Dirichlet saturation conductance $q_G=2k\theta_G/V$, cell merging below $V=\Delta x/2$, and a derived positivity step limit. It passes the isolated tests at about second order. All 8 coupled 5 s trajectories completed, with no undershoot, latent within 0.014 %, sensible within 0.16 % and energy within $1.1\times10^{-10}$ J/m². **Failed criterion:** a first-update rate error of 58.28 % and 33.28 % in two primary cases, traced to point-value initialization. φ = 0.5 lagged by 13–23 µm. |
| M5 | CONDITIONAL GO | **Amendment A1**: exact cell-average initialization adopted prospectively. A logistic source kernel removed 83–98 % of the lag. **Failed criteria:** the mass ceiling of $10^{-15}$ m was below round-off, and alignment spread was 3.43 against 3.23 µm. The coupled confirmation was therefore not run. |
| M6 | recommend default change; CONDITIONAL GO | **Post-hoc amended criteria** (mass $10^{-12}$ m, absolute alignment ceiling), labelled as re-scoring. The M5 outcome stands. The coupled K2 run passed N1–N8 and cut the displacement error from −1.79 … −1.03 % to −0.04 … +0.18 %. |
| M7 | CONDITIONAL GO | **Amendment A2**: `cut_source_kernel` default set to `"logistic"`, with bitwise reproduction of M4 and M6. **Failed criteria:** A3 (initial truncation) and M1 (a ceiling below the float64 floor). The finest grid was refused by the budget gate. The phase-mass drift was shown to be float64 state-update rounding. |
| M8 | GO (planar only) | A 0.125 mm grid was added: φ = 0.5 alignment spread order ≈ 0.98–1.00, max $\lvert e\rvert$ ≈ 0.71. The drift was localised causally. **Failed criterion:** B-reference, because the deficit was not located where it was lost. |
| M9 | GO | Source reweighting explains the deficit migration. Eight coupled offsets at 0.25 mm passed. |
| M10 | GO | Two-sided operator. 90 manufactured linear cases, plus 24 exact travelling-wave cases with integrated heat error 0.034 % → 0.0018 %, and a forced reversal. Energy residual at most $1.95\times10^{-16}$ J/m². |
| M11 | GO | Independent two-phase Neumann reference: 9 prescribed and 6 coupled cases pass. |
| M12 | GO | The alignment spread was attributed to the linear-interpolation half-height estimator. Advancing ($k_2/k_1=3$) and receding (solidification) analytical references passed: 12 coupled cases. A physical sign change was **unexecuted**. |
| M13 | GO | Inversely constructed single reversal. Coupled reversal-time error 19.3 → 1.24 µs. |
| M14 | GO | Inversely constructed double reversal, including exact face contact under prescribed motion. [Independent review](MILESTONE_14_INDEPENDENT_REVIEW.md): its trajectory was a design input. |
| M15 | GO | Independent forward Chebyshev–Radau reference with emerging reversals. 9 prescribed and 9 coupled grids pass. |
| M16 | GO | 3.1 s, six reversals, four material/Stefan variants, initial-flux attribution, and priority-5 alignments: all executed and passed. |

The xfail tests that encode the legacy closure, the legacy Eq. (11) input and the M2 below-saturation stencil are still strict expected failures in every archived regression. They are evidence that those defects persist on the legacy paths.

## 3. Evidence matrix by verification category

Case counts are executed cases as reported. The **Overlap** column marks evidence that repeats an earlier configuration and must not be counted as independent.

### 3a. Manufactured-solution verification

| Milestone | Question | Configuration | Cases | Criterion and outcome | Principal result | Overlap | Source |
|---|---|---|---|---|---|---|---|
| M1 | Does the probe closure integrate the exact rate? | Frozen two-sided linear-ψ fields: planes at 0°, 30°, 45° and a circle | 4 geometries × 3 spacings × 4 widths | Ratio near 1; passed | Max manufactured error 0.0139 % | none | [M1](MILESTONE_1_REPORT.md) · `milestone_1.json` |
| M1 | Does the latent source close energy? | Periodic, constant properties, u = γ = 0 | 1 | Closure; legacy fails | Legacy $3.125\times10^{-5}$ J/m; full Eq. (11) $2.45\times10^{-22}$ | none | same |
| M10 | Are the two-sided fluxes, signs and energy exact for linear fields? | Linear fields, both signs, unequal $k$ and $C$, cuts within $2^{-20}$ of faces | 90 | All pass | Flux to $2.2\times10^{-16}$ W/m²; energy $1.95\times10^{-16}$ J/m² | none | [M10](MILESTONE_10_REPORT.md) · `milestone_10.json` |
| M16 C1 | Truncation identity of $q_G$ | Exact averages of cubic profiles, 32 offsets × 3 grids × 3 profiles | 288 | Relative residual ≤ $10^{-9}$; passed | $2.3\times10^{-13}$; linear exact | none | [M16](MILESTONE_16_REPORT.md) · `milestone_16.json:static_identity` |

### 3b. Analytical benchmark verification

| Milestone | Reference | Configuration | Mode | Cases | Outcome | Principal result | Source |
|---|---|---|---|---|---|---|---|
| M1–M9 | One-phase similarity Stefan (Roccon §3.2 properties, St = 0.2), mirrored planar domain | 0.4 m period, 10 K wall, warm start at 30 s or 30.4485 s | coupled (legacy, then cut-cell) | M2: 3; M3: 4 (**failed**); M4: 8; M6: 8; M8: 8; M9: 8 | M3 NO-GO; later CONDITIONAL GO or GO | Cut-cell coupled latent ≤ 0.0035 %, sensible ≤ 0.032 %, wall ≤ 0.0003 % at 0.5 mm (M8, 8 offsets); E2 front +10.8 nm at 0.25 mm (M9) | [M4](MILESTONE_4_REPORT.md), [M8](MILESTONE_8_REPORT.md), [M9](MILESTONE_9_REPORT.md) |
| M4 | Same, isolated operator | 1, 0.5 and 0.25 mm; 2 alignments; t = 2–12 s | operator only | 6 plus unit families | passed | Displacement and sensible order 1.97–2.13 | [M4](MILESTONE_4_REPORT.md) |
| M10 | Exact travelling heat-equation solution with Stefan jump | k = (1, 2), C = (2, 3), H = 4; melting and solidification | prescribed | 24 | passed | Integrated heat error 0.0018 % (64 cells); peak instantaneous flux 1.215 % | [M10](MILESTONE_10_REPORT.md) |
| M11 | Two-phase Neumann similarity, λ = 0.5242562084 | Same materials; L = 2 m; exact outlet trace | prescribed / coupled | 9 / 6 | passed | Peak liquid flux error 1.397 → 0.356 %; coupled E2 ≤ 0.0163 mm at 1/64 | [M11](MILESTONE_11_REPORT.md) |
| M12 | Advancing Neumann ($k_2=3$) and receding travelling wave ($v=-0.3$) | k = (1, 3), C = (2, 3), H = 4 | coupled | 12 | passed | E2 0.0033 mm (advancing) and 0.00094 mm (receding) at 1/128 | [M12](MILESTONE_12_REPORT.md) |

### 3c. Inversely constructed exact physical solutions

These are genuine unforced solutions, but their interface trajectory was chosen first and the wall traces were derived from it ([M14 review](MILESTONE_14_INDEPENDENT_REVIEW.md) §1).

| Milestone | Construction | Reversals | Mode | Cases | Outcome | Principal result | Source |
|---|---|---:|---|---|---|---|---|
| M13 | $s=s_0+0.4t-0.8t^2$; Cauchy series, degree 28 against 36 | 1 | prescribed / coupled | 6 / 6 | passed | Coupled reversal-time error 19.3 → 1.24 µs (1/32 → 1/128) | [M13](MILESTONE_13_REPORT.md) |
| M14 | Cubic $s(t)$ with turns at 0.25 and 0.75 s; degree 32 against 44 | 2 | prescribed / coupled | 6 / 6 | passed | Exact face contact (prescribed); coupled turn errors ≤ 55 µs (1/32) and ≤ 13.6 µs (1/64) | [M14](MILESTONE_14_REPORT.md) |

### 3d. Independently solved forward free-boundary references

| Milestone | Configurations | Reversals emerging | Uncertainty (position, flux, turn time) | Source |
|---|---|---|---|---|
| M15 | B0: M14 materials, compatible quadratic start, cooled-then-reheated liquid wall, 1.1 s | 2 | 1.0e-12 m, 1.3e-11 W/m², 6.4e-13 s | [M15](MILESTONE_15_REPORT.md) · `milestone_15.json:stage_A` |
| M16 | B0L (B0 to 3.1 s), KC4, AD, SL, SH, CQ and CL (derivation §2) | 6; 2 each; none | ≤ 1.7e-12 m, ≤ 1.6e-11 W/m², ≤ 1.3e-12 s | [M16](MILESTONE_16_REPORT.md) · `milestone_16.json:stage_A` |

**Overlap.** M16 B0L is the M15 B0 problem continued past 1.1 s, on the same nine grid counts. CQ is its first 0.25 s. They are one physical configuration, not three.

### 3e. Prescribed-motion thermal verification

The reference trajectory is imposed and the thermal operator is tested alone:

- M10: 24 travelling cases and 1 forced reversal
- M11 Stage A: 9
- M13 Stage A: 6
- M14 Stage A: 6
- M15 Stage B: 9
- M16 Stage D/F: 21
- M16 Stage C: 21, of which 7 use point-value initialization

The motion impulse $H\Delta s-\Delta t\,(q_1-q_2)$ is always accounted for explicitly in the energy budget.

### 3f. Fully coupled verification

The interface evolves only from the computed flux jump:

- **One-sided** (src mirrored path): M2: 3; M3: 4, failed; M4: 8; M6: 8; M8: 8; M9: 8.
- **Two-sided** (audit-harness driver): M11 Stage B: 6; M12: 12, plus 3 new Stage A alignments; M13: 6; M14: 6; M15 Stage C: 9; M16 Stage E/F: 21; M16 Stage C: 14 short diagnostics.

### 3g. Phase-transport-only verification

These runs drive the phase field with the exact rate and no thermal operator, so they are kept separate:

- M4 attribution: 2
- M5: 60 rows
- M7: 64 rows
- M8: 16 rows, plus matched references
- M12 Stage A: 16

## 4. Verified physical envelope

All cases use matched (unit) density, a planar interface, no flow and no surface tension. The table lists the configurations actually run. **No other combination inside these ranges has been tested.**

| Family | $k$ (W/(m K)) | $C$ (J/(m³ K)) | $H$ (J/m³) | $k_2/k_1$ | $\alpha_2/\alpha_1$ | $\mathrm{St}_1$, $\mathrm{St}_2$ | Horizon | Reversals | Milestones |
|---|---|---|---|---:|---:|---|---|---:|---|
| One-sided vapour Stefan | 0.005 (vapour) | ρ = 1, $c_p$ = 200 | $h_{lv}$ = 10⁴ J/kg | – | – | 0.2 (one-sided) | 5 s (20 s phase-only) | 0 | M2–M9 |
| Two-phase base | 1, 2 | 2, 3 | 4 | 2 | 1.33 | M11 walls: 1.0, 0.26; M15/M16 B0: 0.844, 0.340 | ≤ 3.1 s | 0–6 | M10, M11, M13–M16 |
| Higher solid conductivity | 1, 3 | 2, 3 | 4 | 3 | 2.0 | M12 advancing: 1.0, 0.26; receding wave: traced fluxes (0.7, 1.9) W/m² | 0.1875 s | 0 | M12 |
| KC4 | 0.5, 2 | 1, 3 | 4 | 4 | 1.33 | 0.844, 0.340 | 1.1 s | 2 | M16 |
| AD | 1, 2 | 2, 1.5 | 4 | 2 | 2.67 | 0.844, 0.179 | 1.1 s | 2 | M16 |
| SL | 1, 2 | 2, 3 | 8 | 2 | 1.33 | 0.398, 0.179 | 1.1 s | 2 | M16 |
| SH | 1, 2 | 2, 3 | 2 | 2 | 1.33 | 1.875, 0.609 | 1.1 s | 2 | M16 |

**What the summary ranges mean.**

- "Stefan number 0.40 to 1.88" is the **liquid-side** $\mathrm{St}_1=C_1|g_1(0)|/H$ of the M16 matrix. The solid side spans 0.179–0.609.
- Every two-sided case has the solid at least as conductive (ratio 2–4) and at least as diffusive (ratio 1.33–2.67) as the liquid. **Ratios below 1 were never tested.**
- The 3.1 s horizon, three complete forcing cycles and six reversals belong to B0L only.
- The M16 forcing family is one shape: a period of 1 s and a liquid-wall amplitude of 0.6 K.

The [consistency check](../../scripts/heatflux_audit/m17_consistency.py) verifies these values against `milestone_16.json`.

## 5. Consolidated numerical accuracy

Values are tied to their benchmark and grid, and the metric type is stated. These are the strongest results the evidence supports. None is a universal accuracy of the solver.

| Quantity | Metric | Benchmark and grid | Value | Source |
|---|---|---|---|---|
| Individual interface flux | max relative error over the run | B0L prescribed, N = 32 → 128 | 0.52 % → 0.13 % (liquid). First order; peaks at t = 0 and at regroupings | M16 §2, §8 |
| Individual interface flux | same | M11 Neumann prescribed, 1/32 → 1/128 | 1.397 % → 0.356 % | M11 |
| Net Stefan flux | max absolute error | B0L, N = 32 → 128 | 0.0234 → 0.0059 W/m², equal to 0.75 Δx at t = 0 | M16 §5 |
| Net Stefan flux near reversals | max absolute error within ±0.025 s of each turn | B0L coupled, N = 32 → 128 | 7.0e-4 → 6.2e-5 W/m² (3.0e-4 at N = 132) | M16 §2 |
| Integrated heat | max absolute accumulated net error | B0L prescribed, N = 32 → 128 | 5.2e-4 → 3.2e-5 J/m², fitted order 2.01 | M16 §8 |
| Sensible energy | terminal error relative to the L1 inventory magnitude | B0L coupled, N = 32 → 128 | 0.027 % → 0.0018 % (solid) | `milestone_16.json` |
| Sensible energy | terminal relative error (one-sided) | Cut-cell coupled, 0.25 mm, 8 offsets, 5 s | ≤ 0.00755 % | M9 |
| Temperature profile | L1 relative at any reference turn | B0L coupled, N = 32 | 0.120 % (0.112 % prescribed) | `milestone_16.json` |
| Latent energy | max error over the run | B0L coupled, N = 32 → 128 | 2.6e-4 → 1.6e-5 J/m² (excursion $H\epsilon$ = 0.312 J/m²) | M16 §2 |
| Global energy | max residual over the run | B0L coupled, N = 32 … 140 | ≤ 2e-12 J/m² (round-off; local ≤ 1e-17) | M16 §2 |
| Global energy | same, one-sided, 160 000 steps | M4 coupled, 0.25 mm | ≤ 1.05e-10 J/m², growing linearly with step count | M4 |
| Phase-mass front | max absolute error over the run | B0L coupled, N = 32 → 128 | 0.065 → 0.0041 mm, order 2.00 | M16 §8 |
| Phase-mass front | endpoint error, per forcing cycle | B0L coupled, N = 32 | −4.9, −16 and −18 µm | M16 §6 |
| Half-height / logit front (diagnostic) | max absolute error | B0L coupled, N = 32 → 128 | 0.277 → 0.111 mm / 0.189 → 0.086 mm, orders 0.68 / 0.56 | M16 §8 |
| Reversal timing | max absolute over 6 events | B0L coupled, N = 32 → 128 | 116 → 7.7 µs, order 1.93 | M16 §2 |
| Reversal timing | single inversely constructed reversal | M13 coupled, 1/128 | 1.24 µs | M13 |
| Alignment sensitivity | spread of turn-time error over 3 alignments | B0L coupled, levels 32 / 64 / 128 | ≤ 21.7 / 4.7 / 1.1 µs | M16 §8 |
| Alignment sensitivity | φ = 0.5 spread over 8 offsets (one-sided, phase-only) | 0.5 / 0.25 / 0.125 mm | 3.46 / 1.74 / 0.886 µm, order ≈ 1 | M8 |
| Cycle accumulation | per-cycle max phase-mass error | B0L coupled, N = 32 | 65.0, 43.7, 38.9 µm: decreasing, bounded | M16 §6 |
| Cycle accumulation | per-cycle absolute net heat increment | B0L coupled, N = 32 | 4.3e-4, 3.1e-4, 3.1e-4 J/m²: linear accumulation of the absolute error; signed increments 7–30× smaller | M16 §6 |
| Grouping transitions | max flux-error jump at a merged switch | B0L, N = 32 / 64 / 128 | 7.7e-3 / 3.9e-3 / 1.9e-3 W/m², first order; ≤ 1.26 × the prediction | M16 §7 |

All observed orders are least-squares slopes on one benchmark (B0L, nine grids, $\Delta t\propto\Delta x^2$). They are not demonstrated convergence orders.

## 6. Initial and recurring interface-flux error

**Leading term** (M16 derivation §3). For one phase, let $r\ge0$ be the distance from the front into the phase and $u=|T-T_{\text{sat}}|$, with $u(0)=0$ and $q=k\,u'(0)$. The production flux is $q_G=2k\bar u/V$. Here $\bar u$ is the interface control-volume mean and $V\in[\tfrac12\Delta x,\tfrac32\Delta x)$ is its width. For exact averages,
$$
q_G-q=\tfrac13k\,u''(0)\,V+\tfrac1{12}k\,u'''(0)\,V^2+O(V^3).
$$

**Sign convention.** The error is positive when $u$ is convex away from the front. It is reported as production minus reference, along +x for the liquid and with the same magnitude convention for the solid.

**Assumptions.** Constant $k$ in the phase, a smooth profile over the control volume, the exact phase-average mean, and a planar geometry.

**Dependence on motion.** Differentiating $T(s(t),t)=0$ gives $u''(0)=\pm s'\,q/(k\alpha)$, with $+$ for the liquid and $-$ for the solid. The curvature, and so the first-order error, is generic whenever the interface moves. It vanishes at a reversal. A linear initial profile with $s'(0)\neq0$ is incompatible with the front condition and acquires the curvature within one step (M16 CL).

**Dependence on grouping.** $V/\Delta x$ ranges over $[\tfrac12,\tfrac32)$. At each mid-cell merge or split, $V$ jumps by $\Delta x$. The error then jumps by up to $|s'|\,q\,\Delta x/(3\alpha)$: the measured maximum was 1.10–1.26 × the prediction, with a median of 0.37–0.92.

**Initial transient.** With exact cell averages, $e(0)$ equals the prediction within $10^{-9}$ W/m² on every M16 run. The evolved state relaxes below the exact-average reconstruction within a few interface-cell diffusion times. For CQ at N = 64 the error falls from 7.8e-3 to 1.35e-3 W/m² by 1.5 ms, against 8.0e-3 for the reconstruction of exact averages.

**Recurring peaks.** The largest error after the early window occurs on a regrouping step (post-hoc `m16_spikes.py`). It decays with e-fold times of 0.06–0.85 interface-cell diffusion times. Because that spans tens of steps, the post-window maximum is about first order (order 0.97).

**Integrated behaviour.** The early-window integrated error has order 3.0. The accumulated heat, reversal time, terminal profile and phase-mass front have orders of about 2.0. The early-window share of the accumulated heat error is 4–16 % over 3.1 s (B0L).

**Why first-order pointwise errors coexist with about second-order accumulated quantities.** In the tested configurations:

- The peak error is large only for a few interface-cell diffusion times, $O(\Delta x^2)$ in duration, after initialization or a regrouping.
- Its time integral is therefore about $O(\Delta x)\times O(\Delta x^2)$ per event.
- The number of regroupings grows like $1/\Delta x$, which still sums to $O(\Delta x^2)$.
- Between events, the evolved state carries a much smaller flux error.

This is an explanation consistent with the measured scalings on these benchmarks. It is **not a proof of second-order convergence** in general. For example, it relies on regroupings being separated by more than their decay time.

The production reconstruction is unchanged. A design for a second-order alternative is in the [proposal](SECOND_ORDER_FLUX_RECONSTRUCTION_PROPOSAL.md).

## 7. The independent forward reference (M15, reused in M16)

| Aspect | Implementation | Evidence |
|---|---|---|
| Coordinates | Front fixing: $\xi=x/s$ in the liquid and $\eta=(x-s)/(L-s)$ in the solid. The transformed heat equations carry the coordinate-motion terms $\xi s'T_\xi/s$ and $(1-\eta)s'T_\eta/(L-s)$ | [M15 derivation](MILESTONE_15_DERIVATION.md) |
| Space | Chebyshev Gauss–Lobatto collocation, N nodes per phase; fluxes from end rows of the differentiation matrix | `scripts/heatflux_audit/forward_reference.py` |
| Time | SciPy Radau IIA (order 5), adaptive, `rtol` down to $10^{-12}$, simplified Newton tied to `rtol`; dense output | same |
| Stefan evolution | $s$ is a state variable with $Hs'=q_1-q_2$; turns are event roots polished by Brent's method and classified by sign and slope | same |
| Energy | Separately integrated wall and interface heats; Clenshaw–Curtis sensible energy. The non-conservative form makes the global residual an independent check | residuals ≤ 1.1e-11 J/m² (M16 Stage A) |
| Analytical recovery | M11 Neumann: position 4.4e-14 m, flux 2.1e-12 W/m². M12 receding wave: 1.1e-15 m, 6.5e-14 W/m², correct signs | M15 and M16 `benchmarks` |
| Refinement | Spatial $N$ = 16/24/32 against 40; temporal `rtol` = $10^{-10}$/$10^{-11}$ against $10^{-12}$, over each full horizon | M15 §1, M16 §1 |
| Uncertainty | Max of the $N=32$ and `rtol` $10^{-11}$ differences: ≤ 1.7e-12 m, ≤ 1.6e-11 W/m², ≤ 1.3e-12 s across all M16 configurations. At least $10^6$ below the comparison tolerances | `milestone_16.json:stage_A.*.uncertainty` |
| Independence | Imports nothing from `src/`, which is enforced by `tests/test_forward_reference.py`. Shares only the physical data with the production runs | test suite |

**Applicability.** The reference is qualified only for the seven M16 configurations and the M15 B0, M11 and M12 benchmarks:

- smooth, planar, matched-density, two-phase problems
- the interface interior and both phases present
- horizons up to 3.1 s

For the incompatible linear start (CL), the flux uncertainty before 0.01 s was $9.6\times10^{-10}$ W/m² and was reported separately. The loosest temporal rung for B0L emitted SciPy Jacobian-heuristic overflow warnings but completed normally. Nothing here qualifies the reference for curved, unequal-density or near-degenerate (vanishing-phase) problems.

## 8. Regression record

Archived final suites:

| Milestone | Passed | Strict expected failures |
|---|---:|---:|
| M11 | 103 | 3 |
| M13 | 108 | 3 |
| M14 | 113 | 3 |
| M15 | 120 | 3 |
| M16 | 126 | 3 |

The xfail identities are the same throughout (`milestone_17.json:checks.archived_regressions`). The suite was not rerun for M17.

## 9. Documentation inconsistency found during consolidation

The M16 report (§2) states that the B0L temperature-profile error at any turn or at the end is at most 0.11 %. The evidence gives 0.1120 % for the worst prescribed case and **0.1199 %** for the worst coupled case (N = 32). The tolerance was 3 %, so no decision is affected. The historical report is left unchanged, and the correct values are used above (`milestone_17.json:checks.m16_report_profile_statement`).
