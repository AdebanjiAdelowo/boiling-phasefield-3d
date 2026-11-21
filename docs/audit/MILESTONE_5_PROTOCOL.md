# Milestone 5 protocol · Cell-average initialisation and phase-field front lag

**Pre-registered before any M5 experiment was run.** The starting point is `976390e` (M4, CONDITIONAL GO). M4 documents, results and acceptance records are not regenerated or modified. The M4 thermal operator `CutCellStefan1D` is frozen. M5 changes only initialisation helpers and adds an opt-in localisation of the phase source. Scope remains the matched-density, motionless, planar one-phase Stefan benchmark. [M4 report](MILESTONE_4_REPORT.md) · [M4 derivation](MILESTONE_4_DERIVATION.md)

## 1. Prospective protocol amendment: cell-average initialisation

**Amendment A1 (prospective, from M5 onward).** Future cut-cell simulations initialise temperature with the exact finite-volume cell averages of the similarity superheat: `mirrored_initial_temperature(..., initialization="cell_average")`. The phase field is still the logistic $\phi_0=\mathrm{logistic}((\delta(t_0)-\lvert x\rvert)/\epsilon)$ at cell centres.

The M3/M4 cell-centre point values remain available as `initialization="cell_centre"`, and the default of the historical M2/M3 harness is unchanged. M3 and M4 results, and their acceptance outcomes, stay as recorded. A1 does not reinterpret them.

**Verification I1 (deterministic, no time stepping).** Run on the four M3 configurations (coarse and fine, alignments A and B) and for both initialisations. Report:

| Check | Criterion for `cell_average` |
|---|---|
| Initial sensible energy per half, $\rho C_p\Delta x\sum\bar\theta_i$, against the closed-form `stored_energy` | relative difference ≤ $10^{-12}$ |
| Superheat beyond the front | exactly zero |
| Mirror symmetry of the initial array | exact |
| Initial latent consistency: $\rho h_{lv}\Delta x\sum\phi_0$ against $\rho h_{lv}\delta(t_0)$ | reported; expected below $10^{-6}$ relative |
| Initial cut-cell interface flux $q_\Gamma$ against the analytical interface flux | ≤ 1% |

The same quantities are reported for `cell_centre` without a pass criterion, for comparison. A regression test fixes these properties.

## 2. Phase-only front-lag study

**Set-up.** Use one half-domain per row, matching the coupled half: wall at $s=0$, zero phase flux at both ends, and the M4 conservative Allen–Cahn face fluxes (`phase_rhs_1d` arithmetic, batched over rows). The source is driven by the **exact analytical** mass flux $\rho\dot\delta(t)$, evaluated left-rule at each step. Use the M3 grids and steps: 0.5 mm with 0.125 ms, and 0.25 mm with 0.03125 ms. The duration is 5 s from $t_0=30$ s unless varied.

Unless an ablation varies them, $\epsilon=1.5\Delta x$ and $\gamma=U_*$ is the M4 value for that grid and alignment: coarse A $2.820270\times10^{-4}$, coarse B $2.799225\times10^{-4}$, fine A $2.808869\times10^{-4}$, fine B $2.788025\times10^{-4}$ m/s. A batched update is accepted only if a regression test shows it is bitwise identical to `phase_rhs_1d` row by row. A reproduction check also requires the baseline row to match the M4 attribution: −22.6 µm coarse and −14.35 µm fine, crossing minus volume at 5 s.

**Interface estimators**, sampled every 0.05 s:

- **E1:** the $\phi=0.5$ crossing, by linear interpolation (the M3 scored front).
- **E2:** the phase-mass front $\delta_V=\Delta x\sum\phi$. For matched density this is the conserved vapour volume, and it is independent of profile shape.
- **E3:** the logit reconstruction. $\psi_i=\epsilon\,\mathrm{logit}(\phi_i)$ is the signed distance for an equilibrium logistic, which the M1 probe closure already uses. $\delta_{E3}=\sum w_i(s_i+\psi_i)/\sum w_i$ with $w_i=\phi_i(1-\phi_i)$ over $10^{-3}<\phi_i<1-10^{-3}$. The same weighted fit of $\mathrm{logit}(\phi)$ against $s$ gives an effective width $\epsilon_{\mathrm{eff}}$.
- **E4:** the centroid of the central $\lvert\nabla\phi\rvert$ kernel, $\sum s_iw^c_i/\sum w^c_i$.

Each estimator is reported against the analytical $\delta(t)$, as position and as signed displacement error. The gap is E1 − E2.

**Hypothesis H (stated before running).** For a translating sampled logistic, the exact rate is $\dot\phi_i=U\phi_i(1-\phi_i)/\epsilon$. The M4 central kernel differs from this shape by a symmetric, zero-mass $O((\Delta x/\epsilon)^2)$ error: less weight at the centre, more in the tails. The profile therefore broadens, and E1 moves behind E2 while E2 stays exact. Allen–Cahn relaxes the deformation on a time scale of order $\epsilon/\gamma$, so the saturated gap should scale roughly as $U\,(\epsilon/\gamma)(\Delta x/\epsilon)^2\,\epsilon$. H predicts:

- the normalised logistic kernel removes most of the secular gap;
- normalisation of the central kernel is immaterial, because its sum telescopes to one for a monotone profile;
- the gap decreases as $\gamma$ increases;
- the gap decreases as $\epsilon/\Delta x$ increases at fixed $\Delta x$.

**Ablations.** Each is run on both grids:

| Block | Rows | Purpose |
|---|---|---|
| K: kernel | K1 central normalised (M4), K2 logistic normalised, K3 central unnormalised $j\,w/(2\Delta x)$, K4 logistic unnormalised $j\,\phi(1-\phi)/\epsilon$; alignments A and B | localisation and normalisation |
| G: mobility | $\gamma/U_*\in\{0.5,2,4,8\}$ with K1 and K2, alignment A | characterisation only |
| W: width | $\epsilon/\Delta x\in\{1.0,2.0,3.0\}$ with K1 and K2, alignment A, $\gamma=U_*$ | characterisation only |
| L: alignment | front offset $f\Delta x$ from the A position, $f\in\{0,0.25,0.5,0.75\}$, K1 and K2, $\gamma=U_*$(A) | grid-phase sensitivity |

Each row reports:

- the gap at 5 s and the maximum $\lvert\text{gap}\rvert$ over [0.5, 5] s;
- E1 to E4 displacement errors at 5 s;
- the final $\epsilon_{\mathrm{eff}}/\epsilon$;
- the phase extrema seen;
- the mass residual $\Delta x\sum\phi-\Delta x\sum\phi_0-\sum\Delta t\,\rho\dot\delta/\rho$;
- one $\phi=0.5$ crossing per half at every sample.

## 3. Criteria for a justified phase-transport improvement

Only a candidate with an a-priori justification is eligible for adoption. **K2** qualifies: the normalised equilibrium form of Roccon Eq. (2), with the same exact shared-flux normalisation as M4. It makes the discrete source equal to the exact discrete time derivative of a translating sampled logistic.

Changes of $\gamma$ or $\epsilon/\Delta x$ are **not adoptable in M5**. No principle within this benchmark selects a value, and choosing one from this study would be fitting. They are reported to test H and to inform M6.

**K2 is a justified improvement if, in the phase-only exact-rate study, all of the following hold:**

1. On each of coarse A, coarse B, fine A and fine B, $\lvert\text{gap}(5\,\mathrm{s})\rvert$ and $\max_{[0.5,5]}\lvert\text{gap}\rvert$ are each reduced by at least 50% relative to K1.
2. Across the four L offsets on each grid, the spread (max − min) of the 5 s gap is no larger than for K1.
3. Phase stays within $[-10^{-8},1+10^{-8}]$, the mass residual is ≤ $10^{-15}$ m, and there is exactly one crossing per half at every sample.
4. The absolute E1 displacement error at 5 s is reduced on every K row.

## 4. Coupled confirmation (only if Section 3 passes)

This runs the four M3 cases for 5 s with:

- the unchanged M4 operator;
- `cut_source_kernel="logistic"`;
- A1 cell-average initialisation;
- M3 physical and numerical parameters, $\gamma=U_*$ derived as in M3;
- scoring by the unchanged `m3.summarize` and `m3.compare_alignments`.

The reference is the M4 sensitivity variant (central kernel, cell-average start), read from `milestone_4.json`, not rerun.

**Pass requires:**

- every M3 criterion on all four cases;
- signed latent and sensible errors whose absolute values exceed the M4 sensitivity values by at most 0.1 percentage points;
- energy and mass residuals within M3 limits;
- exact mirror symmetry;
- vapour temperatures above saturation, with no clipping or rescaling;
- the E1 − E2 gap at 5 s reduced by ≥ 50% on every case;
- the absolute front-displacement error reduced on every case.

The full regression suite must pass, including the prescribed-growth golden values, with only the three recorded strict expected failures.

## 5. Decisions

- **GO for M6:** K2 meets Section 3 and passes Section 4. The default of `cut_source_kernel` is still not changed without approval.
- **CONDITIONAL GO:** K2 meets Section 3 but fails part of Section 4, or meets Section 3 only partly. In both cases the bounded lag is reported with its measured cause.
- **No justified improvement:** Section 4 is not run. M5 reports the bounded lag, the evidence for or against H, and the ablation trends.

A failure of the frozen M4 operator, of conservation or of bounds in any coupled run is reported as a regression, and no improvement is claimed.

## 6. Budget

Phase-only rows are batched per grid: about 30 rows each. Estimated cost is 15 to 30 CPU s, from the M4 attribution timing of 1.0 and 5.0 CPU s per single row. The coupled confirmation is estimated at 60 to 100 CPU s, from M4 timings on a loaded machine. Initialisation checks take under 1 CPU s. The total is under five CPU minutes, on local CPU only. If a measured stage would push the projected total past five minutes, the stage is stopped and approval requested.
