# Milestone 5 · Cell-average initialisation and the phase-field front lag

**Decision: CONDITIONAL GO.**

**Cell-average initialisation** is adopted prospectively (amendment A1) and verified.

**The front lag is explained.** The remaining M4 lag of the $\phi=0.5$ crossing behind the conserved vapour volume comes from the shape of the phase-source kernel. Replacing the central $\lvert\nabla\phi\rvert$ weight with the normalised equilibrium weight $\phi(1-\phi)$ removed 83 to 98% of the lag in phase-only runs driven by the exact analytical rate. It met the pre-registered gap-reduction and front-displacement criteria in every case.

**Adoption criteria not fully met.** Two of the four phase-only criteria failed:

- **Mass residual.** The pre-registered $10^{-15}$ m threshold proved tighter than the round-off accumulation of 160,000 steps. The unchanged M4 kernel exceeds it by more.
- **Alignment spread.** The spread of the five-second gap across grid offsets grew by 0.15 to 0.2 µm.

Under the pre-registered rule, the coupled confirmation was therefore **not run**. The thermal operator, M4 deliverables and historical criteria are unchanged. **DO NOT HEADLINE YET.**

## 1. Recovery, provenance and budget

| Item | Value |
|---|---|
| Starting state | `research/heat-flux-closure` at `976390e`, only untracked `.DS_Store` (left alone) |
| Protocol, harness, options and tests | committed at `84ced09` before any M5 experiment |
| Evidence executable | `84ced09` with a clean `src/`; provenance is recorded per section |
| CPU | initialisation < 1 s; phase-only 44.9 s (coarse batch 5.8 s, fine batch 39.1 s, 30 rows each); no coupled run |
| Platform | macOS 26.6.2 arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, local CPU |

M4 documents and `milestone_4.json` were read, not regenerated. `CutCellStefan1D` is unchanged. [Protocol](MILESTONE_5_PROTOCOL.md) · [Results](../../scripts/heatflux_audit/results/milestone_5.json) · [M4 report](MILESTONE_4_REPORT.md)

## 2. Amendment A1: cell-average initialisation

`src.cutcell_stefan.mirrored_initial_temperature(p, ref, x, t, initialization="cell_average")` is the prospective standard for cut-cell runs. `initialization="cell_centre"` returns the M3/M4 arrays bit for bit. The historical M2/M3 harness default is unchanged, and the M3/M4 outcomes are not reinterpreted.

| Grid, alignment | Sensible vs closed form, `cell_average` | `cell_centre` | Phase volume vs $\delta(t_0)$ | Initial $q_\Gamma$ error, `cell_average` | `cell_centre` |
|---|---:|---:|---:|---:|---:|
| Coarse A | $-2.2\times10^{-16}$ | $-1.7\times10^{-4}$ | $8.4\times10^{-12}$ | +0.11% | −58.28% |
| Coarse B | $-2.1\times10^{-15}$ | $-3.5\times10^{-5}$ | $7.1\times10^{-12}$ | +0.15% | −4.93% |
| Fine A | $+1.3\times10^{-15}$ | $-5.5\times10^{-6}$ | $-2.9\times10^{-14}$ | +0.11% | −1.31% |
| Fine B | $-6.0\times10^{-15}$ | $-3.0\times10^{-5}$ | $+2.9\times10^{-14}$ | +0.06% | −33.28% |

The cell-average start passes every I1 criterion:

- sensible energy within $10^{-12}$;
- exactly zero superheat beyond the front;
- an exactly mirrored array;
- latent volume consistent to $3\times10^{-14}$ to $8\times10^{-12}$ relative;
- $q_\Gamma$ within 1%.

The `cell_centre` initial flux errors equal the M4 first-update rate excursions to the printed digits. This confirms the M4 attribution of that failure directly. Regression tests fix the energy, zero-tail, symmetry, flux and bit-reproduction properties.

## 3. Phase-only study

Each row is one half-domain. It uses the M4 conservative Allen–Cahn update, which a test shows is bitwise equal to `phase_rhs_1d`. The source is driven by the exact analytical mass flux. Other settings are the M3 grids and steps, $\epsilon=1.5\Delta x$ and $\gamma=U_*$ from M4, unless a row varies them. The baseline K1 row reproduced the M4 attribution: −22.60 µm (coarse) and −14.35 µm (fine) at 5 s.

**Estimators at 5 s, alignment A** (signed displacement error):

| Kernel | Grid | E1 $\phi=0.5$ | E2 phase mass | E3 logit reconstruction | E4 kernel centroid | Gap E1 − E2 (µm) | $\epsilon_{\mathrm{eff}}/\epsilon$ |
|---|---|---:|---:|---:|---:|---:|---:|
| K1 central (M4) | coarse | −1.681% | 0.000% | −0.038% | 0.000% | −22.60 | 0.992 |
| K2 logistic | coarse | +0.031% | 0.000% | 0.000% | 0.000% | +0.41 | 0.991 |
| K1 central (M4) | fine | −1.067% | 0.000% | −0.044% | 0.000% | −14.35 | 0.988 |
| K2 logistic | fine | +0.132% | 0.000% | +0.002% | 0.000% | +1.78 | 0.985 |

- **E2** tracks the analytical displacement within 0.002% in every normalised row. The largest value occurs at $\epsilon=3\Delta x$, from the initial logistic tail. For matched density E2 is the conserved vapour volume, so the "lag behind the analytical interface" is entirely a displacement of the $\phi=0.5$ level within the profile.
- **E3**, the logit signed-distance fit already used by the M1 probe closure, is within 0.05% for both kernels at $\epsilon\ge1.5\Delta x$. It is within 0.21% at $\epsilon=\Delta x$. It is therefore far less sensitive than E1 to the deformation.
- **E4** coincides with E2 to the printed precision.

**Kernel block** (5 s gap, and maximum |gap| over 0.5 to 5 s, in µm):

| Kernel | Coarse A | Coarse B | Fine A | Fine B |
|---|---:|---:|---:|---:|
| K1 central normalised (M4) | −22.60 / 22.60 | −22.50 / 22.63 | −14.35 / 14.52 | −13.12 / 14.20 |
| K2 logistic normalised | +0.41 / 3.53 | +2.10 / 3.35 | +1.78 / 2.31 | +1.58 / 2.38 |
| K3 central unnormalised | −22.60 / 22.60 | −22.50 / 22.63 | −14.35 / 14.52 | −13.12 / 14.20 |
| K4 logistic unnormalised | +0.42 / 3.53 | +1.90 / 3.34 | +1.41 / 2.31 | +1.76 / 2.38 |

The reductions of K2 relative to K1 were 98% / 84% (coarse A), 91% / 85% (coarse B), 88% / 84% (fine A) and 88% / 83% (fine B), final / maximum.

- **K3 equals K1.** For a monotone profile the central weights telescope to one, so normalisation is not the cause.
- **K4 has the K2 shape but mis-supplies mass.** Without normalisation the vapour volume drifts −0.42% (coarse) and −0.77% (fine) of the displacement, as the profile narrows slightly ($\epsilon_{\mathrm{eff}}/\epsilon\approx0.99$). This violates the shared interface flux. The normalisation is therefore essential and is not a fitted factor.

**Mobility block** (K1 / K2, 5 s gap in µm; characterisation only):

| $\gamma/U_*$ | 0.5 | 1 | 2 | 4 | 8 |
|---|---:|---:|---:|---:|---:|
| Coarse | −29.83 / +0.09 | −22.60 / +0.41 | −15.22 / +0.30 | −9.32 / −0.15 | −5.61 / −0.74 |
| Fine | −22.01 / +1.46 | −14.35 / +1.78 | −8.07 / +1.65 | −4.09 / +1.15 | −1.98 / +0.66 |

**Width block at fixed $\Delta x$** (K1 / K2, µm; characterisation only):

| $\epsilon/\Delta x$ | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---:|---:|---:|---:|
| Coarse | −38.51 / +0.41 | −22.60 / +0.41 | −14.85 / +0.29 | −7.88 / +0.13 |
| Fine | −23.86 / +3.53 | −14.35 / +1.78 | −9.76 / +1.11 | −5.50 / +0.56 |

**Alignment block** (5 s gap for front offsets of 0, ¼, ½ and ¾ cell, µm):

| Kernel | Coarse | Spread | Fine | Spread |
|---|---|---:|---|---:|
| K1 | −22.60, −22.41, −19.37, −19.70 | 3.23 | −14.35, −12.83, −13.05, −14.01 | 1.52 |
| K2 | +0.41, +2.10, +3.84, +2.44 | 3.43 | +1.78, +2.39, +1.58, +0.73 | 1.66 |

## 4. Mechanism

Hypothesis H was registered before the runs, and all four of its predictions held:

1. K2 removes most of the secular lag.
2. Normalising the central kernel is immaterial.
3. The lag decreases with $\gamma$.
4. The lag decreases with $\epsilon/\Delta x$.

A translating sampled logistic has the exact rate $\dot\phi_i=U\phi_i(1-\phi_i)/\epsilon$. The central-difference weight underestimates the peak of $\lvert\phi'\rvert$ by a relative $O((\Delta x/\epsilon)^2)$ amount. After normalisation it therefore adds too little mass at the profile centre and too much in the tails. This is a symmetric, zero-mass deformation: it leaves the volume exact and moves the $\phi=0.5$ level backwards. Allen–Cahn relaxes it on a time scale of order $\epsilon/\gamma$. The saturated gap therefore scales roughly as $(U/\gamma)\,\Delta x^2/\epsilon$.

The fine-grid mobility trend from $\gamma=2U_*$ to $8U_*$ halves the gap per doubling, consistent with $1/\gamma$. At coarse resolution and small $\gamma$, $\epsilon/\gamma$ is 2.7 s or more, so the gap is not saturated by 5 s. The width trend is steeper than $1/\epsilon$, which indicates additional higher-order kernel and Allen–Cahn flux terms. These are scaling indications, not fitted laws.

With K2 the remaining gap is a bounded grid-phase oscillation of 0.1 to 3.8 µm. It shrinks with larger $\epsilon/\Delta x$ and shows no secular growth.

## 5. Pre-registered adoption criteria and decision

| Section 3 criterion | Result |
|---|---|
| 1. Gap at 5 s and maximum gap each reduced ≥ 50% on all four cases | **pass**: 83% to 98% |
| 2. Alignment spread no larger than K1 | **fail**: 3.43 vs 3.23 µm (coarse), 1.66 vs 1.52 µm (fine) |
| 3. Phase in $[-10^{-8},1+10^{-8}]$, mass residual ≤ $10^{-15}$ m, single crossing | **fail on the mass sub-check only**: K2 rows reach $8.9\times10^{-15}$ m; phase bounds and single crossings pass on every row |
| 4. E1 displacement error reduced | **pass**: all K rows |

**The mass threshold.** The value of $10^{-15}$ m was set below the floating-point accumulation of 160,000 updates of a 0.018 m volume. The unchanged M4 kernel K1 reaches $1.06\times10^{-14}$ m, so this failure is not specific to K2. Both values are three orders of magnitude below the M3 mass limit ($10^{-12}$ kg/m², which is $10^{-12}$ m at unit density). I did not change the criterion after the fact.

**The alignment criterion.** This compares spreads, not magnitudes. K2's spread is marginally larger, while its gaps are an order of magnitude smaller.

**Outcome.** Section 3 is met only partly. Section 4 requires it to pass, so the coupled confirmation was not run and K2 is **not adopted**. The default `cut_source_kernel="central"` reproduces M4. `"logistic"` remains an opt-in experimental option, covered by a short coupled conservation test. Under the pre-registered rule the outcome is **CONDITIONAL GO**.

## 6. Tests

Full suite after M5: **85 passed and 3 strict expected failures** (63.1 s). This is the 77 from M4 plus 8 new tests. The prescribed-growth golden values, M1 probe closure, M2 coupling, M3 records and all M4 cut-cell tests pass unchanged, and the three recorded strict failures still fail as recorded.

New tests in `tests/test_m5_initialisation_and_kernels.py`:

- cell-average energy consistency, zero tail, symmetry and initial flux on the four M3 configurations;
- bit reproduction of the cell-centre option and rejection of unknown options;
- equality of the central kernel with the M4 inline kernel;
- bitwise equality of the batched phase update with `phase_rhs_1d`;
- a conservative, symmetric, positive short coupled run with the logistic kernel.

Reproduction from the repository root:

```sh
.venv/bin/python -m scripts.heatflux_audit.m5 init
.venv/bin/python -m scripts.heatflux_audit.m5 phase
.venv/bin/python -m scripts.heatflux_audit.m5 coupled   # refuses unless protocol section 3 passed
.venv/bin/python -m pytest tests -q -rxX
```

## 7. Limitations

- All front-lag evidence is phase-only with the exact rate. The thermal feedback of K2 is untested beyond a 0.5 s conservation check.
- Two grids at one $\epsilon/\Delta x$ give scaling trends, not convergence orders.
- The A1 standard applies to similarity warm starts. Other initial data need their own cell averages.
- The verified scope remains the matched-density, motionless, planar one-phase sharp-interface Stefan components. Nothing here validates the general diffuse-interface solver, curved interfaces, unequal densities or 3-D boiling.

## 8. Recommendation for M6 (awaiting approval)

1. **Amend the K2 adoption criteria.** This is a decision for you, and I have not made it. Prospective changes would be:
   - replace the $10^{-15}$ m mass ceiling with the M3 limit, $10^{-12}$ m;
   - replace the relative alignment-spread comparison with an absolute ceiling, for example K2 spread ≤ 25% of the K1 mean lag on each grid.
   
   The K2 phase-only evidence above would then be re-scored under the amended criteria and recorded as such. Then run the pre-registered Section 4 coupled confirmation unchanged: four cases, logistic kernel, A1 start, about 60 to 100 CPU s.
2. **Report the robust estimators.** Whatever is decided, report E2 (phase-mass front) and E3 (logit reconstruction) alongside E1 in future runs. They are insensitive to the profile deformation that moves the $\phi=0.5$ level.
3. **Keep the scope.** Do not expand to curved 2-D geometries until the coupled behaviour of the chosen kernel is confirmed.
