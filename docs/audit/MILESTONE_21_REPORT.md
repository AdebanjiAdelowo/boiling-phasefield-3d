# M21 report: opt-in face normal of the 1-D phase operator (KD-3)

**NO-GO.** Candidate B (the bounded sign normal) passed G0–G4 but **failed G5** on all three grids. The amended selection rule makes A ineligible and forbids retuning, so no option is selected. **Defaults are unchanged.** The `normal=` keyword stays opt-in, with `"legacy"` as the default.

**Recommendation: NO-GO for proposing a 2-D/3-D port.** `ac_rhs_2d` and `ac_rhs_3d` keep KD-3 (Amendment A4).

## Provenance

| Item | Commit |
|---|---|
| Protocol | `61804a3` |
| Amendment A (before any code or run) | `e9304d4` |
| Code, tests and harness | `d31047d` |

- **Gate artifact:** [`milestone_21.json`](../../scripts/heatflux_audit/results/milestone_21.json). It records commit `d31047d` and a clean `src/` tree.
- **Harness:** `.venv/bin/python -m scripts.heatflux_audit.m21 --cpu-cap 2780 --suite-cpu 91.17`. Zero warnings were raised.
- **Development smoke before the gated run.** A short B run with seeded bumps at $N_x=100$, 6 s, reached a seeded difference of 1.9e-12. This was seen before the gated run. No threshold or setting was changed after it.

## Gate table

| Gate | Scope | Result | Values |
|---|---|---|---|
| **G0** suite | full CPU suite | PASS | 178 passed, 3 xfailed, 1 warning: the 169/3/1 baseline plus 9 new tests. Golden values unchanged. |
| **G0** bitwise | `phase_rhs_1d`, 101 states | PASS | The default and `"legacy"` calls are bitwise equal to the shipped expression. |
| **G0 / A5** | legacy M19 rerun, 5 grids + Case A | PASS | Zero metric mismatches against `milestone_19.json` on the M20 D1 keys. |
| Pilot | 2,000 steps at $N_x=200$, B | PASS | $4.6\times10^{-4}$ s/step. Projected 1,823 s plus 159 s spent, within the 2,780 s budget. |
| **A control** G2 | $N_x=100$, 300 s | FAIL | The far-field maximum reached 4.14e-9 at 299 s, against a bound of 4.12e-9. |
| **A control** G1 | $N_x=100$ | FAIL | 296 of 331 records non-monotone, the first at 12 s. |
| **A control** G3(a) | $N_x=100$ | pass | $\max\lvert s_A-s_{\mathrm{legacy}}\rvert=4.2\times10^{-17}$ m |
| **B G2** | $N_x=100,141,200$, 300 s | **PASS** | Maximum far-field $\phi$ 1.15e-9, 1.26e-9 and 1.75e-9, against 4.12e-9. Every maximum occurs at the first record, the initial logistic tail. End values 5.2e-10, 6.7e-10 and 7.7e-10. |
| B G2-rate (reported) | | | $\lambda$ = 7.7e-5, 5.6e-5 and 9.4e-5 s⁻¹, each with standard error about 3.8e-4. Every 95 % CI contains 0 and $R^2<10^{-3}$, so there is no measurable trend. Classified as decaying, unclassified and decaying. |
| **B G1** | all B G2 and G3 records | **PASS** | 0 violations in 1,127 records. |
| **B G3(a)** | 5 grids + Case A | **PASS** | Front trace against legacy: at most 2.9e-16 m ($N_x=400$), and at most 6.3e-17 m elsewhere, against 1e-9. |
| **B G3(b)** | M19 A6 on the front | **PASS** | Order 2.059 [2.035, 2.084], identical to M19. |
| **B G3(c)** | Case A | **PASS** | 1.90e-7, 3.17e-7 and 3.79e-7 m, against 6.35e-7. |
| **B G4**, M19 gates | A1, A4–A7 | **PASS** | A6 orders: front 2.059, wall 2.002, latent 1.979, sensible 1.952. A7 exact checks pass. A1 is bitwise at 40 s with the late-time bound met. A5 is reported only: pointwise flux order 0.51, RMS 1.47, as in M19. |
| **B G4**, Stage 1′ (Amendment B) | 15 runs | **PASS** | D1 (against B's own M19 rerun, with arrays bitwise at 100 and 141), R1–R4, exact checks including T1′, T9–T12 accuracy, D2′, D3a–c. |
| **B G5** | seeded bumps, 60 s | **FAIL** | Peak seeded difference at 60 s: **4.36e-11** at $N_x=100$ (×43.6), **3.03e-10** at 141 (×303) and **1.27e-8** at 200 (×12,700), against 2e-12. All exact checks held. |
| Legacy control | $N_x=100$, 300 s | (recorded) | The far-field maximum crossed 4.12e-9 at 43 s and reached **1.35e-4** by 300 s. Classified exponential, $\lambda=0.034$ s⁻¹ over the last 150 s. 287 of 300 records non-monotone. |

## What G5 shows

- **Growth.** The seeded difference grows roughly exponentially from the first seconds. Over 10–50 s the rates are about 0.06 s⁻¹ ($N_x=100$), 0.09 s⁻¹ (141) and 0.15 s⁻¹ (200). That is about $\propto1/\varepsilon$, and close to the legacy KD-3 rates (0.064 and 0.127 s⁻¹).
- **The bumps persist.** Three interior local maxima remain at the end on every grid.
- **Mass.** The seeded-minus-unseeded phase sum at 60 s is about half the seeded mass on each grid. All the exact mass and energy checks pass, so the other half is not lost. The harness does not resolve where it went, and this was not investigated.
- **Interpretation, within what was measured.** Removing the small-gradient attenuation stops the far-field tail from *becoming* non-monotone: B passes G1 and G2. But once a non-monotone low-level perturbation is present, full sharpening concentrates and grows it at about the KD-3 rate.
  - So the second stage of the KD-3 mechanism does not depend on the regularisation.
  - A fix must also control how sharpening acts on low-level non-monotone fields, for example by suppressing sharpening below a $\phi$ level or by a different flux form.
  - **Neither is proposed here without approval.**
- **Outflow (G4, reported).** Through B, the Stage 1′ outlet phase outflow falls from 1.7e-13 ($r=0.1$, $N_x=100$, legacy) to 2.7e-30. At $N_x=400$ it falls from 1.2e-15 to 1.2e-111.

## Selection and decision

- A is a control and not eligible. It failed G1 and G2 in any case.
- B failed G5.
- Per Amendment A1, M21 is **NO-GO**. Nothing is retuned and A is not substituted.
- **2-D/3-D port: NO-GO.** No tested normal form controls both stages of KD-3.

## Cost

| Item | CPU s |
|---|---:|
| G0 suite | 91.2 |
| Gated harness (G0 bitwise and legacy rerun 158.4, pilot 0.9, A control 74.7, B G2 570.0, B G3 175.9, B G4 435.3, B G5 100.2, legacy control 71.2) | 1,586.8 |
| Final suite (178 passed, 3 xfailed, 1 warning) | 99.2 |
| Development smoke (not timed; estimated) | ~15 |
| **Total** | **≈ 1,792 of 3,000** |

## Unchanged

- Defaults and golden values.
- `ac_rhs_2d` and `ac_rhs_3d`.
- The KD-2 projection. M20 Stage 2 stays on hold.
- The KD-2 option (i) verification stays gated on a KD-3 fix ([design note addendum](M20_KD2_DESIGN_NOTE.md)), and no such fix is qualified.
