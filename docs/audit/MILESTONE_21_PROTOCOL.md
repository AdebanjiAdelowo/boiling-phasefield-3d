# M21 protocol: opt-in fix for KD-3 in the 1-D phase operator (preregistered; nothing run)

**Status.** Written and committed before any M21 code or run. Nothing in `src/` is changed by this document. Amendments are allowed only before the first gated run, and must be committed separately with their reason. After the first gated run, nothing is re-scored or retuned.

**Context.** [KD-3](KNOWN_DEFECTS.md#kd-3-far-field-phase-field-growth-from-the-regularised-interface-normal-m20-diagnostics):

- `phase_rhs_1d` regularises the interface normal as $\phi_x/\sqrt{\phi_x^2+10^{-14}}$. That attenuates sharpening wherever $|\phi_x|\lesssim10^{-7}$ m⁻¹.
- The far-liquid $\phi$ then grows exponentially on the M19 route, at 0.064 s⁻¹ ($N_x=100$) and 0.127 s⁻¹ ($N_x=200$).
- An in-memory regularisation of $10^{-60}$ removed the growth and left the front unchanged to 13 digits.

M21 is the prerequisite for verifying the KD-2 option (i) ([design note, addendum](M20_KD2_DESIGN_NOTE.md)). M20 Stage 2 stays on hold.

## 1. Scope

- **In scope.**
  - `src/stefan1d.phase_rhs_1d`, through an opt-in keyword.
  - Its use by the planar route (`src/planar_heatflux.py`) through a new `PlanarCutCellOptions` field.
  - The M19 and M20 Stage 1′ harnesses, which pass that field through.
- **Out of scope.**
  - `ac_rhs_2d` and `ac_rhs_3d`. They carry the same regularisation, but the 2-D bubble showed no growth over its 8 ms run length (KD-3, 2-D exposure check), and no 2-D or 3-D long-horizon case is verified.
  - Any default change.
  - Any golden-value change.
  - The KD-2 projection.

## 2. Candidates (the only two; no others are run)

The flux keeps its current form, $J_f=\gamma\,[\varepsilon\,\delta\phi_f-\phi_f(1-\phi_f)\,n_f]$. Only the face normal $n_f$ changes, with $\delta\phi_f=(\phi_{i+1}-\phi_i)/\Delta x$.

| Keyword value | Face normal $n_f$ | Rationale | Fixed parameter |
|---|---|---|---|
| `"legacy"` (**default**) | $\delta\phi_f/\sqrt{\delta\phi_f^2+10^{-14}}$ | Unchanged. Bitwise the shipped operator | none |
| `"scaled"` (candidate A) | $\delta\phi_f/\sqrt{\delta\phi_f^2+(\eta/\varepsilon)^2}$ | Dimensionless regularisation scaled with the interface width. Attenuation now starts at a fixed $\phi$ level, about $\eta$, independent of $\varepsilon$ and of units. | $\eta=10^{-14}$, fixed here and not tuned |
| `"bounded"` (candidate B) | $\operatorname{sign}(\delta\phi_f)$, with $n_f=0$ where $\delta\phi_f=0$ exactly | The limit of the regularised normal as the regularisation goes to 0. $\lvert n_f\rvert\le1$, with no small-gradient attenuation and no parameter. The $10^{-60}$ counterfactual of M20 is a numerical proxy for it. | none |

For comparison, the shipped $10^{-14}$ m⁻² corresponds to $\eta\approx3\times10^{-10}$ at $\varepsilon=3$ mm and $1.5\times10^{-10}$ at $\varepsilon=1.5$ mm. So it varies with the grid.

**Conservation.** Both candidates keep the face-flux form with zero end fluxes. So with no source, $\sum\phi$ stays conserved as an algebraic identity, as now. Neither changes the source term.

**API (to be implemented only after this protocol is approved).**

- `phase_rhs_1d(phi, mdot_vol, gamma, p, normal="legacy")`
- `PlanarCutCellOptions(phase_normal="legacy")`

Any other value raises `ValueError`. With the default, the code path is textually the current expression, and the gate G0 checks it bitwise.

## 3. Cases

- **M19 case.** Roccon §3.2 properties, $L_x=0.2$ m, $N_y=4$, $\gamma=0.1$ m/s, $\varepsilon=1.5\Delta x$, $\Delta t=5\times10^{-4}(\Delta x/1\text{ mm})^2$ s, start at $t_0=24.7$ s from exact cell averages, matched density, zero end fluxes. Exactly as `scripts/heatflux_audit/m19.py`.
- **Long-horizon case (new).** The M19 case run to $t_0+300$ s (324.7 s) on $N_x\in\{100,141,200\}$.
  - At 324.7 s the front is at 55.2 mm, and $s+20\varepsilon\le115$ mm $<L_x$ on all three grids, so the far region exists throughout.
  - $\phi$ is recorded every 1.0 s of elapsed time.
- **Stage 1′ case.** The M20 harness under Amendment B, at $r\in\{1,0.1,10^{-3}\}$ and $N_x\in\{100,141,200,283,400\}$, unchanged except that the option is passed through.

The far region is $F(t)=\{x\ge s(t)+20\varepsilon\}$, as in the M20 diagnostics. $m(t)=\max_F\phi$.

## 4. Gates (per candidate; thresholds fixed here)

**G0. Defaults unchanged** (run once, before any candidate).

- The full CPU suite returns the current baseline: 169 passed, 3 strict expected failures, 1 warning.
- All golden values are unchanged.
- `phase_rhs_1d(..., normal="legacy")` and the call without the keyword are bitwise equal to the shipped function on the M19 initial state and on 100 random states.
- `run_2d` with `PlanarCutCellOptions()` reproduces the stored M19 $N_x=100$ records with exact float equality.
- Failure: **stop M21**. No candidate is run.

**G1. Monotone far-field tail.**

- At every record of every long-horizon and M19 run, $\phi$ over $F$ is non-increasing in $x$: $\phi_{i+1}\le\phi_i$ in exact arithmetic on the stored values, with no interior local maximum.
- The count of violations and the first violating record are reported.
- Pass: zero violations on all grids.

**G2. Far-field $\phi$ bounded or decaying over 300 s, with the grid trend of the rate.** This uses the long-horizon case on three grids.

- **(a) Bounded.** $m(t)\le2\,\phi_{\mathrm{tail}}$ at every record on every grid. Here $\phi_{\mathrm{tail}}=\operatorname{expit}(-20)=2.06\times10^{-9}$ is the exact logistic value at $s+20\varepsilon$.
- **(b) Rate.**
  - Fit $\ln m$ against $t$ over the last 150 s on each grid, giving the rate $\lambda_N$ with its 95 % CI.
  - Pass if the upper CI bound of $\lambda_N$ is $\le10^{-4}$ s⁻¹ on every grid. For comparison, the legacy rate is 0.064 s⁻¹ at $N_x=100$.
  - Where $m$ underflows to 0, it is recorded as 0 and counts as decaying. The fit then uses only records with $m>0$; if fewer than 10 remain, (b) passes as decaying.
- **(c) Grid trend.**
  - Report $\lambda_N$ against $\varepsilon$ on the three grids, with the log-log slope where all three are positive.
  - Pass if $\lambda_N$ does not increase under refinement beyond its CI: $\lambda_{200}\le\lambda_{100}+$ the half-width of the CI of $\lambda_{100}$, or all three are $\le0$.
- The classification of M20 diagnostic 2 is also reported (saturating, exponential, algebraic or unclassified), with "decaying" if $m$ at the end is below $m$ at $t_0+150$ s.
- **Legacy control (recorded, not gated).** The legacy operator on the same long-horizon case at $N_x=100$ only, so the candidates are compared with the shipped behaviour over the same 300 s.

**G3. Front unchanged against M19, within the M19 tolerances.** Rerun the M19 refinement set (5 grids to 40 s) and Case A ($N_x=200$ to 60 s) through the candidate.

- **(a)** $\max_t|s_{\mathrm{cand}}-s_{\mathrm{M19}}|\le10^{-9}$ m, the M19 front floor, on every grid and in Case A, at every stored record.
- **(b)** The M19 accuracy gate (Amendment A6) on the front, recomputed for the candidate: $e\le2e_{\min}(h/h_{\min})^2+f$, with the fitted order in [1.7, 2.5].
- **(c)** Case A front errors $\le6.35\times10^{-7}$ m at 28, 40 and 60 s.
- The front differences against M19 are reported per grid, whether or not they pass.

**G4. All M19 and Stage 1′ gates rerun through the opt-in path, with the registered thresholds unchanged.**

- **M19.** A1 (Case A determinism and late time), A4 (regrouping log), A5 diagnostics (reported, not gated, as in M19), A6 (wall, latent and sensible heat, and front, as in G3), A7 exact checks (energy, impulse and mass within $4nuX$, temperature bound, single crossing per row, bitwise row identity, no reversal, no positivity exception).
- **M20 Stage 1′ under Amendment B.**
  - R1–R4 (reference only; rerun for completeness).
  - The pilot.
  - T1′ and T2–T12.
  - D2′, D3a–D3c.
  - D1, with "M19" read as the candidate's own M19 rerun from G3. D1 becomes: ratio 1 through the candidate reproduces the candidate's M19 rerun bit for bit.
  - The registered thresholds are not re-derived. Where a bound depends on the outlet phase outflow (T1′, D2′), the booked outflow of the candidate run is used, as Amendment B defines.
- **Reported, not gated:** the outlet phase outflow per Stage 1′ run, against the legacy values in `milestone_20_stage1prime.json`.

**Selection, fixed here.**

- If both candidates pass G1–G4, select **B** (no parameter), and report A in full.
- If exactly one passes, select it.
- If neither passes, M21 is **NO-GO**. Nothing is retuned, including $\eta$. A new protocol is needed.
- Selection does not change any default. Changing a default is a separate decision.

## 5. Execution order and stop conditions

1. Implement the keyword, the options field and the harness pass-through. Add the tests:
   - legacy bitwise
   - $\sum\phi$ conservation for each candidate, to round-off over 100 steps
   - `ValueError` for an unknown value
   - $|n_f|\le1$
2. **G0.** On failure, stop M21.
3. **Pilot.** Time 2000 steps at $N_x=200$ per candidate, and project the full CPU cost. If the projection exceeds the ceiling (§6), stop with an exact command list and leave the runs PENDING.
4. Per candidate, in this order: G2 at $N_x=100$; G2 at 141 and 200; G1 (on the stored records); G3; G4.
   - An exact-check failure (A7, T1′ or T2–T8) stops that candidate.
   - A failed G2(a) or G2(b) at $N_x=100$ stops that candidate before the finer grids are run. Its result is reported.
   - Warnings are recorded and never suppressed.
5. Run the legacy control. Run the full suite again: the baseline plus the new tests, and the warning count unchanged.
6. Write the report. It contains no re-scoring, and every gate value is stored in `scripts/heatflux_audit/results/milestone_21*.json`, with the commit and a clean-tree flag.

## 6. CPU estimate and ceiling

These estimates are based on the measured M19 and M20 cost of about $4.7\times10^{-4}$ CPU s per route step: 143.6 s for 307,727 M19 steps, and the M20 pilot at $4.8\times10^{-4}$ s per step.

| Item | Steps | CPU s |
|---|---:|---:|
| G0 (suite plus bitwise checks) | | 100 |
| Pilot, both candidates | 4,000 | 5 |
| G2, per candidate: $N_x=100$ (150,000), 141 (298,500), 200 (600,000) | 1,048,500 | 495 |
| G3, per candidate: M19 set plus Case A | 307,727 | 145 |
| G4, per candidate: Stage 1′ gated harness (M20 measured) | | 375 |
| Legacy control, $N_x=100$ to 300 s | 150,000 | 70 |
| Final suite | | 95 |
| **Total, both candidates** | | **≈ 2,300** |

**Ceiling: 3,000 CPU s**, CPU only, with no GPU or MPS. Recording every 1 s and the far-region scan are included at about 5 % overhead. Memory is under 1 GB and no download is needed. If the pilot projects more than 3,000 s, the runs are left PENDING with exact commands.

## 7. What M21 does not establish

- Anything about `ac_rhs_2d` and `ac_rhs_3d` over long horizons.
- Unequal-density projection behaviour (KD-2).
- Curved interfaces (KD-1).
- Any physical claim beyond the matched-density planar benchmark.

---

## Amendment A (after review, before any M21 code or run)

Where this amendment and §§1–7 above conflict, this amendment governs. Nothing has been implemented or run.

### A1. Candidate A becomes a control, run on $N_x=100$ only

- **What the review said.** As specified, A raises the attenuation threshold from about $10^{-7}$ to about $10^{-7}/\varepsilon$ m⁻¹ (about $7\times10^{-5}$ at $\varepsilon=1.5$ mm). That is the opposite direction from the $10^{-60}$ diagnostic.
- **What the specification in §2 actually gives.** The regularisation term is $(\eta/\varepsilon)^2$ with $\eta=10^{-14}$, so the gradient threshold is $\eta/\varepsilon$:
  - $6.7\times10^{-12}$ m⁻¹ at $\varepsilon=1.5$ mm, and $3.3\times10^{-12}$ m⁻¹ at 3 mm;
  - in $\phi$ terms ($|\phi_x|\approx\phi/\varepsilon$ in the tail), attenuation starts at $\phi\approx\eta=10^{-14}$, against about $1.5\times10^{-10}$ to $3\times10^{-10}$ for the shipped form.

  So §2's A *lowers* the threshold, in the same direction as the $10^{-60}$ diagnostic but less far: that diagnostic's $\phi$ threshold is about $10^{-33}$. The review's figure corresponds to $\eta^2=10^{-14}$, which is not what §2 specifies. A still attenuates sharpening below a finite level, so the KD-3 mechanism could recur at $\phi\sim10^{-14}$.
- **Decision.** The review offered two choices, and this amendment takes the second. **A is kept as a control, not eligible for selection,** and is run on $N_x=100$ only.
  - **Gates run for A:** G1 and G2 at $N_x=100$ over 300 s, plus G3(a) at $N_x=100$ (to 40 s).
  - **Not run for A:** G3(b), G3(c), G4 and G5.
  - **No outcome is predicted.** Its result is reported, not used for selection.
  - $\eta$ stays $10^{-14}$, unchanged and untuned.
- **Selection (replaces §4 "Selection").** Only B is eligible.
  - B passes G0–G5: **GO for B as an opt-in option.** No default changes.
  - B fails any of them: M21 is **NO-GO**. Nothing is retuned, and A cannot be substituted.

### A2. G2: the absolute bound is the primary gate; the rate is secondary

This replaces G2(a)–(c).

- **G2 (gate).** $m(t)\le2\,\phi_{\mathrm{tail}}$ at every record, on every grid run, over 300 s.
  - $m(t)$ is the maximum of row-0 $\phi$ over the cells whose centres satisfy $x\ge s+20\varepsilon$, where $s=\Delta x\sum\phi$.
  - $\phi_{\mathrm{tail}}=\operatorname{expit}(-20)=2.06\times10^{-9}$, the exact initial logistic value at the far-region boundary.
- **G2-rate (reported, not gated).**
  - On each grid, $\lambda_N$ from a least-squares fit of $\ln m$ against $t$ over the last 150 s, using records with $m>0$. It is reported with its standard error and 95 % CI.
  - The grid trend: $\lambda_N$ against $\varepsilon$, and the log-log slope with its CI where all values are positive.
  - The M20 classification, plus "decaying".
- **Records.** Every $\mathrm{round}(1\,\mathrm{s}/\Delta t)$ steps, using the route callback. On $N_x=141$ that interval is 0.99996 s. The seeded and unseeded runs (A3) use identical step indices.

### A3. New gate G5 (B only): low-level non-monotone perturbations

A sign normal applies full-strength sharpening to any bump, however small. G5 checks that this does not amplify seeded far-field bumps.

- **Initial state.** The M19 exact cell-averaged state at $t_0$, plus three Gaussian bumps added to every row: $10^{-12}\exp[-(x_i-x_k)^2/(2\varepsilon^2)]$ at cell centres $x_i$, with $x_k=s_0+\{30,40,50\}\,\varepsilon$.
  - At $N_x=100$ these lie at 105, 135 and 165 mm. They stay beyond $s+20\varepsilon$ over 60 s, since the front reaches 28 mm.
  - The rows stay identical. The front shifts by less than $10^{-14}$ m.
- **Run.** The B route for 60 s on $N_x\in\{100,141,200\}$.
- **Metric.** $b(t)=\max_x|\phi_{\mathrm{seeded}}-\phi_{\mathrm{unseeded}}|$ on row 0 at the same step. The unseeded field is the B G2 run, recorded at the same step indices.
- **Pass.** $b(t)\le2\times10^{-12}$ at every record (about every 1 s) on all three grids. "Decaying" means $b(60\,\mathrm{s})<10^{-12}$; otherwise the result is "bounded".
- **Reported.**
  - $b(60\,\mathrm{s})/10^{-12}$ per grid;
  - the number of interior local maxima of $\phi_{\mathrm{seeded}}$ beyond $s+20\varepsilon$, at the start and the end;
  - the conserved seeded mass, which the face-flux form keeps exactly.
- **Note.** Bump mass cannot decay, because of conservation. Bounded here means the peak is not amplified by more than a factor of 2.

### A4. ac_rhs_2d and ac_rhs_3d keep KD-3 after M21

- M21 changes only `phase_rhs_1d`, behind an opt-in keyword. `ac_rhs_2d` and `ac_rhs_3d` keep the absolute $10^{-14}$ regularisation, and therefore KD-3, whatever M21 concludes.
- Porting the fix to 2-D and 3-D is a **separate milestone**, with its own protocol and gates: the 2-D bubble golden values, the 3-D tests, and a long-horizon 2-D case.
- M21's report states only GO or NO-GO for *proposing* that milestone.

### A5. G3(a) baseline and G0 scope (clarification)

- **Baseline.** Stored M19 results do not retain the per-record front values. So the legacy M19 set (5 grids and Case A) is rerun first in this run.
  - Its metrics must equal the stored `milestone_19.json` values exactly, on the same keys as M20 D1. This extends G0 to all grids; failure stops M21.
  - G3(a) then compares the full per-step front traces, $\max_n|s^n_{\mathrm{cand}}-s^n_{\mathrm{legacy}}|\le10^{-9}$ m.
- **G1** is evaluated on the G2 records and on records about every 0.5 s of the G3 runs, also taken through the callback.

### A6. Revised execution order and CPU estimate

1. Code and tests.
2. **G0.** Suite, then the bitwise checks, then the legacy M19 rerun.
3. **Pilot:** 2,000 steps at $N_x=200$ with B, projecting the remainder.
4. **A control:** G2 and G1 at $N_x=100$, then G3(a) at $N_x=100$.
5. **B:**
   - G2 at $N_x=100$. If it fails, stop B.
   - G2 at 141 and 200.
   - G1.
   - G3 (the 5 grids and Case A).
   - G4 (Stage 1′ under Amendment B, with D1 read as in §4).
   - G5.
6. **Legacy control:** 300 s at $N_x=100$.
7. **Final suite.**

| Item | CPU s |
|---|---:|
| G0: suite plus bitwise checks | 100 |
| G0 / A5: legacy M19 rerun (5 grids plus Case A) | 145 |
| Pilot | 5 |
| A control: G2 at $N_x=100$ (150,000 steps) plus G3(a) at $N_x=100$ | 75 |
| B: G2 on 3 grids (1,048,500 steps) | 495 |
| B: G3 | 145 |
| B: G4 | 375 |
| B: G5 (209,700 steps) | 100 |
| Legacy control, 300 s at $N_x=100$ | 70 |
| Final suite | 95 |
| **Total** | **≈ 1,605** |

- **Ceiling:** 3,000 CPU s, unchanged, with the pilot-run rule.
- The gated harness runs under a CPU timer set to 3,000 s minus the G0 suite CPU minus a 110 s reserve for the final suite.
- If the pilot projection plus the CPU already spent exceeds that budget, the remaining items are left PENDING with exact commands.
