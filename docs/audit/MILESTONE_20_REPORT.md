# M20 report

**Stage 1 NO-GO stands. Stage 1′ passed under Amendment B. Stage 2 remains NO-GO pending KD-2.**

**Outcome.** Stage 1 stopped at its first $r<1$ run under stop condition §7.3. The trigger was an exact check, the energy and impulse residuals (T1), at $r=0.1$, $N_x=100$. The cause is a mis-specified protocol assumption about the outlet phase flux, not an error in the thermal operator. Following §7.8, nothing is re-scored or retuned. **Stage 2 is not started.** `src/` is unchanged, and so are the defaults and the strict expected failures.

Protocol: [MILESTONE_20_PROTOCOL.md](MILESTONE_20_PROTOCOL.md), Amendment A. Harness: `scripts/heatflux_audit/m20.py`. Results: `scripts/heatflux_audit/results/milestone_20_stage1.json`.

## F1 (resolved before Stage 1): known limitation KD-2 (wording revised after review)

- **What the code does.** It applies Roccon's Eq. 3, $\nabla\cdot(\rho\mathbf u)=\dot m'''(1-\rho_v/\rho_l)$, in a momentum projection, with $\dot m'''$ normalised to the surface rate.
- **Derivation.** With vapour on the left and liquid on the right, interfacial mass continuity gives $\rho_v(u_v-\dot s)=\rho_l(u_l-\dot s)=-\dot m''$. Integrating the momentum divergence through the interface gives $[\rho u]=\rho_lu_l-\rho_vu_v=(\rho_l-\rho_v)\dot s$:
  - when vapour is displaced through the boundary, the jump is $-\rho_vu_v=\dot m''(1-r)$, which the source matches;
  - when liquid is displaced through an outlet, the jump is $\dot m''(1-r)/r$, so the source is short by a factor $\rho_l/\rho_v$. This is the M20 case.
- **This is a limitation of this code's use of the equation.** For the paper's §3.2 setup, it has not been determined whether the flow equations were solved, whether densities were matched, or whether the frame or boundary treatment differed.
- **Diagnostic** at $r=0.1$ with the existing code: the source integral is 0.0990 of the exact jump, the projected $u_l$ is 0.0861 of exact, and the domain integral of the projected divergence is 0 (zero mode removed).
- **Details** are in [KNOWN_DEFECTS.md](KNOWN_DEFECTS.md), KD-2, together with which README claims exercise the scaling.

## Stage 1 gate table (execution order A3)

| Gate | Scope run | Result | Values |
|---|---|---|---|
| **D1**: ratio 1 reproduces M19 bit for bit | all 5 grids | **PASS** | Every stored M19 refinement metric was reproduced with exact float equality, with 0 mismatches on every grid. That covers front, wall, latent and sensible errors, pointwise and RMS flux, temperature extremes, energy, impulse and mass residuals, the regrouping logs and the exact checks. At $N_x=100$ and 141, the final $\phi$ and $T$ and the front and flux traces are bitwise equal to a fresh `run_2d(..., planar_cutcell=...)`. |
| **R1**: root | | PASS | Newton against `brentq`: $1.8\times10^{-16}$ relative ($\le10^{-14}$) |
| **R2**: closed-form residuals | | PASS | PDE residual $4.9\times10^{-12}$ ($\le10^{-8}$). Wall, interface value and Stefan condition 0 ($\le10^{-12}$). `StefanReference.temperature` equals Eq. 27 exactly. |
| **R3**: independent forward solve | $r=1,0.1,10^{-3}$ | PASS | Front $1.4\times10^{-13}$ relative at 40 nodes ($\le10^{-8}$); liquid temperature exactly 0 for every $r$ |
| **R4**: global mass identity | | PASS | $1.9\times10^{-16}$ ($\le10^{-13}$) |
| Pilot | $N_x=400$, $r=10^{-3}$ | fits | $4.8\times10^{-4}$ s/step; projection 342 s plus 115 s spent plus the 110 s reserve, within the 790 s cap |
| **T1**: energy and impulse | $r=0.1$, $N_x=100$ | **FAIL** | Energy residual $1.672\times10^{-9}$ and impulse $1.671\times10^{-9}$ J/m², against the registered $4nuX$ bound of approximately $7.23\times10^{-10}$ J/m² |
| T2–T8 | same run | pass | Mass closure with outflow $2.7\times10^{-17}$. Minimum superheat 0, so the temperature bound holds. One crossing per row; rows identical; no reversal; liquid sensible energy exactly 0. |
| T9–T12: accuracy | | not scored | The stage stopped before the refinement set was complete |
| **D2**: invariance in $r$ | $r=0.1$, $N_x=100$ | **FAIL** | Same regrouping steps. $\max\lvert s_r-s_1\rvert=1.5\times10^{-13}$ against $5.2\times10^{-12}$ is within the bound, but $\max\lvert T_r-T_1\rvert=5.9\times10^{-11}$ K against $3.4\times10^{-11}$ is not. The fallback does not apply, because the regroupings did not shift. |
| D3a: distortion bound | $r=0.1$, $N_x=100$ | pass | $\Delta D=6.4\times10^{-4}\le U_{\max}/\gamma=2.8\times10^{-3}$ |
| D3b, D3c | | not scored | They need runs that were not made |

## Cause of the stop

- **Matching the residual.** The energy residual equals $\rho_vh_{lv}\times$ (the accumulated outlet phase outflow): $10^4\times1.671\times10^{-13}$ m $=1.671\times10^{-9}$ J/m².
- **How the outflow arises.** Phase that leaves through the outlet reduces the phase-mass front $s$, which is also the thermal front. So $s^{n+1}\ne s^n+\Delta t\,\dot s^n$. The cut-cell operator books the difference as prescribed-motion impulse, and the energy ledger has no outflow term.
- **Wrong assumption.** Protocol §3.1 and A2 assumed an outlet flux of about $2\times10^{-27}$, from the initial logistic tail. That is wrong.
- **What actually happens (diagnostic, not a gate).** Even in the unchanged M19 route at $r=1$, $\phi$ in the far liquid grows from $2.5\times10^{-27}$ to $1.4\times10^{-10}$ by $t_0+15.3$ s at $N_x=100$. The cause is the regularised normal, $\sqrt{\phi_x^2+10^{-14}}$ in `phase_rhs_1d`. It attenuates sharpening at gradients below about $10^{-7}$ m⁻¹, where diffusion can spread $\phi$ into the liquid.
  - At matched density this is invisible: the end fluxes are zero, and mass and energy close to round-off, as in M19.
  - With an outlet velocity, $\phi\,U\approx1.4\times10^{-10}\times2.8\times10^{-4}$ leaves every second.
  - The resulting error is $\sim10^{-10}$ relative to the stored energy, so it has no practical effect. But it is not round-off, and the gates were registered at round-off.
- **What this does not indicate.** The thermal operator, the reference or the prescribed velocity are not at fault: D1 is bitwise, R1–R4 pass, and T2–T8 pass.

## Options considered after the Stage 1 stop

The original review considered two ways to account for the outlet phase flux.

- **(a) Zero phase flux at the outlet face.**
  - The liquid leaving carries no vapour; the far-field $\phi\sim10^{-10}$ is a numerical tail. The volume outflow $u_{N_x}$ is unchanged.
  - Advection then telescopes exactly, and $s$ and $T$ are independent of $r$ to round-off, as A2 assumed.
  - The tail level stays reported.
- **(b) Book the outflow.**
  - Add $\rho_vh_{lv}\times$ (outlet phase outflow) to the energy ledger and the impulse, and add the outflow term to the D2 bounds.
  - This keeps the advection fully conservative, but the thermal front then depends on a numerical tail.

Amendment B adopted option (b) for Stage 1′.

## Regression and cost

- **Suite:** 169 passed, 3 strict expected failures, 1 warning. That is the merged baseline (164, 3, 1) plus the 5 new tests in `tests/test_m20_stage1.py`; the warning count is unchanged.
- **New tests** (short horizon, CPU only):
  - ratio 1 bitwise equal to the M19 route
  - front, temperatures and regroupings independent of $r$ over 40 steps
  - liquid saturated, and mass closure with outflow
  - kernel-profile velocity divergence equal to the volume source to round-off
  - reference R1 and R4

| Item | CPU s |
|---|---:|
| Development smoke | 0.8 |
| Gated harness (D1 114.2, R1–R4 0.3, pilot 0.2, first $r<1$ run 3.4) | 118.1 |
| Outlet-tail diagnostic | 7.3 |
| New tests (two runs) | 1.6 |
| Full suite | 83.3 |
| **Stage 1 total** | **211.1** of 900 |
| F1 diagnostic (outside the Stage 1 ceiling, A4) | 0.3 |

## Stage 1 decision

**Stage 1 stopped under §7.3.** This is the original NO-GO decision.

## D2 cause

At $r=0.1$, $N_x=100$, the original D2 temperature difference was $5.8824\times10^{-11}$ K against $3.3973\times10^{-11}$ K. The same outlet phase flux that explains T1 also explains D2. The accumulated outflow was $1.6715\times10^{-13}$ m and adding it back to the front difference left a maximum discrepancy of $1.6293\times10^{-14}$ m. The measured maximum front shift times the local Stefan gradient gives $7.3089\times10^{-11}$ K, about 1.24 times the observed difference. The maximum final temperature difference occurred one cell to the vapour side of the front cell. Regrouping steps were identical.

A diagnostic run suppressing only the outlet phase flux reduced the maximum temperature difference to $8.88\times10^{-15}$ K and the front difference to $2.78\times10^{-17}$ m. This counterfactual is recorded in `milestone_20_diagnostics.json` alongside the shipped-flux run.

## Far-liquid phase growth (KD-3)

The unchanged M19 route was run at matched density on two grids. The far-liquid maximum is over $x\ge s+20\varepsilon$. Both grids show exponential growth over the last 30 s of the record, with no saturation observed.

| $N_x$ | Last elapsed sample (s) | Maximum far-liquid $\phi$ | Outlet $\phi$ | Exponential rate (s⁻¹) | Exponential $R^2$ | Algebraic exponent ($R^2$) | Growth in last 20 s |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 60.502 | 1.220e-08 | 5.744e-09 | 0.06436 | 0.9991 | 2.85 (0.9965) | ×3.45 |
| 200 | 60.501 | 4.334e-07 | 2.466e-08 | 0.12706 | 0.9992 | 5.62 (0.9963) | ×11.62 |

The regularised normal attenuates sharpening at small gradients, leaving diffusion dominant in the far-liquid tail. At 60 s on the coarse grid, an in-memory reduction of the regularisation from $10^{-14}$ to $10^{-60}$ reduced the far maximum from $1.185\times10^{-8}$ to $7.505\times10^{-10}$, eliminated 23 interior local maxima, and reduced the outlet $\phi$ from $5.573\times10^{-9}$ to $2.081\times10^{-26}$. The front differed by about $3.5\times10^{-17}$ m. [KD-3](KNOWN_DEFECTS.md#kd-3-far-field-phase-field-growth-from-the-regularised-interface-normal-m20-diagnostics) records the limitation.

## Stage 1′ gate table under Amendment B

Amendment B was committed as `1c325df` after the Stage 1 failure, before the Stage 1′ run. The gate artifact identifies that commit and a clean tracked working tree. All 15 runs covered $r\in\{1,0.1,10^{-3}\}$ and $N_x\in\{100,141,200,283,400\}$. The [gate artifact](../../scripts/heatflux_audit/results/milestone_20_stage1prime.json) contains the per-grid scores, regrouping logs and stop status.

| Gate | Result | Evidence |
|---|---|---|
| D1 | PASS | Zero mismatches with M19 on all five grids. Fresh route comparisons bitwise at 100 and 141. |
| R1 | PASS | Newton / Brent relative difference $1.81\times10^{-16}$. |
| R2 | PASS | PDE relative residual $4.93\times10^{-12}$. Boundary and reference comparison residuals zero. |
| R3 | PASS | Worst 40-node front relative difference $1.40\times10^{-13}$. Liquid temperature exactly zero. |
| R4 | PASS | Global mass identity relative residual $1.92\times10^{-16}$. |
| Pilot | PASS | 119.82 CPU s spent, 371.94 s projected and 110 s reserved. |
| T1′ | PASS | At the original stop case, booked energy and impulse residuals $1.097\times10^{-12}$ and $2.391\times10^{-13}$ J/m², against $7.232\times10^{-10}$ J/m². All runs pass their registered bounds. |
| T2 | PASS | Maximum phase-mass closure residual $5.764\times10^{-15}$ m. |
| T3 | PASS | Minimum superheat 0 K on every run. Highest superheat 9.867 K. |
| T4 | PASS | Single crossing in each row at every record. Rows bitwise identical. |
| T5 | PASS | Zero recorded front reversals. |
| T6 | PASS | Two to nine regroupings per run. Step, time, front, face distance and groups are in the gate artifact. |
| T7 | PASS | All cases finished within the operator's positivity limit without clipping or rescaling. |
| T8 | PASS | Liquid sensible inventory identically zero. |
| T9 | PASS | Front error fit order 2.059 (95% CI 2.03–2.08) at each ratio. |
| T10 | PASS | Wall heat fit order 2.002 (95% CI 1.99–2.02) at each ratio. |
| T11 | PASS | Latent inventory fit order 1.979 (95% CI 1.87–2.09) at each ratio. |
| T12 | PASS | Sensible inventory fit order 1.952 (95% CI 1.72–2.18) at each ratio. |
| D2′ | PASS | Primary branch in all 10 comparisons. At the original stop case, corrected front difference $1.629\times10^{-14}$ m against $5.174\times10^{-12}$ m, and temperature difference $5.882\times10^{-11}$ K against $2.200\times10^{-10}$ K. |
| D3a | PASS | Maximum distortion difference $6.409\times10^{-4}$ at $r=0.1$ and $7.115\times10^{-4}$ at $r=10^{-3}$, below their respective bounds $2.775\times10^{-3}$ and $3.080\times10^{-3}$. |
| D3b | PASS | Five grid ratios span 1.110164–1.110198, within [0.89, 1.39]. |
| D3c | PASS | Finest / 200 ratios are 1.022455 and 1.022486, within [0.5, 2]. |

The pointwise interface-flux order was 0.514 (95% CI −0.38–1.41), with the lower bound below 0.7. The time-RMS flux order was 1.474 (95% CI 1.19–1.76). Both metrics are observational. The harness evaluates aggregate exact checks and D2 at the end of each run, so an exact-check failure detected through those aggregates would stop before the next case. No such failure was recorded. The [per-record far-liquid series](../../scripts/heatflux_audit/results/milestone_20_stage1prime_far_phi.json) was recovered by replaying the committed harness on all 15 cases. The replay reproduced the stored front, wall heat, latent and sensible metrics, energy and impulse residuals, regrouping logs and reported unequal-density maxima exactly. The original gate scores are retained.

## Stage 1′ suite and CPU

The full CPU suite returned **169 passed, 3 xfailed, 1 warning**, matching the 169/3/1 baseline. The gated harness emitted zero warnings.

| Item | CPU s |
|---|---:|
| Gated harness, including D1, reference qualification and pilot | 374.61 |
| Full suite, including M20 tests | 89.88 |
| Per-record series recovery | 328.63 |
| **Stage 1′ total** | **793.12 / 900** |
| D2 and far-field diagnostics outside the Stage 1′ ceiling | 173.83 |

## Stage 2 decision

**NO-GO.** Stage 1′ qualifies the prescribed-velocity thermal and phase harness under Amendment B. KD-2 still blocks the production projection for the liquid-displacement case. The [design note](M20_KD2_DESIGN_NOTE.md) recommends an opt-in open-outlet projection with the discrete continuity source $-(\rho^{n+1}-\rho^n)/\Delta t$. Its compatible face operators would enforce the discrete mass ledger while retaining the constant-coefficient Poisson structure. The proposed verification includes both displacement directions and a static unequal-density interface to measure velocity driven by Allen–Cahn relaxation.

---

## Stage 2 under Amendment C: STOPPED at C3 (static interface)

**Outcome.** The stand-alone projection gates P1–P6 passed. Every C3 static-interface run diverged within 9 to 12 steps, with both phase normals. Following C7.3, no coupled run was made. The cause is the time-lag rule in C1, which I specified, not the projection solver. Nothing is retuned. A corrected scheme needs a new amendment and review.

Protocol: [MILESTONE_20_PROTOCOL.md](MILESTONE_20_PROTOCOL.md), Amendment C. Harness: `scripts/heatflux_audit/m20_stage2.py`, run as `m20 --cpu-cap 1600 --amendment C`. Results: `scripts/heatflux_audit/results/milestone_20_stage2.json`. New module: `src/open_projection.py` (opt-in; nothing imports it by default).

**Disclosure.** Development smoke runs at $N_x=100$, $r\in\{0.1,10^{-3}\}$, 12 to 30 steps, showed the divergence before the gated run. After that, the only harness change made the loop record a non-finite or exploding source ($\max|S_M|>10^{30}$) as a gate failure (`Diverged`) instead of crashing. No gate, threshold or setting was changed.

### Gate table

| Gate | Result | Values |
|---|---|---|
| P6: golden outputs and blob hashes | PASS | The golden test was committed in `6f68fcb`, before any Stage 2 code. `pressure.py`, `flow.py`, `operators.py` and `solver.py` equal their blobs at `d649306`. |
| P1: inversion | PASS | Error / bound at most 0.0031 (32², 64², 128², 256², 4 × 400). $\kappa=5.19\times10^5$ at 4 × 400. |
| P2: manufactured solution | PASS | Fitted order 1.999 on $N\in\{32,64,128,256\}$; every error within its bound. |
| P3′: divergence equals source | PASS | Worst residual / $\tau_P$ = 0.033 over 5 grids × 2 sources × 2 $\mathbf w^*$. |
| P4′: outlet balance | PASS | Worst residual / bound = 0.0011. |
| P5: wall | PASS | Wall-face $w$ exactly 0 in every case. |
| **C3 SI1–SI3: static interface** | **FAIL** | All six runs diverged. `legacy` and `bounded` are identical: step 12 at $N_x=100$, step 11 at 200, step 9 at 400, with $\max\lvert S_M\rvert$ between $10^{37}$ and $10^{45}$ when stopped. |
| Pilot, P10, coupled runs, C4, C5, T-, D- and S-series | not run | Stopped at C3 as registered. |

### Why the C1 scheme diverges

- **The lag.** C1 advects $\phi$ in step $n$ with $u^n$, projected at the end of step $n-1$, then takes the source from the full increment, $S_M=-(\rho^{n+1}-\rho^n)/\Delta t$. That increment includes the advection just done. So the advective flux enters the next momentum field again, and the velocity is then recovered as $u=w/\rho_f$.
- **The feedback.** Linearising, a velocity perturbation $\delta u^n$ returns as $\delta u^{n+1}\approx\big[(\rho_l-\rho_v)\phi/\rho\big]\,\delta u^n$. That factor is about $(\rho_l-\rho_v)/\rho_v$ on the vapour side: 9 at $r=0.1$ and 999 at $r=10^{-3}$.
- **The measurement.** In the smoke runs, the vapour-side source grew by a median factor of 3.9 per step at $r=0.1$ and 9.5 at $r=10^{-3}$. Coupled runs failed when the front left the domain; static runs failed on NaN. The two normals give identical histories, so KD-3 plays no part.
- **What this does not show.** It says nothing against the projection solver (P1–P6 pass), nor against discrete continuity as a target. It shows that this lagged split of continuity is unstable.

### Proposal for a corrected scheme (not run; for review as a new amendment)

- **The idea.** Keep exact discrete continuity, but take the advective flux from the same step's velocity, so that it cancels exactly instead of feeding back.
- **The step.**
  1. Let $A'$ be the non-advective phase rate from `phase_rhs_1d` (source plus Allen–Cahn).
  2. Project the volume velocity in the same step with $D\mathbf u=(1-r)A'$, using the same MAC solver.
  3. Advect with that $\mathbf u$: $\phi^{n+1}=\phi^n+\Delta t\,[A'-D(\phi_f\mathbf u)]$, with central $\phi_f$ inside and $\phi_{N_x-1}$ at the outlet (the Stage 1 fluxes).
- **Why it conserves mass exactly.** $\rho_f=\rho_l+(\rho_v-\rho_l)\phi_f$ is the face density of `face_density_x`. Then $\rho^{n+1}-\rho^n=-\Delta t\,D(\rho_f\mathbf u)$ holds to the solve residual, so the P8′ mass ledger stays exact, with no lag and no division by $\rho$.
- **How it relates to the earlier options.**
  - The source part, $(1-r)\dot m'''/\rho_v=\dot m'''(1/\rho_v-1/\rho_l)$, is the §4.1 volume source $S_V$.
  - The Allen–Cahn part, $(1-r)\times$ Allen–Cahn, is the term whose spurious velocity C3 exists to bound. KD-3 reaches it, so C4 and C5 still apply.
  - In the continuum, $D(\rho\mathbf u)=-\partial_t\rho$ with consistent advection reduces to exactly this constraint. So this is option (i) made discretely consistent.
- **Not yet checked.** Its stability and its gate values are untested.

### CPU

| Item | CPU s |
|---|---:|
| Gated harness (P1–P6 0.06, C3 0.02) | 0.10 |
| Development smoke (outside the gated record) | about 3 |
| Full suite after the run | 86.0 |
| **Total** | **about 89 / 1,800** |

**Suite:** 192 passed, 5 xfailed, 1 warning. That is the 178/3/1 baseline plus 14 new tests (7 golden P6, 7 projection) and 2 new strict xfails, which record that the C1 lagged scheme diverges at $r=0.1$ and $10^{-3}$.

### Stage 2 decision

**NO-GO under Amendment C.** `src/open_projection.py` passes its stand-alone gates and stays opt-in. Defaults, golden values and the periodic path are unchanged. KD-2 remains open. The next step is a reviewed Amendment D, either with the corrected scheme above or with another choice.

---

## Stage 2 under Amendment D: STOPPED at C3 (SI1)

**Outcome.** The D1 scheme is **stable**, and P1–P6 passed. The static-interface gate failed on **SI1**: the peak spurious velocity is $4.49\times10^{-4}$ m/s on every grid and with both normals, against the bound $2.42\times10^{-6}$ m/s. SI2 and SI3 passed. Following D8, no coupled run was made. Nothing is retuned.

Results: `scripts/heatflux_audit/results/milestone_20_stage2_D.json`. Command: `m20 --cpu-cap 1600 --amendment D`.

### Development smoke (D7 disclosure; seen before the gated run)

50 steps at $N_x=100$, `legacy`, coupled, 0.1 CPU s:

| $r$ | Values seen |
|---|---|
| 1 | Bitwise equal to the Stage 1 run; $\mathbf u\equiv0$; P7″ and P8″ residuals 0 |
| 0.1 | P7″ 0.016, P8″ step 4.3e-4 and ledger 3.0e-3 (as fractions of their bounds); C5 3.4e-9; $u_{\text{out}}=2.776\times10^{-4}$ against exact $2.775\times10^{-4}$ m/s |
| $10^{-3}$ | P7″ 0.017, P8″ step 4.5e-4 and ledger 2.0e-3; C5 3.4e-9; $u_{\text{out}}=3.081\times10^{-4}$ against exact $3.080\times10^{-4}$ m/s |

No static run was made in the smoke. Nothing was changed after it.

### Gate table

| Gate | Result | Values |
|---|---|---|
| P1–P6 | PASS | As under Amendment C (same solver; re-run). |
| **SI1** | **FAIL** | Peak $\lvert u\rvert$ = 4.4912e-4, 4.4923e-4 and 4.4903e-4 m/s at $N_x$ = 100, 200 and 400, identical for both normals, against $2.42\times10^{-6}$ m/s (×186). |
| SI2 | PASS | The peak at 400 does not exceed the peak at 100; fitted order 1.5e-4, so the peak is flat in $h$. |
| SI3 | PASS | `legacy` / `bounded` ratio 1.000 on every grid. |
| Pilot, P10, coupled runs, P7″–P9′, C4, D5, T-, D- and S-series | not run | Stopped at C3 as registered. |

### What the static velocity is

- **When and where.** The peak is at the **first step**. It sits at the interface and is equal on the vapour and liquid sides. Then it decays: on the vapour side, from 1.7e-4, 1.1e-4 and 6.6e-5 m/s at 0.5 s (for $N_x$ = 100, 200, 400) to 3.6e-9, 4.6e-6 and 1.7e-6 m/s at 15.3 s. The outlet velocity stays at round-off (about 1e-17), so it is a dipole with no net flux, as the design-note addendum predicted. The front drifts by at most 3e-15 m.
- **Cause (labelled diagnostic, not a gate).**
  - The initial cell-averaged logistic profile is not an exact equilibrium of the discrete Allen–Cahn operator. With $\varepsilon=1.5\Delta x$ fixed on every grid, the relative mismatch does not shrink under refinement.
  - At the first step, $\max\lvert A'\rvert$ is 0.054 s⁻¹ at $N_x=100$ and 0.215 s⁻¹ at 400, scaling as $1/\varepsilon$. Its integral across the interface width gives $u\approx4.5\times10^{-3}\gamma$ on every grid.
  - KD-3 plays no part: the two normals are identical to 15 digits.
- **What this means.** The Allen–Cahn term in $S_D=(1-r)A'$ turns the numerical relaxation of the profile into a mixture velocity. At its peak this is about 1.5 times the physical liquid speed, and it is not reduced by refinement at fixed $\varepsilon/\Delta x$. This is exactly the risk C3 was registered to catch.

### CPU and suite

- **Gated harness:** 75.6 CPU s (P1–P6 0.06; C3 75.5). Smoke 0.1. Suite 85.5. **Total about 161 / 1,800.**
- **Suite:** 197 passed, 5 xfailed, 1 warning. That is 192/5/1 plus 5 Amendment D tests: ratio-1 bitwise, short-run P7″/P8″ and outflow speed at two ratios, and short static boundedness at two ratios.

### Stage 2 decision

**NO-GO under Amendment D.** KD-2 remains open. The choices for a further amendment (none to be made without review):

- **(a) Start from the discrete Allen–Cahn equilibrium.** Pre-relax the initial profile at matched density, then gate the induced velocity from that state. This changes the initial state that D1, D2′, S1 and the M19 comparisons share. It also leaves the same mechanism active whenever the profile is disturbed in a coupled run.
- **(b) Drop the Allen–Cahn part from the volume source.** Use $D\mathbf u=S_V=\dot m'''(1/\rho_v-1/\rho_l)$ in the same-step scheme, which is the §4.1 projection.
  - Global mass stays exact, because the conservative Allen–Cahn terms integrate to zero.
  - Local continuity inside the interface is then violated by the Allen–Cahn dipole, and that violation needs its own bound.
  - It matches Roccon's source-only form of Eq. 3, with the KD-2 factor corrected.
  - It removes the static velocity, and with it the KD-3 exposure, by construction. That makes C3 and C4 nearly trivial.

---

## Stage 2 under Amendment E: GO

**Outcome.** Every registered gate passed on all 20 coupled runs (2 ratios × 5 grids × 2 normals) and on P10, with zero warnings. **Stage 2 is GO under Amendment E.** For the planar open-outlet route at $r\in\{0.1,10^{-3}\}$, the projected liquid outflow converges to the analytical $u_l=(1-r)\dot s$ at second order. Global mass closes to round-off, and the thermal results equal Stage 1′ to round-off.

This is the scoped result of E0. It resolves KD-2 for the Roccon §3.2 configuration on the opt-in planar route only. `ns_step_2d`/`ns_step_3d`, the defaults and the README are unchanged.

Results: `scripts/heatflux_audit/results/milestone_20_stage2_E.json`.

### Run history and disclosures

- **First run** (`--cpu-cap 1600`, the registered command). It stopped at the pilot budget check: projection 1,357.5 s plus 64.6 s spent plus the 200 s reserve gives 1,622 s, more than 1,600. Recorded in `39d93a2`.
- **Second run.** With approval, rerun with `--cpu-cap 1700`, still within the 1,800 s ceiling of E7. No gate, threshold, grid, ratio or normal changed. That rerun is the gated record below.
- **E5 smoke** (50 steps, $N_x=100$, `legacy`, seen before both runs):
  - $r=1$: bitwise equal to Stage 1.
  - $r=0.1$: P7‴ 0.043, P8‴ step 3.3e-4 and ledger 3.0e-3 (fractions of their bounds); C5 1.6e-9; $u_{\text{out}}=2.776\times10^{-4}$ against exact $2.775\times10^{-4}$ m/s; E3 $L/[(\rho_l-\rho_v)\dot s]=0.741$.
  - $r=10^{-3}$: P7‴ 0.037, P8‴ step 5.1e-4 and ledger 2.1e-3; C5 1.6e-9; $u_{\text{out}}=3.081\times10^{-4}$ against $3.080\times10^{-4}$ m/s; E3 0.759.
  - Nothing was changed after the smoke.

### Gate table

| Gate | Result | Values |
|---|---|---|
| P1–P6 | PASS | As under Amendments C and D (same solver). |
| C3 / E2 | PASS | The static velocity is identically 0 on all 6 runs, so SI1–SI3 pass by the floor. |
| Ratio-1 base runs | PASS | All 5 grids reproduce every stored M19 metric exactly. |
| P10 | PASS | At $r=1$, $N_x=200$: $\mathbf u\equiv0$; $\phi$, $T$, the front trace and the interface-flux trace are bitwise equal to Stage 1 and M19; zero outflow. |
| T1′, T2–T8 | PASS | All exact checks on all 20 runs. |
| P7‴ | PASS | Worst residual / $\tau_E$ = 0.064. |
| P8‴ | PASS | Worst per-step ratio 1.8e-3; worst ledger ratio 3.0e-3. |
| T9 front | PASS | Order 2.059 (95 % CI 2.03–2.08) at both ratios; error $7.56\times10^{-8}$ m at $N_x=400$. |
| T10 wall heat | PASS | Order 2.002 (CI 1.99–2.02). |
| T11 latent | PASS | Order 1.979 (CI 1.87–2.09). |
| T12 sensible | PASS | Order 1.952 (CI 1.72–2.18). |
| **P9′ outflow** | **PASS** | Order 2.059 (CI 2.03–2.08) at both ratios. Error $6.80\times10^{-8}$ m ($r=0.1$) and $7.55\times10^{-8}$ m ($r=10^{-3}$) at $N_x=400$. |
| D2′ | PASS | Primary branch in all 10 comparisons. Worst corrected front difference $1.8\times10^{-14}$ m against $5.2\times10^{-12}$ m. |
| S1 (B2 rule) | PASS | Primary branch in all 10. Stage 2 against Stage 1′: front at most $1.9\times10^{-15}$ m, temperature at most $8.9\times10^{-13}$ K. The Stage 1′ reruns reproduced their stored metrics exactly. |
| D3a | PASS | $\Delta D$ at most $7.12\times10^{-4}$ against bounds of $2.78\times10^{-3}$ and $3.08\times10^{-3}$. |
| D3b | PASS | Ratios 1.11016–1.11020, within [0.89, 1.39]. |
| D3c | PASS | Finest / 200 ratios 1.0224 at both ratios, within [0.5, 2]. |
| C4a | PASS | `legacy` against `bounded` cumulative outflow: at most $1.8\times10^{-14}$ m, against bounds of $6.8\times10^{-9}$ to $1.3\times10^{-7}$ m. |
| C4b | PASS | Front difference at most $1.7\times10^{-13}$ m against $7.6\times10^{-9}$ to $1.3\times10^{-7}$ m. |
| C4c | PASS | The `bounded` runs pass every exact check, P7‴ and P8‴. |
| D5′ | PASS | Worst $F$ = 1.9e-7 (`legacy`, $N_x=400$) against $10^{-4}$. |

**Reported, not gated.**

- **Pointwise outflow speed.** $\max|u_{\text{out}}-u_l|/u_l$ is 5.0e-3 at $N_x=100$ and 3.0e-3 at 400. The time-RMS is 7.1e-4 at 100 and 9.8e-5 at 400.
- **Interface flux.** The pointwise order is 0.514 (CI −0.38 to 1.41, lower bound below 0.7) and the RMS order 1.474, both identical to Stage 1′.

### KD-3 is visible but small

- **The far-field source ratio** $F$ grows with refinement for `legacy`: from 9.1e-9 at $N_x=100$ to 1.9e-7 at 400. For `bounded` it stays at 1.4e-9 on every grid.
- **The far-field $\phi$** at $N_x=400$ is 9.9e-9 for `legacy` against 1.0e-9 for `bounded`.
- **So this is the KD-3 tail at work.** It is about 500 times below the D5′ bound, and the pairing shows no effect on the outflow or the front beyond $2\times10^{-13}$ m.

### E3: local continuity, reported only

| $r$ | $\max_t L/[(\rho_l-\rho_v)\dot s]$ | at 40 s | time-averaged $L$ (kg m⁻² s⁻¹) |
|---|---|---|---|
| 0.1 | 0.225–0.232 (by grid) | 0.220–0.224 | 5.51e-4 to 5.68e-4 |
| $10^{-3}$ | 0.250–0.256 | 0.244–0.249 | 0.0678–0.0697 |

`legacy` and `bounded` agree to the printed digits.

**Reading.**

- Inside the interface, the Allen–Cahn redistribution of $\phi$ moves mass locally at about a quarter of the physical interfacial mass rate. That mass has no matching momentum flux.
- The effect does not decay over the run and does not change with grid: $\varepsilon/\Delta x$ is fixed, so it is a property of the diffuse model at this resolution of $\varepsilon$.
- It has zero net effect: global mass, outflow, front and every thermal quantity are as gated.
- **It is the cost of option (b).** It matters for any later use in which interface momentum, rather than the planar kinematic outflow, enters, for example `ns_step_2d`/`ns_step_3d` with surface tension.

### CPU

| Item | CPU s |
|---|---:|
| First run (stopped at the pilot) | 64.6 |
| Gated run: P1–P6 0.1, C3 71.8, pilot 0.7, base runs 104.2, P10 17.1, coupled $r=0.1$ 395.2, coupled $r=10^{-3}$ 419.9 | 1,009.0 |
| E5 smoke | 0.1 |
| Full suite | 89.1 |
| **Stage 2 under E, total** | **1,162.8 / 1,800** |

**Suite:** 202 passed, 5 xfailed, 1 warning. That is 197/5/1 plus 5 Amendment E tests: ratio-1 bitwise, static velocity identically zero at two ratios, and the kernel-profile velocity with mass closure at two ratios.

### Stage 2 decision (final)

- **GO under Amendment E.** The opt-in open-outlet route with the source-only volume constraint reproduces the analytical unequal-density Stefan problem with liquid displacement at $r=0.1$ and $10^{-3}$. Outflow, front and heat budgets converge at second order, and global mass closes to round-off.
- **What it does not include.**
  - No default change and no `run_2d` wiring; each would be a separate milestone.
  - No change to the periodic `ns_step_2d`/`ns_step_3d`, which keep KD-2.
  - No mirror configuration.
  - Exact local continuity inside the interface is not claimed (E3).
