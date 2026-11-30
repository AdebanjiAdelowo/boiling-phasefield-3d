# M20 report: Stage 1 STOPPED (NO-GO for Stage 2)

**Outcome.** Stage 1 stopped at its first $r<1$ run under stop condition §7.3. The trigger was an exact check, the energy and impulse residuals (T1), at $r=0.1$, $N_x=100$. The cause is a mis-specified protocol assumption about the outlet phase flux, not an error in the thermal operator. Following §7.8, nothing is re-scored or retuned. **Stage 2 is not started.** `src/` is unchanged, and so are the defaults and the strict expected failures.

Protocol: [MILESTONE_20_PROTOCOL.md](MILESTONE_20_PROTOCOL.md), Amendment A. Harness: `scripts/heatflux_audit/m20.py`. Results: `scripts/heatflux_audit/results/milestone_20_stage1.json`.

## F1 (resolved before Stage 1): known limitation KD-2 (wording revised after review)

- **What the code does.** It applies Roccon's Eq. 3, $\nabla\cdot(\rho\mathbf u)=\dot m'''(1-\rho_v/\rho_l)$, in a momentum projection, with $\dot m'''$ normalised to the surface rate.
- **Derivation.** Integrated across a planar interface, $\nabla\cdot(\rho\mathbf u)$ gives the jump $[\rho u]$:
  - when vapour is displaced through the boundary, the jump is $\dot m''(1-r)$, which the source matches;
  - when liquid is displaced through an outlet, the jump is $\dot m''(1-r)/r$, so the source is short by a factor $\rho_l/\rho_v$. This is the M20 case.
- **This is a limitation of this code's use of the equation.** The paper's own §3.2 setup may differ: whether the flow was solved, the densities, the frame, or the boundary treatment. That has not been determined.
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
| **T1**: energy and impulse | $r=0.1$, $N_x=100$ | **FAIL** | Energy residual $1.672\times10^{-9}$ and impulse $1.671\times10^{-9}$ J/m², against $4nuX\approx3\times10^{-12}$ |
| T2–T8 | same run | pass | Mass closure with outflow $2.7\times10^{-17}$. Minimum superheat 0, so the temperature bound holds. One crossing per row; rows identical; no reversal; liquid sensible energy exactly 0. |
| T9–T12: accuracy | | not scored | The stage stopped before the refinement set was complete |
| **D2**: invariance in $r$ | $r=0.1$, $N_x=100$ | **FAIL** | Same regrouping steps. $\max\lvert s_r-s_1\rvert=1.5\times10^{-13}$ against $5.2\times10^{-12}$ is within the bound, but $\max\lvert T_r-T_1\rvert=5.9\times10^{-11}$ K against $3.4\times10^{-11}$ is not. The fallback does not apply, because the regroupings did not shift. |
| D3a: distortion bound | $r=0.1$, $N_x=100$ | pass | $\Delta D=6.4\times10^{-4}\le U_{\max}/\gamma=2.8\times10^{-3}$ |
| D3b, D3c | | not scored | They need runs that were not made |

## Cause of the stop

- **Matching the residual.** The energy residual equals $\rho_vh_{lv}\times$ (the accumulated outlet phase outflow): $10^4\times1.671\times10^{-13}$ m $=1.671\times10^{-9}$ J/m².
- **How the outflow arises.** Phase that leaves through the outlet reduces the phase-mass front $s$, which is also the thermal front. So $s^{n+1}\ne s^n+\Delta t\,\dot s^n$. The cut-cell operator books the difference as prescribed-motion impulse, and the energy ledger has no outflow term.
- **Wrong assumption.** Protocol §3.1 and A2 assumed an outlet flux of about $2\times10^{-27}$, from the initial logistic tail. That is wrong.
- **What actually happens (diagnostic, not a gate).** Even in the unchanged M19 route at $r=1$, $\phi$ in the far liquid grows from $2.5\times10^{-27}$ to $1.4\times10^{-10}$ by $t_0+15.3$ s at $N_x=100$. The cause is the regularised normal, $\sqrt{\phi_x^2+10^{-14}}$ in `phase_rhs_1d`. It switches the sharpening term off wherever $|\phi_x|<10^{-7}$ m⁻¹, so Allen–Cahn diffusion alone spreads $\phi$ into the liquid.
  - At matched density this is invisible: the end fluxes are zero, and mass and energy close to round-off, as in M19.
  - With an outlet velocity, $\phi\,U\approx1.4\times10^{-10}\times2.8\times10^{-4}$ leaves every second.
  - The resulting error is $\sim10^{-10}$ relative to the stored energy, so it has no practical effect. But it is not round-off, and the gates were registered at round-off.
- **What this does not indicate.** The thermal operator, the reference or the prescribed velocity are not at fault: D1 is bitwise, R1–R4 pass, and T2–T8 pass.

## Possible amendment (for review; not applied)

Either of the following would make the registered exact checks consistent. Each needs approval as a new prospective amendment before any rerun.

- **(a) Zero phase flux at the outlet face.**
  - The liquid leaving carries no vapour; the far-field $\phi\sim10^{-10}$ is a numerical tail. The volume outflow $u_{N_x}$ is unchanged.
  - Advection then telescopes exactly, and $s$ and $T$ are independent of $r$ to round-off, as A2 assumed.
  - The tail level stays reported.
- **(b) Book the outflow.**
  - Add $\rho_vh_{lv}\times$ (outlet phase outflow) to the energy ledger and the impulse, and add the outflow term to the D2 bounds.
  - This keeps the advection fully conservative, but the thermal front then depends on a numerical tail.

**Recommendation: (a)**, with a separate diagnostic that reports the far-field $\phi$ level for each grid and ratio.

## Pre-existing finding recorded for the M19 route (no change)

At matched density, the opt-in route's far-liquid $\phi$ rises to about $10^{-10}$ over 15 s ($N_x=100$), through the regularised normal described above. Mass and energy still close to round-off, and every M19 gate is unaffected. It is recorded here because it matters for any open-boundary extension.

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

## Decision

**Stage 1: STOPPED (§7.3), so NO-GO for Stage 2.** D1 and the reference qualification passed. The stop comes from a wrong outlet-flux assumption in the protocol, not from the thermal method. A rerun needs a reviewed amendment, (a) or (b) above. Stage 2 also remains on hold for KD-2.
