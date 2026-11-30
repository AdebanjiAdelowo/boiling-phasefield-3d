# Known defects (parked)

## KD-1. Near-turn regrouping amplification in the cylindrical cut-cell coupling (M18d)

**Status: known defect, parked.** No fix milestone has been started.

- **Where.** The radial coupled method: `src/radial_stefan.py`, driven by the audit-harness phase field `scripts/heatflux_audit/radial_phasefield.py` (M18c). It occurs at reversals where the front **regroups twice inside the ±0.025 s turn window**. That happened on 4 of the 10 near-threshold grids of the [M18d sweep](MILESTONE_18D_REPORT.md).
- **Measured size.**
  - The local near-turn net-flux error was amplified by up to **A = 4.76** (W2, N = 74) and 3.13 (W1, N = 66), against the away-grid second-order trend. The preregistered limit was 3.
  - The absolute error was **at most 2.4×10⁻⁴ W/(m·rad)**, against interface heat flows of about 0.3–1 W/(m·rad).
- **Effect on integrated quantities.** None beyond the scatter band. Accumulated heat, profile and the mass-equivalent front are within 0.96–1.03 of their trends. Reversal timing is within 1.17–1.18 at the amplified grids, a few µs, inside the [0.5, 2] band. Conservation, positivity and the reversal sequence were exact in every run.
- **Not a function of threshold distance alone.** The closest case (δ = 0.0006 cells, W1 at N = 117) also regrouped twice in the window, yet had A = 1.00.
- **Hypothesis (untested).** The amplification is set by how long the wider interface cell ($V=\tfrac32\Delta r$, the maximum first-order coefficient) persists around the zero-speed instant. That duration depends on when the two switches fall relative to the turn.
- **Prerequisite.** This must be resolved, or shown harmless under a preregistered criterion, before **any future curved-interface coupling** is accepted. Candidate directions are a speed-aware or hysteresis regrouping rule with its own conservation and positivity derivation. None is to be implemented without approval.
- **Planar relevance.** The planar operator uses the same regrouping rule. Planar near-turn regroupings were seen in M15, M16 and M18b without exceeding their criteria, but the planar operator has not been tested against this specific amplification criterion.

## KD-2. Expansion-source scaling of the existing projection (F1, M20)

**Status: known defect, recorded. No code change.** `src/`, the README and every existing test are unchanged. The M20 Stage 2 projection is on hold until this is reviewed.

- **Where.** `src/flow.py` `ns_step_2d` and `ns_step_3d`: `mass_src = mdot_vol * (1.0 - p.rho_v / p.rho_l)`, used as $\nabla\cdot\mathbf w$ with $\mathbf w=\rho\mathbf u$, followed by $\mathbf u=\mathbf w/\rho^{n+1}$.
- **What the paper says.** The code implements Roccon (2025), *Acta Mech.* 236, 5623–5638, verbatim. The relevant equations:
  - **Eq. 1** (phase source): $\dot m'''/\rho_v$.
  - **Eq. 2:** $\dot m'''=\dot m''|\nabla\phi|\approx\dot m''\phi(1-\phi)/\epsilon$, with $\dot m'''$ "the vaporization rate per unit volume expressed in kg/m³s, i.e. the amount of liquid that vaporizes in the unit time and per unit volume", and $\dot m''$ in kg/(m² s).
  - **Eq. 3:** $\nabla\cdot(\rho\mathbf u)=\dot m'''(1-\rho_v/\rho_l)$, "by assuming that the liquid and vapor phases are incompressible".
  - **Eqs. 16–20:** $\mathbf w^*=\rho^{n+1}\mathbf u^*$; $\nabla^2p=[\nabla\cdot\mathbf w^*-\dot m'''^{\,n+1}(1-\rho_v/\rho_l)]/\Delta t$; $\mathbf w^{n+1}=\mathbf w^*-\Delta t\nabla p$; $\mathbf u^{n+1}=\mathbf w^{n+1}/\rho^{n+1}$.
  - **Eq. 12:** $\dot m''=(k_v\nabla T_v-k_l\nabla T_l)\cdot\mathbf n/h_{lv}$.
  - Eqs. 9–11 (energy equation and $S_t$) carry no $\dot m$ term besides $S_t$, which the paper neglects for boiling.
- **Derivation (planar, $r=\rho_v/\rho_l$).** For incompressible phases, the general constraint is $\nabla\cdot\mathbf u=\dot m'''(1/\rho_v-1/\rho_l)$. Hence $\nabla\cdot(\rho\mathbf u)=\rho\,\nabla\cdot\mathbf u+\mathbf u\cdot\nabla\rho$, and Eq. 3 is $\rho_v$ times the volume constraint. Integrated across a planar interface, $\int\nabla\cdot(\rho\mathbf u)\,dx=[\rho u]$ is the outflowing phase's density times its velocity:

  | Configuration | Exact $[\rho u]$ | Eq. 3 integral | Eq. 3 / exact |
  |---|---|---|---|
  | Roccon §3.1: liquid at rest, vapour flows out, $\dot m''=\rho_l\lvert V\rvert$ | $\rho_vu_v=\dot m''(1-r)$ | $\dot m''(1-r)$ | 1 |
  | Roccon §3.2 (Stefan) and M20: vapour at rest, liquid displaced, $\dot m''=\rho_v\dot s$, $u_l=(1-r)\dot s$ (Eq. 28) | $\rho_lu_l=\dot m''(1-r)/r$ | $\dot m''(1-r)$ | $r$ |

  So Eq. 3 holds integrally only when the phase leaving through the boundary is vapour. Whenever liquid is displaced, the displacement is too small by a factor $\rho_l/\rho_v$: 10 at $r=0.1$ and 1000 at $r=10^{-3}$. That includes the Stefan problem and a bubble growing in liquid.
- **Paper ambiguity.** Roccon's Fig. 5 reports agreement with Eq. 28 for $u_l$ in §3.2 at $r$ down to $10^{-3}$. That is not possible with Eqs. 3 and 18 as printed. So the published implementation must differ from the printed equations in some way that cannot be determined from the paper.
- **Numerical check (labelled diagnostic, not a gate).** `scripts/heatflux_audit/f1_projection_source.py`, results in `results/f1_projection_source.json`. Roccon §3.2 at $r=0.1$ ($\rho_l=1$, $\rho_v=0.1$), $t=0.5$ s, $N_x=200$, existing library code unchanged:
  - $\int\dot m'''dx/\dot m''=0.990$ (the Eq. 2 normalisation; the 1 % is the logistic tail cut by the wall, $\operatorname{expit}(\delta/\epsilon)=0.990$).
  - The Eq. 3 source integral over the §3.2 exact $[\rho u]$ is **0.0990**, i.e. $\approx r$. Over the §3.1 relation it is 0.990.
  - One `ns_step_2d` call from rest: the jump of $\rho u$ across the interface, $u_l$ implied, over exact is **0.0861**.
  - The domain integral of $\nabla\cdot(\rho\mathbf u)$ after projection is exactly **0.0**, against a source integral of $2.44\times10^{-6}$.
- **Related limitation (already noted, now part of KD-2).** `solve_poisson_2d` and `solve_poisson_3d` set the zero mode to 0. On the periodic path, any net expansion source is therefore replaced by $S-\overline S$, so a net-expanding configuration cannot be represented at all ([HEAT_FLUX_CLOSURE_ANALYSIS](HEAT_FLUX_CLOSURE_ANALYSIS.md), Eq. (3) row; docstring of `test_projection_of_sharp_bubble_source_in_3d_is_no_worse_than_2d`).
- **README verification claims, by whether they exercise this scaling with unequal densities.** Claims are listed, not changed.

  | README claim | Densities | Exercises the Eq. 3 scaling? | Can its evidence detect KD-2? |
  |---|---|---|---|
  | 2-D bubble growth at prescribed rate (`test_bubble_convergence.py`, golden values) | $\rho_l=1000$, $\rho_v=1$ | **Yes.** The projected velocity advects $\phi$ in `run_2d`. | **No.** The metric $R_0+(\dot m/\rho_v)t$ follows from the phase source with the vapour at rest. Whether the agreement depends on the too-small liquid velocity (factor $10^{-3}$) and the removed zero mode is **not determined**. |
  | 3-D spherical bubble: Poisson manufactured-solution convergence | none | No | n/a |
  | 3-D: projection convergence (`test_projection_of_smooth_source_is_consistent_at_second_order`) | arbitrary source | No; it tests the solve against its own right-hand side | n/a |
  | 3-D: sharp-bubble projection parity (`test_projection_of_sharp_bubble_source_in_3d_is_no_worse_than_2d`) | 1000 / 1 | Yes | **No.** It compares $\nabla\cdot(\rho\mathbf u)$ with the same Eq. 3 source (self-consistency) |
  | 3-D: phase-mass identity (`test_run_3d_changes_total_phase_mass_by_exactly_the_integrated_source`) | 1000 / 1 | Indirectly | **No.** Conservative advection makes it velocity-independent |
  | 2-D/3-D extruded consistency (`test_consistency_2d_3d.py`) | 1000 / 1 | Yes, in both | **No.** Both paths share the scaling |
  | 3-D sphere-volume consistency (about 0.1 %, flat in $N$) | 1000 / 1 | Yes | Not determined, as for the 2-D bubble |
  | Matched-density rows (`stefan1d`, cut-cell operators, opt-in planar route, Phase 0 default-path reconstruction) | $\rho_l=\rho_v$ | **No.** $1-r=0$ | n/a |

- **Correct form for liquid displacement.** The volume constraint $\nabla\cdot\mathbf u=\dot m'''(1/\rho_v-1/\rho_l)$ with an outlet. That is what the M20 Stage 2 protocol already registers, as $S_V$ on a MAC grid.
- **Prerequisite.** Before any unequal-density claim beyond the matched-density scope, either show that the bubble claims are insensitive to this scaling under a preregistered criterion, or correct the projection in an opt-in path with its own gates. Neither is to be implemented without approval.
