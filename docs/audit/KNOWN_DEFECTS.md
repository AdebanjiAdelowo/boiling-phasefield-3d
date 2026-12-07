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

## KD-2. This code's use of Roccon Eq. 3 when liquid is displaced through an outlet (F1, M20)

**Status: known limitation of this code, recorded. No code change.** `src/`, the README and every existing test are unchanged. The M20 Stage 2 projection is on hold until this is reviewed.

**Update (M20 Stage 2, Amendment E, 2026-12-06).** An opt-in open-outlet route (`src/open_projection.py`, the same-step source-only volume constraint $D\mathbf u=\dot m'''(1/\rho_v-1/\rho_l)$) passes every Stage 2 gate for the planar liquid-displacement case at $r\in\{0.1,10^{-3}\}$: outflow order 2.059, and global mass exact to round-off ([report](MILESTONE_20_REPORT.md)). It gives up exact local continuity inside the interface: Allen–Cahn redistribution moves mass at about 0.25 of the physical interfacial rate. **The periodic `ns_step_2d`/`ns_step_3d` are unchanged and keep KD-2.** No default changed.

- **Where.** `src/flow.py`, in `ns_step_2d` and `ns_step_3d`, sets `mass_src = mdot_vol * (1.0 - p.rho_v / p.rho_l)`. That is imposed as $\nabla\cdot\mathbf w$ with $\mathbf w=\rho\mathbf u$, and then $\mathbf u=\mathbf w/\rho^{n+1}$.
- **The equations this code adopts.** From Roccon (2025), *Acta Mech.* 236, 5623–5638:
  - **Eq. 1:** the phase source is $\dot m'''/\rho_v$.
  - **Eq. 2:** $\dot m'''=\dot m''|\nabla\phi|\approx\dot m''\phi(1-\phi)/\epsilon$, with $\dot m'''$ in kg/(m³ s) ("the amount of liquid that vaporizes in the unit time and per unit volume") and $\dot m''$ in kg/(m² s).
  - **Eq. 3:** $\nabla\cdot(\rho\mathbf u)=\dot m'''(1-\rho_v/\rho_l)$.
  - **Eqs. 16–20:** $\mathbf w^*=\rho^{n+1}\mathbf u^*$, $\nabla^2p=[\nabla\cdot\mathbf w^*-\dot m'''^{\,n+1}(1-\rho_v/\rho_l)]/\Delta t$, $\mathbf w^{n+1}=\mathbf w^*-\Delta t\nabla p$, $\mathbf u^{n+1}=\mathbf w^{n+1}/\rho^{n+1}$.
  - **Eq. 12:** $\dot m''=(k_v\nabla T_v-k_l\nabla T_l)\cdot\mathbf n/h_{lv}$.
  - Eqs. 9–11 (the energy equation with $S_t$) contain no other $\dot m$ term.
- **Derivation (planar, $r=\rho_v/\rho_l$, incompressible phases).**
  - The interface mass balance gives $\rho_v(u_v-\dot s)=\rho_l(u_l-\dot s)=-\dot m''$. Hence the volume jump is $u_l-u_v=\dot m''(1/\rho_v-1/\rho_l)$, so the volume constraint is $\nabla\cdot\mathbf u=\dot m'''(1/\rho_v-1/\rho_l)$.
  - With $\nabla\cdot(\rho\mathbf u)=\rho\,\nabla\cdot\mathbf u+\mathbf u\cdot\nabla\rho$, the integral across the interface is the jump $[\rho u]=\rho_lu_l-\rho_vu_v$. This depends on which phase moves:

  | Configuration | Exact $[\rho u]$ | $\int\dot m'''(1-r)\,dx$ | Ratio |
  |---|---|---|---|
  | Liquid at rest, vapour leaves through the outlet ($\dot m''=\rho_l\lvert\dot s\rvert$) | $-\rho_vu_v=\dot m''(1-r)$ | $\dot m''(1-r)$ | 1 |
  | Vapour at rest at a wall, **liquid displaced through an outlet** ($\dot m''=\rho_v\dot s$, $u_l=(1-r)\dot s$; the M20 case) | $\rho_lu_l=\dot m''(1-r)/r$ | $\dot m''(1-r)$ | $r$ |

  So, as used in this code (momentum projection, $\dot m'''$ normalised to $\dot m''$), the source gives the correct integrated $\rho u$ jump only when vapour is the phase displaced through the boundary. When liquid is displaced, it is short by the factor $\rho_l/\rho_v$: 10 at $r=0.1$ and 1000 at $r=10^{-3}$.
- **The paper's own setups (not determined).** The paper's §3.2 Stefan setup may differ from this code in ways that change this conclusion, for example:
  - whether the flow equations were solved in that case;
  - whether the densities were matched, or a different frame was used;
  - the treatment of the outlet and of $\dot m'''$ near boundaries.

  This has not been determined, and no statement is made here about the paper's results.
- **Numerical check (labelled diagnostic, not a gate).** `scripts/heatflux_audit/f1_projection_source.py`, results in `results/f1_projection_source.json`. The case is the vapour-at-rest, liquid-displaced configuration at $r=0.1$ ($\rho_l=1$, $\rho_v=0.1$), $t=0.5$ s, $N_x=200$, with the existing library code unchanged:
  - $\int\dot m'''dx/\dot m''=0.990$, the Eq. 2 normalisation. The 1 % is the logistic tail cut by the wall, $\operatorname{expit}(\delta/\epsilon)=0.990$.
  - The source integral over the exact $[\rho u]$ for this configuration is **0.0990**, i.e. $\approx r$. Over the vapour-outflow relation it is 0.990.
  - One `ns_step_2d` call from rest gives the jump of $\rho u$ across the interface, and the $u_l$ it implies, at **0.0861** of exact.
  - The domain integral of $\nabla\cdot(\rho\mathbf u)$ after projection is exactly **0.0**, against a source integral of $2.44\times10^{-6}$.
- **Related limitation, part of KD-2.** `solve_poisson_2d` and `solve_poisson_3d` set the zero mode to 0. On the periodic path, any net expansion source is therefore replaced by $S-\overline S$. This code's periodic projection cannot represent a net-expanding configuration ([HEAT_FLUX_CLOSURE_ANALYSIS](HEAT_FLUX_CLOSURE_ANALYSIS.md), Eq. (3) row; docstring of `test_projection_of_sharp_bubble_source_in_3d_is_no_worse_than_2d`).
- **README verification claims, by whether they exercise this scaling with unequal densities.** The claims are listed here, not changed.

  | README claim | Densities | Exercises the scaling? | Can its evidence detect KD-2? |
  |---|---|---|---|
  | 2-D bubble growth at prescribed rate (`test_bubble_convergence.py`, golden values) | $\rho_l=1000$, $\rho_v=1$ | **Yes.** The projected velocity advects $\phi$ in `run_2d` | **No.** The metric $R_0+(\dot m/\rho_v)t$ follows from the phase source with the vapour at rest. Whether the agreement depends on the liquid velocity (smaller by $10^{-3}$ under this scaling) and on the removed zero mode is **not determined**. |
  | 3-D spherical bubble: Poisson manufactured-solution convergence | none | No | n/a |
  | 3-D: projection convergence (`test_projection_of_smooth_source_is_consistent_at_second_order`) | arbitrary source | No; it tests the solve against its own right-hand side | n/a |
  | 3-D: sharp-bubble projection parity (`test_projection_of_sharp_bubble_source_in_3d_is_no_worse_than_2d`) | 1000 / 1 | Yes | **No.** It compares with the same source (self-consistency) |
  | 3-D: phase-mass identity (`test_run_3d_changes_total_phase_mass_by_exactly_the_integrated_source`) | 1000 / 1 | Indirectly | **No.** Conservative advection makes it velocity-independent |
  | 2-D/3-D extruded consistency (`test_consistency_2d_3d.py`) | 1000 / 1 | Yes, in both | **No.** Both paths share the scaling |
  | 3-D sphere-volume consistency (about 0.1 %, flat in $N$) | 1000 / 1 | Yes | Not determined, as for the 2-D bubble |
  | Matched-density rows (`stefan1d`, cut-cell operators, opt-in planar route, Phase 0 default-path reconstruction) | $\rho_l=\rho_v$ | **No.** $1-r=0$ | n/a |

- **Form needed for liquid displacement.** A source whose integral equals the displaced mass or volume for either configuration. Candidates are compared in [M20_KD2_DESIGN_NOTE.md](M20_KD2_DESIGN_NOTE.md).
- **Prerequisite.** Before any unequal-density claim beyond the matched-density scope, either show that the bubble claims are insensitive to this scaling under a preregistered criterion, or change the projection in an opt-in path with its own gates. Neither is to be implemented without approval.

## KD-3. Far-field phase-field growth from the regularised interface normal (M20 diagnostics)

**Status: known defect, recorded. No code change.**

- **Where.** `src/stefan1d.phase_rhs_1d`, used by the opt-in planar route `src/planar_heatflux.py`. The sharpening flux is $-\gamma\,\phi(1-\phi)\,\phi_x/\sqrt{\phi_x^2+10^{-14}}$.
- **Also present in 2-D and 3-D (code reading, checked after M20).** `ac_rhs_2d` and `ac_rhs_3d` in `src/phase_field.py` use $|\nabla\phi|=\sqrt{|\nabla\phi|^2+10^{-14}}$. This is the same absolute regularisation in m⁻², so the same attenuation applies wherever $|\nabla\phi|\lesssim10^{-7}$ m⁻¹. Exposure over the README run length is measured below.
- **Mechanism (demonstrated).**
  - Wherever $|\phi_x|\lesssim10^{-7}$ m⁻¹, the regularisation attenuates sharpening by $|\phi_x|/\sqrt{\phi_x^2+10^{-14}}$. In the small-gradient limit, Allen–Cahn diffusion $\gamma\varepsilon\phi_{xx}$ dominates and spreads $\phi$ into the liquid.
  - Once that low-level field is non-monotone, sharpening acts again on its bumps and concentrates them, so they grow.
  - **The test:** the unchanged route at $N_x=100$ over 60 s, rerun with only the regularisation lowered to $10^{-60}$ (an in-memory substitution, not a code change):

  | Regularisation | Far-liquid profile | Local maxima | Outlet $\phi$ | Front |
  |---|---|---|---|---|
  | $10^{-14}$ (as shipped) | about $3\times10^{-9}$ background, bump of $1.2\times10^{-8}$ | 23 | $5.6\times10^{-9}$ | identical to 13 digits |
  | $10^{-60}$ | monotone $e^{-x/\varepsilon}$ tail to about $10^{-25}$ | 0 | $2\times10^{-26}$ | identical to 13 digits |
- **Measured growth.** At matched density on the unchanged M19 route, the maximum over $x\ge s+20\varepsilon$ was sampled about every 0.5 s and fit over the last 30 s. The diagnostic JSON retains the sampled trend and the final record.

  | $N_x$ | Last elapsed sample (s) | Maximum far-liquid $\phi$ | Outlet $\phi$ | Exponential rate (s⁻¹) | Exponential $R^2$ | Algebraic exponent ($R^2$) | Growth in last 20 s |
  |---:|---:|---:|---:|---:|---:|---:|---:|
  | 100 | 60.502 | 1.220e-08 | 5.744e-09 | 0.06436 | 0.9991 | 2.85 (0.9965) | ×3.45 |
  | 200 | 60.501 | 4.334e-07 | 2.466e-08 | 0.12706 | 0.9992 | 5.62 (0.9963) | ×11.62 |

  Both grids show exponential growth over the fitted window, with no saturation observed. The rate approximately doubles when $\varepsilon$ halves from 3 mm to 1.5 mm. The early signal includes the initial logistic tail near the $20\varepsilon$ cutoff.
- **2-D exposure check (labelled diagnostic, not a gate).** `scripts/heatflux_audit/kd3_bubble_2d.py`, results in `results/kd3_bubble_2d.json`, 2.4 CPU s in total.
  - **Case.** The existing prescribed-growth bubble, run through the unchanged `run_2d`, exactly as in `examples/bubble_2d.py` and the golden test: $\rho_l/\rho_v=1000$, $\gamma=0.1$ m/s, $\varepsilon=1.5\Delta x$, 8 ms, $N=32$ and 64. Both runs reproduce the golden final radii bit for bit.
  - **Recorded.** Every 0.1 ms, over the far field $r\ge R_{ana}(t)+2.5$ mm. The classification rule was fixed in the script before running.

  | $N$ | Far max $\phi$ at 0 → 8 ms | Ratio to the translated initial tail at 8 ms | Corner $\phi$ at 0 → 8 ms | Diagonal local maxima | Far cells with $\lvert\nabla\phi\rvert<10^{-7}$ m⁻¹ | Classification (4–8 ms) |
  |---:|---|---:|---|---:|---:|---|
  | 32 | 4.46e-3 → 5.19e-3 | 1.27 | 2.37e-6 → 2.51e-6 | 0 at every record | ≤ 0.5 % | saturating (×1.03 over the last 2 ms) |
  | 64 | 2.22e-5 → 2.65e-5 | 1.25 | 5.6e-12 → 6.9e-12 (peak 3.0e-11) | 0 at every record | ≤ 0.8 % | saturating (×0.99 over the last 2 ms) |

  - **Result.** Over 8 ms, the far field stays at the level of the initial logistic tail. Its maximum is within 1.27 of the tail translated with $R_{ana}$, and the profile stays monotone along the diagonal. The far-field level never falls into the range where the regularisation dominates on more than 0.8 % of far cells. **No KD-3-type growth is observed over this run length.** This does not attribute the small excess over the translated tail to the regularisation or to anything else, because no counterfactual was run.
  - **README results over their own run lengths.**
    - The 2-D bubble growth claim (8 ms): **not affected.** `bubble_radius_2d` integrates $\phi$. The far-field integral changed by 1.2e-8 m² at $N=32$ and 5.2e-11 m² at $N=64$. That is at most $5\times10^{-4}$ relative in radius, against reported errors of 10.4 % and 2.8 %. $N=128$ was not run.
    - The 3-D claims (sphere-volume consistency at 4 ms, and tests of 20 steps or fewer) use the same regularisation, the same $\gamma$ and $\varepsilon/\Delta x$, and shorter horizons. They were **not run**. By analogy they are not expected to be affected, but this is not determined.
    - **Longer horizons in 2-D or 3-D are not characterised.** The 1-D growth appeared over tens of seconds, roughly 10³ times this run length.
- **Effect on verified results.**
  - At matched density with zero outlet flux, the tail redistributes phase within the domain. The M19 mass and energy gates passed over their registered horizons.
  - In M20, outlet outflow turns the tail into an energy-ledger term (Amendment B).
- **Prerequisite.** Before any longer-horizon or open-boundary claim, characterise the growth under a preregistered criterion, or change the regularisation in an opt-in path with its own gates (for example, scaling it with $1/\varepsilon$, or switching to a bounded normal). Nothing is to be implemented without approval.
- **M21 outcome: NO-GO** ([report](MILESTONE_21_REPORT.md)). `phase_rhs_1d` has an opt-in `normal=` keyword; the default `"legacy"` is bitwise unchanged.
  - **Scaled form, $(\eta/\varepsilon)^2$ with $\eta=10^{-14}$, run as a control.** Far-field growth recurs: 4.1e-9 by 300 s, and non-monotone from 12 s.
  - **Bounded sign normal.** It keeps a monotone tail, bounded and decaying over 300 s on three grids, and passes every M19 and Stage 1′ gate unchanged. But seeded 1e-12 bumps grow by ×44, ×303 and ×12,700 over 60 s ($N_x$ = 100, 141, 200), at about the KD-3 rate.
  - **So the bump-growth stage does not depend on the regularisation.** It comes from full sharpening acting on low-level non-monotone fields. A fix must address that stage too.
  - The legacy operator over 300 s ($N_x=100$) reaches a far-field $\phi$ of 1.35e-4.
  - The 2-D and 3-D operators keep this defect. No port is proposed.
