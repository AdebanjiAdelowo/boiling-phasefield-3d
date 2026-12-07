# Milestone 2 · Coupled mirrored Stefan verification

**Decision: CONDITIONAL GO for M3.** The opt-in path reproduced front advance and reflection symmetry over a short matched-density planar Stefan transient. Displacement error declined under refinement, the refined front crossed a grid-cell centre without temperature undershoot, and discrete mass and total-energy balances closed. The heat partition remains grid-sensitive. **DO NOT HEADLINE YET.** This evidence covers a transversely uniform case in a 2-D grid. General 2-D boiling, variable-density phase change and 3-D heat-flux boiling require separate verification.

## 1. Recovered state and scope

| Item | Value |
|---|---|
| Branch | `research/heat-flux-closure` |
| Starting HEAD | `36164266f919f0d66579a5e93b67a09858ff3023` |
| Starting working tree | Pre-existing untracked `.DS_Store` |
| Executable revision for reported final results | `3b2f6d7f5e149cb528d8754cff961a775710e4f8` |
| Baseline tests rerun before M2 | 61 passed, 2 strict expected failures |
| Environment | Apple Silicon arm64 CPU, macOS 26.6.2, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, pytest 9.2.0 |

The M1 equations, exact-field closure data and Phase 0 failure evidence supplied the initial conditions and comparison. No Phase 0 sweep was repeated. [Phase 0 audit](PHASEFIELD_CONTINUATION_BASELINE.md) · [M1 report](MILESTONE_1_REPORT.md)

## 2. Solver modifications

- `run_2d(..., heat_flux_closure="probe")` selects the Eq. (12) probe rate in heat-flux mode. The legacy selector is the default. On the fully periodic path, both selectors use the original thermal and flow updates.
- The separate `mirrored_stefan=MirroredStefanOptions()` option uses a heated internal face, a saturated liquid seam, compact vapour conduction, and conservative Allen–Cahn face fluxes with zero normal phase flux at the wall and seam. It supports transversely uniform, matched-density and matched-heat-capacity cases with zero velocity and surface tension. The left and right halves advance independently. The pressure solve is unnecessary for this exact zero-flow reduction.
- Roccon Eq. (11) is the volumetric latent source of the unsimplified temperature model. Section 2.3 permits omitting it when one phase is at saturation, and the Eq. (15) update in §2.5 advances advection and diffusion before imposing saturation. The M2 one-phase option uses the same integrated rate in phase mass and latent energy, namely $q_\Gamma=h_{lv}\Delta x\sum_i M_i$ per half. It charges this heat once through the interface flux and adds no volumetric Eq. (11) term. The historical source-free Allen–Cahn sink is available for the controlled comparison on the same grid and wall.
- When the interpolated $\phi=0.5$ crossing is a fraction $f$ from the last vapour centre towards the first liquid centre, the latent flux is allocated with weights $1-f$ and $f$ to the penultimate and last vapour cells. This keeps the heat sink continuous as the active set changes. As a first-order regularisation it shifts the sink upstream by a grid-scale distance. The mirrored path places the probe secants two to three grid spans from the interface, upstream of the cells sharing the flux. The default periodic probe offsets from M1 are retained.
- The reported physical energy residual is $R_E=\Delta E_{\mathrm{sens}}+h_{lv}\Delta m_v-Q_w$. The thermal update residual separately subtracts any numerical heat increment, including that from reassignment to saturation or the legacy source. The phase residual is $R_m=\Delta m_v-\sum_n \Delta t\,\Delta x\sum_iM_i^n$. Diagnostics report both halves, field extrema across all steps and energy increments separately. This option uses no phase clipping or velocity rescaling. It stops on geometry loss, nonfinite values, phase overshoot beyond $10^{-4}$ or temperature outside the imposed interval by more than 1% of the imposed superheat.

The local publisher PDF confirms the saturation and probe formulations on pp. 5626–5628. The allocation between cells is an M2 numerical choice. [Equation analysis](HEAT_FLUX_CLOSURE_ANALYSIS.md) · [Roccon (2025)](https://doi.org/10.1007/s00707-024-04122-7)

## 3. Mobility and explicit stability

Let $U_*=\left|\Delta x\sum_iM_i(0)\right|/\rho_v$ for one half, obtained from the common initial M1 probe rate at offsets one and two. The time for the interface to advance one thickness is $\tau_{\mathrm{adv}}\sim\epsilon/U_*$. The Allen–Cahn diffusive relaxation time over the same thickness is $\tau_{\mathrm{relax}}\sim\epsilon^2/(\gamma\epsilon)=\epsilon/\gamma$. Equating these scales gives a fixed $\gamma=U_*$ for the short warm-start transient. The nondimensional relaxation ratio is $\gamma/U_*$ and the diffuse resolution is $\epsilon/\Delta x$. The tests use $\gamma/U_*=0.5,1,2$ at $\epsilon/\Delta x=1.5$ and compare the inherited 0.1 m/s. The baseline coarse $\gamma$ is $2.8422\times10^{-4}$ m/s. The legacy rate ablation gets that same $\gamma$ from the initial reference probe evaluation, so its own closure does not change the mobility.

In one planar half, with face normal direction held fixed, derivatives of the diffusive/sharpening face flux are bounded by $\gamma(\epsilon/\Delta x+1/2)$ in phase fraction. For $\epsilon/\Delta x>1/2$, a local explicit diagonal bound is $2(\gamma\Delta t/\Delta x)(\epsilon/\Delta x+1/2)\le1$. This is a frozen-direction criterion. The regularised normal near flat extrema and explicit phase-change source prevent a general boundedness proof. The source increment $\Delta t\max|M_i|/\rho_v$ was monitored independently. For wall conduction the half-cell doubles one face coefficient, giving a sufficient diffusion-only condition $\alpha_v\Delta t/\Delta x^2\le1/3$. These bounds are checked in the mirrored option. Stability with prescribed outgoing heat flux also depends on the evolving temperature profile.

The coarse combined run gave phase diffusion number $2.13\times10^{-4}$, frozen-direction measure $5.68\times10^{-4}$, thermal diffusion number 0.0125 and peak phase-source increment $2.52\times10^{-5}$. The original-mobility comparison had phase diffusion number 0.075 and frozen-direction measure 0.20. It remained stable with the compact operators over this short window. The scale balance determines the reference mobility independently of the measured error. Roccon §3.2 refers to Brown et al. for its mobility setting. The scale match here is specific to this motionless phase-change benchmark and has no general advection or variable-density guarantee.

## 4. Benchmark and refinement

The domain is $[-0.2,0.2]$ m, with two identical transverse rows and $\Delta y=\Delta x$. The hot Dirichlet wall at $x=0$ supplies both half-domains. At the seam both fields are reflected through saturated liquid. The warm start at $t=30$ s uses the exact similarity temperature and a logistic vapour fraction centred at $|x|=16.783529$ mm. Matched densities are 1 kg/m³, heat capacities 200 J/(kg K), conductivities 0.005 W/(m K), and latent heat 10,000 J/kg. The wall is 10 K above saturation. The integration lasts 0.5 s. Grids have 400, 800 and 1600 total cells in $x$ and use $\epsilon/\Delta x=1.5$. The steps listed below keep the thermal diffusion number fixed.

The reference at 30.5 s is 16.922813 mm on both sides, with 139.285 μm displacement. Position error is the final $\phi=0.5$ crossing discrepancy relative to the exact absolute distance from the wall. Displacement error subtracts each numerical initial crossing from the numerical final crossing and compares that advance to the analytical advance. Both fronts agree to the listed precision.

| $\Delta x$ (mm) | $\Delta t$ (ms) | Final left/right absolute distance (mm) | Absolute position error | Signed displacement error |
|---:|---:|---:|---:|---:|
| 1.00 | 0.50000 | 16.933180 / 16.933180 | 0.0613% | +5.13% |
| 0.50 | 0.12500 | 16.929566 / 16.929566 | 0.0399% | +4.13% |
| 0.25 | 0.03125 | 16.925526 / 16.925526 | 0.0160% | +2.36% |

The combined runs retained two crossings, zero sampled phase and temperature reflection differences, and no seam jump. The finest grid advanced from 67 to 68 vapour cells on each half. Global minimum temperature stayed at saturation, and maximum interior temperatures were 9.6951, 9.8476 and 9.9238 K above saturation. Phase fraction stayed in [0, 1]. No safeguard activated.

Halving the 1 mm time step changed the displacement error from +5.1316% to +5.1314%, and the final position by about 0.00023 μm. At 1 mm, changing $\epsilon/\Delta x$ from 1.5 to 1 or 2 moved the displacement error to +0.29% and +7.09%. Cumulative latent heat remained about 1.53 J/m² in both thickness variants, so the 1.0-grid-thickness agreement of the $\phi=0.5$ crossing does not show improved thermal accuracy. The three spatial points show improvement together with refinement of the time step. Different cell-crossing offsets, thickness sensitivity, and the short window preclude an asymptotic order claim.

## 5. Mass and energy budgets

The following are per half and per unit wall area. Both halves agree to the shown precision. At 1 mm, the per-half rate was $2.8703\times10^{-4}$ kg/(m² s) initially and $3.0143\times10^{-4}$ kg/(m² s) on the final fields. At 0.25 mm it was $2.8165\times10^{-4}$ initially and $2.9170\times10^{-4}$ on the final fields. The analytical final rate is approximately $2.7742\times10^{-4}$ kg/(m² s).

| Grid (mm) | $\Delta m_v$ (kg/m²) | Wall heat (J/m²) | Latent heat (J/m²) | Sensible change (J/m²) | Final physical residual (J/m²) |
|---:|---:|---:|---:|---:|---:|
| 1.00 | 0.000153185 | 1.530105 | 1.531846 | −0.001741 | −5.60e−14 |
| 0.50 | 0.000149264 | 1.530021 | 1.492643 | 0.037378 | −8.35e−13 |
| 0.25 | 0.000145127 | 1.529979 | 1.451267 | 0.078713 | −1.30e−12 |
| Similarity solution | 0.000139285 | 1.529967 | 1.392848 | 0.137119 | 0 |

The maximum absolute sampled phase budget residual across the three grids was $1.40\times10^{-16}$ kg/m². The maximum absolute sampled physical energy residual was $1.45\times10^{-12}$ J/m². Saturation reassignment contributed zero heat to these runs. The latent heat overprediction reduced from 9.98% to 4.19%. The coarse grid gives a sensible-energy change of the wrong sign, while the finest grid still undershoots the analytical sensible increment by about 43%. The budgets verify that the discretisation accounts for the same phase and thermal transfer. The comparison of energy partitions checks its accuracy independently and remains the stronger outstanding error.

## 6. Controlled ablations and failed experiments

The same 1 mm grid, half-millisecond step, warm start, wall and compact operators were used in these comparisons. The legacy thermal ablation reinstates the source-free Allen–Cahn sink over the vapour cells and removes the interfacial sink. It isolates the latent-treatment change in the common wall benchmark. The historical fully periodic solver also uses different stencils and boundaries.

| Variant | Signed displacement error | Final physical energy residual per half (J/m²) |
|---|---:|---:|
| Combined | +5.13% | −5.60e−14 |
| Half justified mobility | +5.04% | +9.37e−14 |
| Double justified mobility | +5.30% | −1.89e−14 |
| Original mobility 0.1 m/s | +8.32% | +7.66e−14 |
| Legacy rate only | −225.57% | +7.15e−14 |
| Legacy latent treatment only | −40.06% | +0.8678 |
| Legacy rate, latent treatment and mobility with mirrored wall | −89.82% | −0.3761 |
| Probe only with mirrored wall and other legacy settings | −38.35% | +0.6874 |

All ablations completed with two crossings. The legacy rate-only crossing retreated even as integrated vapour mass increased slowly, consistent with a locally distorted phase profile. A mass-closure check cannot distinguish that distortion. The probe substantially improves front displacement, but the probe-only ablation leaves a large energy defect. The interface-flux energy treatment removes this defect. Original mobility did not break the interface in this short matched test with compact operators, so its reduction is not demonstrated to be necessary for short-time stability. It gives a larger displacement error and a much shorter relaxation scale.

The initial full-cell sink gave a good coarse result (−0.80% displacement error) yet produced **−0.0260 K** at the 0.25 mm cell crossing. The first recorded negative temperature occurred at elapsed time about 0.330 s and a front location of 16.87515 mm, just past the newly active cell centre. The original heat sink jumped discretely at that point, although the total energy still closed. Its saved evidence retains the event window and extrema. A follow-up prototype spread the sink upstream while retaining the original near secants. It removed the undershoot in the 0.5 s trials but reduced calculated front motion by approximately 29%, 28%, and 66% across the three grids. The near secants sampled the same cells used to remove heat. Shifting them upstream restored closer agreement while preserving the conservative sink transfer. No thresholds or analytical target were fitted to the resulting front. [Cell-crossing failure record](../../scripts/heatflux_audit/results/milestone_2_cell_crossing.json)

## 7. Tests, reproduction and limits

```sh
.venv/bin/python -m scripts.heatflux_audit.m2
.venv/bin/python -m pytest tests -q -rxX
```

Full suite at the executable revision: **66 passed, 2 strict expected failures in 48.17 s**. The strict expected failures remain the legacy rate and legacy Eq. (11) input. New passing regressions exercise both closure selections, the prescribed non-regression, coupled front advance, reflection symmetry, mass and energy identities, and the formerly failing temperature at a fine-grid cell crossing. The original prescribed-growth golden test passed. [Full numerical results](../../scripts/heatflux_audit/results/milestone_2.json)

The data cover one analytical warm start and a short planar, motionless transient on one mesh alignment per resolution. They establish no verification for general 2-D shapes, advection, variable properties, density expansion or 3-D boiling. The sharp thermal boundary condition is represented through a saturation mask and regularised flux. Temperature-profile and long-time partition errors remain open. The legacy periodic energy defaults remain a separate unresolved path.

## 8. Recommended M3 scope and estimated cost

**CONDITIONAL GO** for a longer planar matched-density check across repeated cell crossings, with a predeclared heat-partition acceptance criterion. An initial 5 s continuation from the same warm start at 0.5 and 0.25 mm would check the analytical temperature profile and interface, each energy term separately, and phase shape. Repeat at one nearby analytical start time to change cell alignment. If the sensible-energy and latent-energy discrepancies persist, isolate probe-offset error from the spatial flux allocation before extending scope. A genuinely two-dimensional case should follow that check. An outlet-compatible pressure formulation remains a prerequisite for net variable-density expansion.

The 0.5 s runs used about 0.2, 0.8 and 3.9 CPU seconds. At unchanged time steps, a 5 s trial costs about 8 CPU seconds at 0.5 mm and 39 at 0.25 mm. Two alignments total roughly 95 CPU seconds before timing and diagnostics overhead. For a single-core session, allow up to five minutes including setup and verification. This estimate assumes the same operators and early-stop checks. M3 awaits approval.
