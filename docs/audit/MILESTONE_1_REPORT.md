# Milestone 1 report

**Decision.** M1 passes as verification of an isolated heat-flux closure and the matched-density Stefan boundary construction. The result supports a short coupled M2 experiment after approval. The general 2-D heat-flux pathway remains unverified. The result gives no physical 3-D boiling validation or evidence for unequal-density periodic boiling.

## 1. Recovered repository state

| Item | State at recovery |
|---|---|
| Active branch and HEAD | `research/heat-flux-closure`, `274554677cd446485df7bddc5b740e90af860a23` |
| Local `main` and remote-tracking `origin/main` | `f04b458724d441fd51224c7de10aa7fe78e32eb4` |
| Remote | `origin` pointed to the AdebanjiAdelowo/boiling-phasefield-3d GitHub repository for fetch and push |
| Remote-tracking scientific audit | `origin/audit/scientific-audit` at `eb385455a74646aa591bc8e28675e3821b5530a4` |
| Working tree | One pre-existing untracked `.DS_Store`. The broken `refs/heads/main 2` reference was left alone. |
| Follow-on work | No commits after the Phase 0 audit at recovery. The Phase 0 scripts and their recorded failure data were present. |

The baseline distinguishes the prescribed-rate solver, the dedicated matched-density 1-D solver, and the general heat-flux path. Prior verification of the first two is retained. The earlier general-path experiment had no wall boundary, and its historical README figures lack a reproducible original configuration. M1 uses the Phase 0 reconstruction and isolated evidence as its comparison. [Phase 0 audit](PHASEFIELD_CONTINUATION_BASELINE.md)

## 2. Original-paper verification and implementation discrepancies

The downloaded publisher PDF verified the conservative Allen–Cahn form and surface-to-volume conversion (Eqs. 1–2, pp. 5624–5625), the temperature and vaporisation equations (Eqs. 9–12, p. 5626), and the interface reconstruction and probe sequence (§2.4, p. 5627). The paper advances advection and diffusion and imposes saturation in the non-driving phase (§2.5, pp. 5627–5628). The Stefan case prescribes a hot wall and a pressure outlet (§3.2, Fig. 3, pp. 5629–5631). [Publisher DOI](https://doi.org/10.1007/s00707-024-04122-7)

- The legacy function constructs phase-leaning one-sided differences at each grid point. In Stefan fields the heat-flux jump is already confined to the kink stencil. Multiplying it by an interface kernel gives roughly $\Delta x/(4\epsilon)$ of the correct integral.
- The current heat-flux mobility is inherited from prescribed mode. Phase 0 found many spurious crossings at 0.1 m/s. A front-scale diagnostic reduced this failure but did not determine a selection rule.
- The legacy energy call drops phase change from the Eq. (11) input while retaining a source alongside the saturation reset. Phase 0 observed an undershoot to approximately 39 K below saturation.
- The general grid has no heated wall boundary. A temperature overwrite at a periodic wrap creates adjacent hot vapour and saturated liquid across the seam. E1 places a Dirichlet wall at an internal face and places the seam in saturated liquid.

The mathematical derivation, signs, units, conservation analysis and scope of the discretisation are recorded separately. [Closure analysis](HEAT_FLUX_CLOSURE_ANALYSIS.md)

## 3. Mirrored Stefan benchmark

E1 uses a 0.2 m half-domain reflected across the heated face into a 0.4 m period, with two unchanged transverse rows and $u=0$. Initialization uses the similarity solution at $t=30$ s, with $\delta=16.7835$ mm and a logistic phase profile of thickness parameter $\epsilon=1.5\Delta x$. The wall and saturation temperatures are 10 K and 0 K relative to saturation. The densities are 1 kg/m³, heat capacities 200 J/(kg K), conductivities 0.005 W/(m K), and latent heat 10,000 J/kg. In the matched-density sharp problem, the half-domain restriction is equivalent while both fronts remain separated from the periodic seam by saturated liquid.

On all three grids, the phase, temperature, and rate reflection differences were zero. The two phase crossings had normal signs $+1$ and $-1$. Both wall and interface heat fluxes pointed away from the wall, and phase and temperature jumps between the adjacent seam cells were zero. The wall face held 10 K. The wall flux per half approached the analytical 3.072631 W/m², from 3.072545 W/m² on the coarsest grid. The continuum interface flux per half was 2.797255 W/m².

The conservative frozen-vapour thermal update used one 0.5 ms Euler step with the analytical interface flux and the half-cell Dirichlet wall flux. Its maximum absolute energy residual was $6.3\times10^{-16}$ J/m² across both halves. The temperature remained between saturation and wall temperature for the sampled inputs. The independent continuum budget residual was $4.4\times10^{-14}$ J/m² per half for the same interval. There was no Allen–Cahn evolution or mobility in E1. The thermal budget tests bookkeeping with a supplied interface flux, and the probe test independently measures the error in estimating that flux.

## 4. Integrated vaporisation rate

Rates are computed at frozen fields. The ratio is the integral of numerical volumetric rate divided by the exact surface rate integrated along the interface. Signed relative error is ratio minus one. E1 integrates both fronts per unit transverse wall area, with exact mass rate $2\rho_v\dot\delta=5.594510\times10^{-4}$ kg/(m² s).

| E1 grid spacing, mm | Legacy ratio | Probe ratio | Probe relative error |
|---:|---:|---:|---:|
| 1.00 | 0.167987 | 1.016061 | +1.606% |
| 0.50 | 0.168225 | 1.008228 | +0.823% |
| 0.25 | 0.163827 | 1.004152 | +0.415% |

The E1 error nearly halves with each grid refinement at fixed $\epsilon/\Delta x$. This is consistent with the first-order bias expected when estimating a curved temperature profile with an outward secant. These three results concern the isolated closure. They do not measure coupled front convergence.

The manufactured two-sided fields use $T-T_{sat}=g_{v,l}\psi$, with $g_v=600$ K/m and $g_l=200$ K/m, $k_v=0.005$ and $k_l=0.003$ W/(m K). The exact surface rate is 0.00024 kg/(m² s). A circle of radius 44 mm is sampled across the full domain. Planes are integrated in an interior strip of whole rows, with exact line length equal to the strip's height divided by the cosine of the normal angle. This keeps the measured plane away from the incompatible periodic seams. The tested spacings were 1, 0.5 and 0.25 mm, with $\epsilon/\Delta x=1,1.5,2,3$ and a fixed 0.37-cell horizontal offset.

| Interface | Legacy ratio range | Probe ratio range |
|---|---:|---:|
| 0° | 0.388689–0.495306 | 0.999982–1.000000 |
| 30° | 0.376191–0.458688 | 0.999984–1.000118 |
| 45° | 0.372490–0.447967 | 0.999983–1.000000 |
| Circle | 0.358089–0.467066 | 0.999861–1.000046 |

Across the planar cases the largest observed probe angular bias relative to 0° at the same resolution and thickness was 0.01181 percentage points, at 30°. The maximum absolute manufactured relative error was 0.01392% across these cases. For the circle at $\epsilon/\Delta x=1.5$, the absolute relative errors were 0.01391%, 0.00348%, and 0.00027%. The prescribed phase and temperature geometry makes these tests sensitive to flux sampling, projection and localization error. They do not cover distorted phase profiles or all sub-cell offsets. No correction factor was fitted.

## 5. Latent-heat source

For a constant-property periodic manufactured step with zero flow and mobility, the domain is initially at saturation, the phase is sinusoidal about 0.5, and a positive sinusoidally modulated phase-change source has mean 0.01 kg/(m³ s). The grid is 128 by 2, spacing 1.5625 mm, $\epsilon=1.5\Delta x$ and $\Delta t=0.5$ ms. Applying the legacy source-free phase RHS gives an excess sensible-plus-latent energy increment of $3.125\times10^{-5}$ J per metre depth, equal to the analytically missing heat sink. With the full Eq. (11) input under these assumptions, the residual is $-2.45\times10^{-22}$ J per metre depth.

For the one-phase Stefan variant the physical heat cost belongs in the interface flux balance. A future coupled energy update should use the same interface heat and mass fluxes and account for any saturation reset and phase clipping. The legacy coupled algorithm still uses its original source. The M1 probe formulation is independently callable from `src.energy`, and the only temperature advance introduced here belongs to the isolated benchmark.

## 6. Regression tests and reproducibility

```sh
.venv/bin/python -m scripts.heatflux_audit.m1
.venv/bin/python -m pytest tests -q -rxX
```

At executable commit `52d7286dea66cd0c188a5dd4c0179bc178bd96c8`, **61 passed and 2 strict xfailed** in about 76 s. All original tests, including the prescribed-growth golden values, passed. The two expected failures exercise the unresolved legacy rate and energy updates. Normal passing tests exercise corrected probe integration, sign and bulk behavior, Stefan geometry and energy, rate refinement, and the full constant-property source identity.

The CPU run used macOS 26.6.2 on Apple Silicon arm64, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1 and pytest 9.2.0. The result file records source SHA, platform, grid and individual rate residuals. The matched-density energy experiments additionally record their boundary and conservation residuals. The manufactured interface tests do not step time or apply mobility. [Numerical results](../../scripts/heatflux_audit/results/milestone_1.json)

## 7. Remaining uncertainties and M2 decision

The 2-D heat-flux integrator still needs an independently checked heated-wall update, a conservative thermal/phase budget and a mobility selection rule. The effect of reconstructed-distance distortion, interacting fronts, probe overlap, saturation resets and the nested energy stencil remains unknown in the coupled problem. At unequal density, mean expansion needs a compatible boundary condition and pressure operator before comparison with the paper's outlet cases.

**GO after approval** for a short matched-density E1 warm-start run with an explicit heated internal wall and compact conservative fluxes. Start with one 0.5 s interval at 1 mm and a 0.5 ms step (1,000 steps on 400 by 2 cells). At 0.5 mm with a quarter-sized step, the same interval would use 4,000 steps on 800 by 2 cells, or about eight times the coarse run's cell-updates. These are about 0.8 and 6.4 million cell-updates respectively. A short timing pilot should establish wall time before a refinement sequence. Use symmetry, exactly two crossings, front displacement, wall-flux signs, latent/sensible energy balance and phase mass including clipping as acceptance measures. Derive a mobility and time-step bound for the particular discrete operator and source and test it separately from closure changes.

**NO-GO** for upgrading the repository's coupled heat-flux qualification, density-ratio studies, or physical 3-D boiling claims on M1 evidence. The verification applies to the isolated rate and matched-density boundary construction. M2 has not started.
