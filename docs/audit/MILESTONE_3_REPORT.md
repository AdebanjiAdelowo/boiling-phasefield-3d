# Milestone 3 · Planar Stefan duration and heat partition

**Decision: NO-GO for advancing the current formulation.** All four preregistered five-second cases stopped between 2.23 and 2.88 s because a newly activated vapour cell cooled below saturation and continued cooling to the existing −0.1 K stop threshold. Total energy and phase mass balanced through the stops. The sensible and latent partition remained inaccurate, and crossing stability worsened with refinement in elapsed time. **DO NOT HEADLINE YET.** Any M4 should be a separately authorised repair of the planar thermal interface update.

## Recovery, executable and budget

The branch was `research/heat-flux-closure` at `59703ab921970e81828ebb0598ffe4a4728c0a51`, with only the pre-existing untracked `.DS_Store`. Local `main` was at `f04b458724d441fd51224c7de10aa7fe78e32eb4`. The recovered full suite gave 66 passes and two strict expected failures, including the original prescribed-growth golden verification. The protocol was committed at `a446f30` before running a new trajectory. Instrumentation records every observed active-set change at its exact solver step and adds independent frozen-field diagnostics. It leaves the M2 numerical update intact.

The four-case executable SHA was `22dbb0e24d7522feca4194f0825ffbc2010ed0cf`. An initial attempt produced the same coarse-A stop time, but a scalar diagnostic was treated as an iterable during postprocessing, before that trajectory was written. The corrected runner checkpoints each trajectory before scoring it. The saved four trajectories include all samples of the corrected attempt. Later report processing clarified incomplete-run scoring without changing the measured records. The JSON records a digest of those records and identifies both executable and scoring revisions. The local flux diagnostic ran separately at `2e39132f20d1b82b273bf5301a06c763ef1dbb9c`.

The four cases used **49.45 CPU s** in total and the targeted diagnostic used **6.14 CPU s**. Early stops kept the work within the projected 95 CPU s for the four-case study. The platform was macOS 26.6.2 on Apple Silicon arm64 with Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1 and pytest 9.2.0. [Protocol](MILESTONE_3_PROTOCOL.md) · [Four-case results](../../scripts/heatflux_audit/results/milestone_3.json)

## Configurations and criteria

The domain is 0.4 m wide with two transversely uniform rows, a hot internal wall and a saturated outer seam. All four cases used matched density 1 kg/m³, heat capacity 200 J/(kg K), conductivity 0.005 W/(m K), latent heat 10,000 J/kg, 10 K wall superheat, and zero velocity and surface tension. Each case used $\epsilon=1.5\Delta x$, the exact similarity warm start at the specified physical time, and a constant mobility derived from its initial M1 probe flux. The physical stop rule and all tolerances were held fixed.

| Case | Grid | $\Delta t$ (ms) | $t_0$ (s) | Exact initial fraction from the preceding centre | $\gamma$ (m/s) |
|---|---:|---:|---:|---:|---:|
| Coarse A | 800 × 2 | 0.12500 | 30.000000 | 0.067 | $2.820270\times10^{-4}$ |
| Coarse B | 800 × 2 | 0.12500 | 30.448531 | 0.317 | $2.799225\times10^{-4}$ |
| Fine A | 1600 × 2 | 0.03125 | 30.000000 | 0.634 | $2.808869\times10^{-4}$ |
| Fine B | 1600 × 2 | 0.03125 | 30.448531 | 0.134 | $2.788025\times10^{-4}$ |

The coarse rows use 0.5 mm cells and the fine rows use 0.25 mm cells. The position and displacement ceilings were 0.25% and 5%. The independent latent, sensible and wall-heat ceilings were 5%, 20% and 1%. Energy residuals had a $10^{-8}$ J/m² ceiling, and the phase mass residual had a $10^{-12}$ kg/m² ceiling. The physical range tolerance was $10^{-8}$ in the respective units. The protocol also required two mirror-symmetric interfaces, at least two outward single-cell events per half, no inward events, and stored instantaneous mass rates within 15% of analytical. The alignment ceilings on signed displacement, latent and sensible error were 2, 2 and 15 percentage points, respectively, at five seconds.

## Outcome and failure timing

Errors below compare at the **actual stop time**, using the analytical solution for each case's own start time. The measured front is the interpolated $\phi=0.5$ crossing. Both halves give the same listed position. None of the cases supplied five-second accuracy or alignment measurements.

| Case | Stop elapsed (s) | Final numerical / exact front (mm) | Position error | Displacement error | First undershoot elapsed (s) | Distance of first cold cell from wall (mm) |
|---|---:|---:|---:|---:|---:|---:|
| Coarse A | 2.798375 | 17.584759 / 17.548856 | +0.205% | +4.56% | 1.795875 | 17.250 |
| Coarse B | 2.882875 | 17.726987 / 17.690881 | +0.204% | +4.43% | 1.764125 | 17.250 |
| Fine A | 2.440625 | 17.474959 / 17.452886 | +0.126% | +3.38% | 0.895281 | 16.875 |
| Fine B | 2.230500 | 17.535915 / 17.516899 | +0.109% | +3.00% | 0.912688 | 17.125 |

The first out-of-range values were between −4.16 and −0.48 μK. At the stops, the minima were approximately −0.100 K, and maximum interior temperatures were 9.850–9.926 K above saturation. Phase fractions stayed in [0, 1], and no phase clipping or velocity rescaling was used. Both half-domains independently retained one front away from the seam. The worst sampled difference in mirror-front distance was $3.47\times10^{-18}$ m, and sampled phase and temperature reflection differences were zero.

| Case | Measured outward centre crossing elapsed times (s), per half | Max sampled rate deviation |
|---|---|---:|
| Coarse A | 1.626750 | 9.91% |
| Coarse B | 1.205750 | 8.95% |
| Fine A | 0.327625, 1.204406, 2.085188 | 7.30% |
| Fine B | 0.771094, 1.654969 | 5.77% |

Each event was a paired outward transition of exactly one cell per half, with both temperatures initially zero in the newly active cells (after the activation step). No inward event occurred. Rate tolerances passed through the stops, including all recorded transitions. The fine cases had repeated crossings, and every case failed the temperature bound and completion criteria. The first undershoot was delayed relative to the activation step, so looking only for an immediate jump at crossing would have missed it.

## Heat partition and matched-time trends

Energy values are per half and per unit wall area. Latent energy is $h_{lv}\Delta m_v$, using the measured change in integrated vapour fraction. Sensible energy is the difference of $\rho C_p\Delta x\sum_i(T_i-T_{sat})$ over the same half-domain. Wall heat is the time integral of the heated-face flux. The latent heat charged in the temperature update agrees with $h_{lv}\Delta m_v$ to the mass budget tolerance.

| Case at stop | Wall energy, sim. / exact (J/m²) | Latent error, J/m² (%) | Sensible error, J/m² (%) | Peak absolute total residual (J/m²) |
|---|---:|---:|---:|---:|
| Coarse A | 8.466741 / 8.406701 | +0.539060 (+7.04%) | −0.479020 (−63.58%) | $4.38\times10^{-12}$ |
| Coarse B | 8.651374 / 8.593711 | +0.543660 (+6.95%) | −0.485998 (−63.10%) | $5.90\times10^{-12}$ |
| Fine A | 7.378531 / 7.352523 | +0.326997 (+4.89%) | −0.300990 (−45.68%) | $4.53\times10^{-11}$ |
| Fine B | 6.702602 / 6.682616 | +0.302291 (+4.97%) | −0.282305 (−47.14%) | $3.13\times10^{-11}$ |

The maximum sampled numerical thermal-update residual was $2.05\times10^{-13}$ J/m² and the phase-mass residual was $4.55\times10^{-15}$ kg/m². The saturation remap contributed zero heat. Wall heat stayed within 1% at the stop. The exact-field midpoint sum differed from the analytical sensible increment by at most about 0.0025 J/m² at the stops. Applying the exact rates to the numerical left-rule time grid changed either cumulative flux by less than $8.5\times10^{-6}$ J/m². Neither accounts for the measured sensible deficit.

At the common elapsed time 2.20 s the signed errors were:

| Case | Position | Displacement | Latent heat | Sensible heat | Running minimum temperature (K, relative to saturation) |
|---|---:|---:|---:|---:|---:|
| Coarse A | +0.163% | +4.53% | +6.83% | −64.09% | −0.043 |
| Coarse B | +0.146% | +4.01% | +6.71% | −63.64% | −0.042 |
| Fine A | +0.112% | +3.32% | +4.89% | −46.54% | −0.098 |
| Fine B | +0.107% | +3.00% | +4.96% | −47.12% | −0.097 |

Position and partition errors decreased with refinement at like alignment. The absolute sensible deficit still grew with elapsed time in all cases. The 2.20 s alignment differences in signed displacement, latent and sensible errors were 0.51, 0.12 and 0.45 percentage points on the coarse grid, and 0.32, 0.06 and 0.58 on the fine grid. Five-second alignment acceptance remains unevaluated. The maximum sampled rate deviation fell with refinement for both alignments. The peak-to-peak excursions of signed relative rate error over 0.5–2.2 s were 1.60, 3.40, 5.76 and 2.26 percentage points in case order. These excursions include drift and cell transients. They provide no uniform reduction in oscillation amplitude. The earlier onset and larger undercooling on the refined grids show that the temperature defect does not diminish with refinement over the shared observation window. Two grids provide no asymptotic order estimate.

The sensible ceiling was already breached at the first scored sample (0.5 s) in every case, before the first undershoot. The coarse latent errors also breached their ceiling then, and fine A briefly exceeded it at 2.0 s. Terminal front and wall errors remained within their numerical thresholds. The physical stop makes the full protocol a failure in every case.

## Diagnosis of the first negative cell update

The frozen substitution tests at the stops show that probing the exact thermal gradient two to three cells upstream adds 1.29–1.30 percentage points of relative rate bias on the coarse grid and 0.66 on the fine grid. Bilinear interpolation and discrete kernel quadrature together changed that exact-profile result by less than 0.002 percentage points. The integrated phase kernels were within $4\times10^{-7}$ of unity. Substituting the computed temperature at the same numerical interface location added 4.64–6.70 percentage points. Substituting the actual phase for the aligned logistic at that temperature altered the result by less than 0.08 percentage points. These are ordered, frozen substitutions. They identify the computed near-front temperature as the dominant contribution to the probed rate excess at stop. They cannot separate the full feedback of probe offset from the heat-sink stencil over time.

A separately labelled coarse-A replay recorded the local discrete heat flux immediately before the first undershoot at $x=+17.250$ mm. At elapsed time **1.795750 s**, the edge cell was $9.6030\times10^{-6}$ K above saturation, and its assigned fraction of interface heat was approximately 0.100125. Conductive input was **0.28113088 W/m²** and assigned latent withdrawal was **0.29213483 W/m²**. With heat capacity $\rho C_p\Delta x=0.1$ J/(m² K) and $\Delta t=0.125$ ms, the finite-volume update predicts $-4.15191\times10^{-6}$ K, equal to the measured next-step value. The analytical temperature at that cell was positive (0.0155 K above saturation). The replay continued only to 1.8 s and preserved the event window. [Local balance evidence](../../scripts/heatflux_audit/results/milestone_3_local_balance.json)

The outgoing term is set by the upstream probe and the interpolated phase crossing. It has no dependence on the edge cell's thermal head above saturation that would make the sink vanish as that head goes to zero. The incoming conductive flux can therefore fall short, even with a timestep that satisfies the diffusion-only bound. The result is a **local thermal interface treatment and coupling failure**. The phase transport remains reflected and globally conservative, and the same mass-transfer rate is used in both balances. Those identities allow a wrong heat partition and a negative local temperature. Smaller timesteps alone would integrate a negative right-hand side more accurately. The M2 timestep sensitivity and the exact-flux quadrature comparison also give little support to time integration as the dominant cause. M3 made no correction to the advancing stencil.

## Tests and proposed numerical repair

Reproduction from the repository root:

```sh
.venv/bin/python -m scripts.heatflux_audit.m3
.venv/bin/python -m scripts.heatflux_audit.m3_undershoot
.venv/bin/python -m pytest tests -q -rxX
```

Full suite after implementation: **67 passed and 3 strict expected failures in 65.82 s**. The prescribed-growth golden values passed. The new passing regression verifies paired, repeated outward events, symmetry, and mass and energy bookkeeping. A new strict expected failure captures the unresolved below-saturation temperature after repeated-cell evolution. The two original strict legacy failures remain.

**Proposed M4 repair, subject to approval.** Derive a conservative thermal control volume cut by the moving interface, with $T_\Gamma=T_{sat}$ at the actual interface. Form the conductive outflux using that Dirichlet value and the cut-cell geometry. Use this same face flux divided by $h_{lv}$ to drive the integrated phase source and monitor agreement between the conservative vapour volume and the phase crossing. Handle vanishing cut volumes by conservative cell merging or a justified local step bound. Remap sensible energy conservatively as the interface moves, with zero sensible superheat at the physical boundary. The positive Dirichlet conductance makes the outgoing flux responsive to the edge temperature and permits a local discrete positivity condition. It also gives a separate analytical flux test on the cut geometry. Verify the correction against manufactured face fluxes and one short crossing diagnostic, then run a fresh labelled verification against the unchanged M3 protocol.

A first one-second pair of planar checks costs roughly 2–3 CPU s per coarse case and 8–10 per fine case with the current instrumentation. A new four-case five-second run after a repair is provisionally about 100–120 CPU s if per-step cost stays comparable. Time the new cut-cell operator before committing to that run. The scope remains matched-density planar verification. General 2-D boiling, density expansion and 3-D boiling are outside the supported claims. No M4 work has started.
