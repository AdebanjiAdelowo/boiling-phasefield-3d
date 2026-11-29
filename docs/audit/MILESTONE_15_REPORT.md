# M15 independent forward free-boundary Stefan verification

**GO for M16 matched-density planar robustness work, subject to approval.**

## Provenance

M15 started from `2bcbebd` on `research/heat-flux-closure`. The working tree was clean apart from ignored caches and `.DS_Store`. All M14 deliverables were present, and the M14 decision in its evidence was `GO` with no failed criteria. The M1–M13 evidence was byte-identical to `e23b4eb`. M14 was not rerun.

The commit sequence was:

| Commit | Content |
|---|---|
| `f51266e` | Review, derivation, protocol and reference code, frozen before any production comparison |
| `25425e1` | Stage A evidence |
| `15ce97c` | Stage B evidence, run from `25425e1` |
| `d4b2e64` | Stage C evidence, run from `15ce97c` |

Production code under `src/`, production defaults and all earlier evidence are unchanged.

Supporting documents: [Derivation](MILESTONE_15_DERIVATION.md) · [Protocol](MILESTONE_15_PROTOCOL.md) · [M14 review](MILESTONE_14_INDEPENDENT_REVIEW.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_15.json)

## Baseline and M14 review

The baseline suite gave **113 passed and 3 strict expected failures** in 68.82 CPU s, which is charged to M15.

The [independent review](MILESTONE_14_INDEPENDENT_REVIEW.md) keeps the M14 GO and its criteria unchanged. Its main findings:

- **The M14 reference was inverse-constructed.** It is a genuine unforced solution, but its turns were design inputs.
- **Its series convergence can be completed over the whole interval, but M14 did not show this.** A computed coefficient-norm tail is at most $3\times10^{-14}$ K beyond degree 44. Beyond degree 32 the bound is only $7\times10^{-7}$ K. So the M14 agreement of $10^{-11}$ between degrees 32 and 44 is empirical at its samples. It is anchored by an essentially exact degree-44 series.
- **Exact face contact was verified only with prescribed motion.**
- **M14 used two resolutions and one configuration.**

## 1. Reference validity (Stage A)

The reference is a separate solver. It uses a front-fixing transformation, Chebyshev collocation and Radau IIA, and imports nothing from `src/` (a test enforces this). The walls are cooled and then reheated on a fixed smooth schedule. The interface moves only by the Stefan condition. No trajectory, turn, velocity or flux history is prescribed. The wall amplitude, period and horizon were selected by a documented reference-only screen before the protocol was frozen.

Two genuine reversals emerge:

| Turn | Time (s) | Position (m) | Jump signs | Slope (W/(m² s)) |
|---|---:|---:|---|---:|
| 1 | 0.375295176886 | 0.564898950572 | + → − | −5.18 |
| 2 | 0.833625675327 | 0.503369194223 | − → + | +5.85 |

The jump never comes within 0.130 W/m² of zero outside ±0.025 s of either turn. Exactly two sign changes occur on a 2201-point sampling, so there are no tangencies. Other physical properties of the reference:

- The front stays in [0.500, 0.565] m.
- Both individual fluxes stay at or above 1.052 W/m².
- The walls stay strictly signed, with $g_1\in[0.476,1.699]$ K and $g_2\in[-0.493,-0.413]$ K.
- The phase temperatures have the physical signs everywhere sampled.

Independent residual checks:

| Check | Residual |
|---|---:|
| Physical-coordinate heat equation | $2.2\times10^{-7}$ K/s |
| Saturation | $1.0\times10^{-15}$ K |
| $H\dot s-(q_1-q_2)$ | $5.2\times10^{-9}$ W/m² |
| Global energy | $4.7\times10^{-12}$ J/m² |
| Phase energy | $4.6\times10^{-12}$ J/m² |

**Benchmarks.** Both analytical benchmarks are recovered over 0.375 s at $N=24$:

| Benchmark | Position error (m) | Flux error (W/m²) | Displacement (m) |
|---|---:|---:|---:|
| M11 Neumann, advancing | $4.4\times10^{-14}$ | $2.1\times10^{-12}$ | +0.175 |
| M12 receding wave, solidification | $1.1\times10^{-15}$ | $6.5\times10^{-14}$ | −0.1125 |

**Reference uncertainty.** Differences from the $N=40$, `rtol` $=10^{-12}$ configuration:

| Quantity | $N=16$ | $N=24$ | $N=32$ | `rtol` $10^{-10}$ | `rtol` $10^{-11}$ | Adopted $U$ | Limit |
|---|---:|---:|---:|---:|---:|---:|---:|
| Front position (m) | 3.1e-12 | 2.2e-13 | 2.3e-13 | 1.2e-11 | 1.0e-12 | 1.0e-12 | 1e-6 |
| Individual flux (W/m²) | 3.9e-8 | 1.7e-10 | 3.6e-12 | 6.3e-11 | 1.3e-11 | 1.3e-11 | 1e-4 |
| Turn time (s) | 3.6e-13 | 3.1e-13 | 1.1e-13 | 5.9e-12 | 6.4e-13 | 6.4e-13 | 1e-5 |
| Turn position (m) | 9.1e-14 | 7.8e-14 | 1.1e-14 | 1.2e-12 | 1.7e-13 | 1.7e-13 | 1e-6 |
| Heats (J/m²) | 7.2e-11 | 2.9e-12 | 2.5e-12 | 5.4e-11 | 4.9e-12 | 4.9e-12 | 1e-5 |
| Cell inventory (J/m²) | 1.1e-14 | 1.5e-14 | 2.1e-14 | 4.2e-13 | 4.0e-14 | 4.3e-14 | 1e-7 |

Spatial differences reach the floor by $N=24$–$32$, and temporal differences fall about tenfold per tenfold drop in `rtol`. Every uncertainty is at least $10^6$ times below the tolerance it supports. The temporal ladder also covers the Radau Newton tolerance and the dense-output interpolation used to transfer the trajectory onto production time levels. **The reference is qualified.**

## 2. Prescribed-motion verification (Stage B)

The existing two-sided operator advanced exact initial inventories with the front set to the reference trajectory, and the walls carried the physical schedule. All nine grids passed every criterion.

| N | Reference turn 1 / 2 face distance (cells) | Turn 1 / 2 signed error (µs) | Peak liquid / solid / net flux error | Max heat error (J/m²) | Strict traversals fwd / back |
|---:|---:|---:|---:|---:|---:|
| 32 | 0.077 / 0.108 | +111.71 / +116.29 | 0.521% / 0.395% / 0.0234 | 4.98e-04 | 3 / 2 |
| 33 | 0.358 / 0.389 | +90.94 / +101.51 | 0.392% / 0.555% / 0.0187 | 4.68e-04 | 3 / 2 |
| 35 | 0.229 / 0.382 | +86.00 / +90.72 | 0.368% / 0.524% / 0.0176 | 4.14e-04 | 3 / 2 |
| 64 | 0.154 / 0.216 | +27.93 / +29.59 | 0.260% / 0.200% / 0.0117 | 1.24e-04 | 6 / 4 |
| 66 | 0.283 / 0.222 | +26.74 / +27.86 | 0.253% / 0.194% / 0.0114 | 1.17e-04 | 6 / 4 |
| 70 | 0.457 / 0.236 | +20.07 / +24.82 | 0.238% / 0.183% / 0.0107 | 1.04e-04 | 6 / 4 |
| 128 | 0.307 / 0.431 | +7.01 / +7.82 | 0.130% / 0.100% / 0.0059 | 3.12e-05 | 13 / 8 |
| 132 | 0.433 / 0.445 | +6.01 / +7.41 | 0.126% / 0.097% / 0.0057 | 2.93e-05 | 13 / 8 |
| 140 | 0.086 / 0.472 | +5.73 / +6.75 | 0.119% / 0.091% / 0.0054 | 2.60e-05 | 14 / 9 |

The peak net-flux error is $0.75\,\Delta x$ W/m² in every case, and it occurs at $t=0$. It is the cut-cell flux reconstruction's first-order response to the curvature of the quadratic initial profile. The production fluxes at the first step are, for example, (3.0156, 1.9922) against (3, 2) at $N=32$.

Later errors are much smaller. Within ±0.025 s of the turns, the net error is at most $7.0\times10^{-4}$ W/m² on any grid. Other results:

- **Latent energy:** consistent to 0 J/m².
- **Conservation:**
  - Global and phase residuals are at most $1.2\times10^{-13}$ J/m², including the explicit motion impulse (at most $2.1\times10^{-4}$ J/m²).
  - The local residual is at most $1.0\times10^{-17}$ J/m².
- **Terminal accuracy:** profile and sensible errors are at most 0.024%.
- **Temperature bounds:** $T_1\le1.6865$ K against an envelope of 1.6993 K, and $T_2\ge-0.4892$ K against −0.4929 K, with no clipping.

## 3. Coupled verification (Stage C)

The coupled runs used the existing opt-in conservative Allen–Cahn update with normalized logistic injection, driven by the computed two-sided jump. The fixed mobility was the initial physical speed, 0.25 m/s. The production run received only the following inputs:

- the initial inventories
- the initial front and its logistic cell averages
- the wall schedule

The comparator phase row received a zero rate, and the reference entered only post-step diagnostics. All nine grids passed every criterion.

| N | Computed turn 1 / 2 face distance (cells) | Turn 1 / 2 signed error (µs) | Max half-height / logit / mass error (mm) | Near-turn net error (W/m²) | Max energy residual (J/m²) | Strict traversals fwd / back |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.0780 / 0.1086 | +42.89 / +116.13 | 0.2531 / 0.1483 / 0.06497 | 2.6e-04 / 7.0e-04 | 1.2e-14 | 3 / 2 |
| 33 | 0.3572 / 0.3880 | +30.23 / +106.17 | 0.2270 / 0.1511 / 0.06071 | 2.0e-04 / 6.4e-04 | 1.7e-14 | 3 / 2 |
| 35 | 0.2275 / 0.3813 | +30.96 / +94.46 | 0.2307 / 0.1440 / 0.05394 | 2.0e-04 / 5.7e-04 | 1.9e-14 | 3 / 2 |
| 64 | 0.1541 / 0.2160 | +10.65 / +29.48 | 0.1628 / 0.1154 / 0.01624 | 6.5e-05 / 1.8e-04 | 1.7e-14 | 6 / 4 |
| 66 | 0.2839 / 0.2228 | +10.26 / +27.77 | 0.1661 / 0.1120 / 0.01529 | 6.1e-05 / 1.7e-04 | 4.2e-14 | 6 / 4 |
| 70 | 0.4565 / 0.2362 | +6.32 / +24.75 | 0.1571 / 0.1075 / 0.01358 | 4.6e-05 / 1.5e-04 | 2.6e-14 | 6 / 4 |
| 128 | 0.3074 / 0.4315 | +2.67 / +7.73 | 0.1043 / 0.0793 / 0.00406 | 1.6e-05 / 6.2e-05 | 4.5e-13 | 13 / 8 |
| 132 | 0.4331 / 0.4449 | +2.07 / +7.32 | 0.1011 / 0.0793 / 0.00381 | 1.4e-05 / 3.0e-04 | 3.5e-13 | 13 / 8 |
| 140 | 0.0861 / 0.4719 | +2.16 / +6.66 | 0.0994 / 0.0760 / 0.00338 | 1.3e-05 / 2.0e-04 | 4.0e-13 | 14 / 9 |

**Reversals.** Every case reproduced exactly two genuine reversals, in the order +→− then −→+. There were no spurious reversals and no zero-speed contacts. The phase-mass increments independently gave motion signs [+, −, +].

**Fluxes and heat.** Peak flux errors matched Stage B to within 0.002 percentage points, and were again set by the initial curvature. The maximum cumulative heat discrepancy was $3.9\times10^{-4}$ J/m².

**Energy.**

| Quantity | Result |
|---|---|
| Latent error | at most $2.6\times10^{-4}$ J/m², against an exact excursion of 0.2596 J/m² (0.10%) |
| Global and phase residuals | at most $4.5\times10^{-13}$ J/m² |
| Local residual | at most $1.0\times10^{-17}$ J/m² |
| Phase-mass closure | at most $1.1\times10^{-13}$ m |
| Phase range | $[7.7\times10^{-21},\,1+1.4\times10^{-14}]$ |
| $\phi=1/2$ crossing | single at every step |

Temperature bounds matched Stage B. The terminal profile and sensible errors were at most 0.025%.

## 4. Cell-face and merged-volume turning-point sensitivity

The protocol did not place any turn on a face. Alignment varied only through the cell count. Computed turn face distances spanned 0.078–0.472 cells, including near-face turns at 0.078 cells ($N=32$) and 0.086 cells ($N=140$).

- **Near-face turns are not outliers.** They have neither the largest time errors nor any topology activity. No raw floor-index switch, strict traversal or merged-group switch occurred within ±0.025 s of any turn on 16 of the 18 turn windows in each stage.
- **The exceptions are turn 2 at $N=132$ and $N=140$.** These turns sit near mid-cell (0.445 and 0.472). Each phase's merged group switched twice there, once on approach and once on retreat, with no face traversal. This is the same mid-cell location that M14 identified.
  - The largest flux-error jump at those switches was $2.6\times10^{-4}$ W/m².
  - The windowed net error rose to $3.0\times10^{-4}$ and $2.0\times10^{-4}$ W/m², against $6.2\times10^{-5}$ at $N=128$. That is about 4×, but still 500× below its tolerance.
  - The turn-time errors there were not degraded (+7.32 and +6.66 µs against +7.73 µs at $N=128$).
- **Whole-campaign maximum.** The largest topology-linked flux-error jump was 0.0077 W/m², at $N=32$, away from the turns.
- **No defects.** There was no repeated remapping, apparent latent double-counting, temperature undershoot or spurious reversal. No hysteresis rule was used.

The exact-face edge case was not repeated. M14's prescribed-motion test remains the evidence for it.

## 5. Reversal-time accuracy, alignment and refinement

All reversal errors are positive (late). For the base grids $N=32,64,128$:

| Measure | $N=32$ | $N=64$ | $N=128$ | Successive ratios |
|---|---:|---:|---:|---|
| Stage B, turn 1 (µs) | 111.7 | 27.9 | 7.01 | 4.00, 3.98 |
| Stage B, turn 2 (µs) | 116.3 | 29.6 | 7.82 | 3.93, 3.79 |
| Stage C, turn 1 (µs) | 42.9 | 10.65 | 2.67 | 4.03, 3.99 |
| Stage C, turn 2 (µs) | 116.1 | 29.5 | 7.73 | 3.94, 3.81 |
| Phase-mass front error (mm) | 0.0650 | 0.0162 | 0.0041 | 4.0, 4.0 |
| Cumulative heat error, Stage B (J/m²) | 5.0e-4 | 1.24e-4 | 3.1e-5 | about 4 each |

Within each level, the alignment spread of the coupled turn-time errors fell as follows:

| Level | Turn 1 spread (µs) | Turn 2 spread (µs) |
|---|---:|---:|
| 1 | 12.7 | 21.7 |
| 2 | 4.3 | 4.7 |
| 3 | 0.60 | 1.06 |

The reported half-height and logit front estimators converge more slowly: 0.253 → 0.163 → 0.104 mm, and 0.148 → 0.115 → 0.079 mm. They remain below $\Delta x/2$ plus the allowance.

The peak flux error is set by the initial-profile curvature and is first order, with ratios of 2.0.

**Interpretation.** The ratios across three levels are consistent with second order for the reversal times, phase-mass front and accumulated heat. That is observed behaviour on one problem, not a demonstrated asymptotic order. The second turn's ratio falls slightly from 3.93 to 3.79.

## 6. Computational cost

The ceiling was 600 CPU s, and the ledger in the evidence file records all 12 entries, including one failed exploratory run.

| Item | CPU s |
|---|---:|
| Baseline suite | 68.82 |
| Reference development, screening and one failed run (wrong `brentq` tolerance) | 6.07 |
| Smoke and timing estimate | 0.93 |
| M14 series review | 0.35 |
| Stage A | 3.05 |
| Stage B (pilot projection 75.6, cap 434) | 53.11 |
| Stage C (pilot projection 170.5, cap 381) | 112.33 |
| New tests | 3.77 |
| Final suite | 72.95 |
| **Total** | **321.38** |

## 7. Regression results

The final suite gave **120 passed and 3 strict expected failures** in 72.95 CPU s. That is the 113 baseline tests plus 7 new ones. The xfail identities are unchanged:

- two legacy heat-flux-closure tests
- one M2 mirrored-bounds test

The full suite covers M4/M6 reproducibility, M10 isolated two-sided, M11 Neumann, M12 advancing and solidification, M13 single reversal, the M14 repeated-reversal reference, topology and coupled cases, and the prescribed-growth golden values. All passed. No existing test was modified.

The new tests are:

- [tests/test_forward_reference.py](../../tests/test_forward_reference.py): reference independence, benchmark recovery, emerging turns, compatible initial data, and the coupled driver's reference-free signature
- [tests/test_m15_coupled.py](../../tests/test_m15_coupled.py): prescribed and coupled $N=33$ golden reproducibility

## 8. Remaining limitations

- **One configuration.** There was one material set, one Stefan number, one wall schedule and one excursion (65 mm, about 2–9 cells). Robustness to other diffusivity and conductivity ratios, larger or smaller excursions, or more reversals is untested.
- **First-order initial flux error.** The production interface flux is first order in $\Delta x$ when the profile is curved at the front. Here this sets the peak flux error at $t=0$. It did not affect the gated quantities but would matter for strongly curved profiles.
- **Lagged walls.** Walls are evaluated at the start of each step, as in M14. This is first order in time and was not separately isolated.
- **Exact face contact.** The exact-face coupled edge case remains unverified. It is physically non-generic, and the prescribed M14 test is the only evidence.
- **Matched density and plane geometry only.** There is no curvature, density jump or 3D coupling.

## 9. Recommendation for M16

**GO**, subject to approval, for matched-density planar robustness against the same independent forward reference:

- a small preregistered matrix of material ratios and Stefan numbers, including a solid-side-dominated case
- at least three reversals over a longer horizon
- one case with a deliberately curved initial interface profile, to bound the first-order initial-flux effect

Curved interfaces, unequal densities and 3D boiling remain out of scope until approved.
