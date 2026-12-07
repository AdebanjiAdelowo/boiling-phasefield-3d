# M9 verification report

**Decision: GO for M10 verification, starting with isolated two-sided planar thermal flux tests and subject to approval.**

## Provenance

M9 started from the completed M8 commit `693a43d` on `research/heat-flux-closure`. The workspace contained a draft M9 runner and an untracked `.DS_Store`. The supplied baseline run at that commit reported 93 passes and 3 expected failures. All three xfail markers are strict. The protocol was committed at `336c2fd` before the timing pilot or any scientific time stepping. The executable for the pilot and stages A and B was `71a4bdf`. The JSON includes platform, dependency versions and per-section provenance. M1 through M8 evidence and production solver code remain byte-for-byte unchanged. [M9 protocol](MILESTONE_9_PROTOCOL.md) · [M8 report](MILESTONE_8_REPORT.md) · [M9 results](../../scripts/heatflux_audit/results/milestone_9.json)

## A. Source reweighting redistributes the rounding deficit

The high-word/low-word compensated reference at 0.25 mm separates the location where rounding creates the deficit from the location where it accumulates. The upper band is the set of cells with float64 phase above 1 − 10⁻⁶. Shares are signed, so small opposite-sign contributions elsewhere can produce shares above 100%.

| Elapsed s | Total signed deficit m | Upper share of rounding at creation | Upper share of full deficit | Upper share with source weights shared |
|---:|---:|---:|---:|---:|
| 0.5 | 2.866 × 10⁻¹⁶ | 101.48% | 92.43% | 101.37% |
| 1 | 8.207 × 10⁻¹⁶ | 100.32% | 77.38% | 100.29% |
| 2 | 1.786 × 10⁻¹⁵ | 99.92% | 57.46% | 99.86% |
| 5 | 7.852 × 10⁻¹⁵ | 99.89% | 37.45% | 99.86% |

At five seconds, the cumulative rounding term leaves 7.845 × 10⁻¹⁵ m in the cells that form the final upper-band mask. Source reweighting subtracts 4.902 × 10⁻¹⁵ m there and adds 4.853 × 10⁻¹⁵ m within five interface widths. The direct conservative Allen–Cahn flux term subtracts about 2.1 × 10⁻¹⁸ m from the upper band, below the phase-mass diagnostic floor. Flux and source accounting close globally at the diagnostic scale. All four snapshots pass both weighted-L1 and pointwise closure checks for both trajectories. The largest measured weighted-L1 closure mismatch is below the volume diagnostic floor.

The intervention keeps the reference's Allen–Cahn dynamics and forces it to use the float trajectory's normalized source. The upper-band deficit then remains at 99.86%, against 37.45% for the full reference. This demonstrates source feedback as the dominant redistribution mechanism for the tested update. Near saturation, the rounded trajectory retains larger logistic source weights where the compensated trajectory has advanced closer to unity. Normalization gives those cells a larger share of the same total injection and shifts the compensated trajectory's relative increment toward the interface. The flux term includes both diffusion and compression, so this accounting bounds their combined contribution. The study does not identify the individual contributions.

M8 reported that only 14.2% of the deficit remained in the band at 20 s. M9 reproduces the direction of that migration and identifies the mechanism through five seconds. The 20 s endpoint was taken from the archive and uses M8's deficit reconstruction. M9's reference compensates state additions while evaluating the original float64 RHS on the high word. It measures the effect relative to that discrete update and does not bound all spatial-discretization or RHS errors.

## B. Fine-grid coupled alignment

All eight offsets ran to five seconds at 0.25 mm. The temperature initialization used exact analytical cell averages. Both E1 and E2 refer to the right half, with reflection checked independently. Positive E1 and E2 place the numerical front ahead of the analytical one. The three heat errors are signed relative to their respective exact cumulative components.

| Offset | E1 µm | E2 µm | Matched phase-only E1 µm | Latent | Sensible | Wall | Outward crossings per half |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0/8 | +1.787 | +0.011 | +1.776 | +0.00081% | -0.00738% | +0.00008% | 6 |
| 1/8 | +2.353 | +0.011 | +2.343 | +0.00080% | -0.00730% | +0.00008% | 6 |
| 2/8 | +2.394 | +0.011 | +2.384 | +0.00080% | -0.00730% | +0.00008% | 6 |
| 3/8 | +2.084 | +0.011 | +2.074 | +0.00080% | -0.00731% | +0.00008% | 5 |
| 4/8 | +1.589 | +0.011 | +1.579 | +0.00080% | -0.00735% | +0.00007% | 5 |
| 5/8 | +1.083 | +0.011 | +1.073 | +0.00081% | -0.00740% | +0.00007% | 5 |
| 6/8 | +0.734 | +0.011 | +0.723 | +0.00081% | -0.00746% | +0.00007% | 5 |
| 7/8 | +0.710 | +0.011 | +0.699 | +0.00082% | -0.00755% | +0.00007% | 5 |

| Configuration | Mean E1 µm | Terminal E1 range µm |
|---|---:|---:|
| M8 coupled, 0.5 mm | +2.266 | 3.431 |
| M8 matched phase-only, 0.5 mm | +2.224 | 3.434 |
| M9 coupled, 0.25 mm | +1.592 | 1.685 |
| M9 matched phase-only, 0.25 mm | +1.581 | 1.685 |
| M7 phase-only, 0.25 mm, archived in M8 | +1.583 | 1.685 |
| M8 phase-only, 0.125 mm | +0.988 | 0.881 |

The coupled/phase-only terminal E1 range ratio is 0.9998, within [0.75, 1.25]. The maximum pointwise difference is 0.011 µm, within the 0.5 µm tolerance. The maximum absolute coupled E1 is 2.394 µm. The E2 mean is +10.811 nm and its range across offsets is 0.184 nm. The coarse and fine coupled results support the phase-only alignment interpretation over this range of settings. No convergence order was fitted.

M6 fine A and B correspond to M9 offsets 0 and 1/2. Their archived E1 values were +1.787 and +1.589 µm, respectively. M9 reproduced both fronts to within 3.47 × 10⁻¹⁸ m. Among the other terminal fields checked, the largest differences were 3.47 × 10⁻¹⁸ m in phase-mass front, 1.04 × 10⁻¹⁷ kg/m² in converted mass and 7.99 × 10⁻¹⁴ J/m² in the energy fields. This is agreement at floating-point diagnostic scales. [M6 archive](../../scripts/heatflux_audit/results/milestone_6.json)

All eight cases passed the registered thermal and M3 checks. The maximum absolute heat errors over both halves were 0.00082% latent, 0.00755% sensible and 0.00008% wall. The peak physical and update energy residuals were 1e-10 and 2.16e-11 J/m², respectively. The maximum mass residual was 7.91e-15 m. The minimum tracked vapour superheat was 0.0158 K and the tracked temperature range was [0, 9.92967] K. Temperature and phase mirror differences had maxima 0 K and 0, and the mirrored half-height fronts agreed to the positional floor. Crossing events paired left and right, with zero inward crossings and two crossings at every stored state. Clipping, velocity rescaling and saturation remap heat all recorded zero.

## CPU budget and regression

| Stage | Pilot projection, CPU s | Measured, CPU s | Stage cap, CPU s |
|---|---:|---:|---:|
| Pilot | | 0.34 | 10 |
| A, deficit redistribution | 14.42 | 16.14 | 45 |
| B, coupled and matched phase-only | 177.06 | 215.07 | 320 |
| **Total experiments** | | **231.55** | **420** |

Stage C was analytical and ran no new-physics benchmark. All experiments ran locally on CPU. The unchanged regression suite completed separately in 91.23 s wall time with **93 passed and 3 strict expected failures**. The expected failures cover the legacy Stefan rate, the legacy energy source, and repeated crossings under the M2 thermal stencil.

## M10 recommendation

**GO**, under the M9 rule, for the proposed M10 verification sequence, beginning with isolated two-sided thermal flux tests. Stage A explains redistribution in the diagnostic update, Stage B preserves thermal accuracy and conservation across the eight offsets, and the proposed two-sided motion follows from a signed flux jump and an energy balance across both phases. Approval is required before implementation or benchmark runs. [M10 proposal](MILESTONE_10_TWO_SIDED_STEFAN_PROPOSAL.md)

The scientific evidence covers planar matched-density Stefan motion over five seconds, two coupled grid spacings, one interface-width ratio and eight sampled offsets per grid. The deficit intervention uses prescribed growth. It leaves the precise 20 s spatial partition, the separate effects of diffusion and compression, and the long-time drift exponent unresolved. The two-sided derivation defines an independent verification target. Its discretization and crossing behavior remain to be tested.
