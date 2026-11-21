# M12 planar Stefan verification and alignment diagnosis

**GO for M13 matched-density planar verification, subject to approval.**

## Provenance and M11 metric audit

M12 began on `research/heat-flux-closure` at `a14d662`, with only the existing untracked `.DS_Store`. The baseline reproduced 103 passes and three strict expected failures. The protocol was committed at `ed043fc` before the numerical pilots. Stage A ran from `943be27` and Stage B from `bf69454`. Production operators, defaults and historical evidence were preserved. [Protocol](MILESTONE_12_PROTOCOL.md) · [M11 report](MILESTONE_11_REPORT.md) · [M12 data](../../scripts/heatflux_audit/results/milestone_12.json)

M11's 0.099141 and 0.097222 mm values are ranges across three alignments of the *signed terminal error* in the linearly interpolated half-height position. Each analytical comparison uses that run's terminal similarity age. Initial phase masses were aligned to the analytical fronts, while an estimator-specific initial half-height offset remained in the absolute position error. The range neither subtracts initial half-height error nor takes a maximum in time. Interpolation depends only on the bracketing phase samples and grid centres.

## Stage A, isolating the alignment error

Two phase-only evolutions start from the same sampled, mass-matched logistic field and share the exact analytical speed and quadrature. One retains Allen–Cahn transport, while the other advances only the normalized logistic source. A third control samples a rigid logistic at the same quadrature-driven mass. Comparing shape offsets relative to phase mass gives a telescoping decomposition. M12 adds three coupled alignments at 1/64 m and uses the archived coupled results at the original offsets. Archived coupled fields contain E1 and E2 only. M12 extracts the two logit estimators from saved-in-memory phase samples in its new runs.

| dx (m) | Phase-only terminal E1 spread, eight offsets (µm) | E1 displacement-error spread (µm) | Local two-point logit terminal spread (µm) | Weighted logit terminal spread (µm) | Phase-mass terminal spread (µm) |
|---:|---:|---:|---:|---:|---:|
| 1/32 | 222.10 | 400.26 | 7.68 | 3.83 | 0.968 |
| 1/64 | 108.12 | 110.51 | 8.04 | 4.45 | 0.126 |

| dx (m) | Initial E1 offset spread (µm) | Rigid sampled shape-change spread (µm) | Source-only shape departure spread (µm) | Full-minus-source-only shape spread (µm) | Mean full-minus-source-only E1 shape (µm) |
|---:|---:|---:|---:|---:|---:|
| 1/32 | 214.79 | 398.58 | 1.28 | 16.06 | +195.03 |
| 1/64 | 107.27 | 99.71 | 0.42 | 14.03 | +129.51 |

Ranges are reported independently for each signed contribution. Their extrema need not occur at the same offset. The source-only departure measures the combined influence of the discrete normalized kernel, time stepping and evolving profile. Phase mass and exact left-endpoint injection agree to round-off. The difference between the full and source-only rows shows that conservative transport displaces the half-height location relative to mass, largely as a mean shape bias. On the *same* full phase profiles, replacing linear interpolation with the local two-point logit crossing cuts the terminal alignment spread to about 8 µm. The rigid-profile control and the explicit initial offsets show why linear interpolation is the dominant contributor to spread. Subtracting initial error does not cure it because the sampled front has moved to a different grid phase. The logit estimates are diagnostics and were not used for thermal geometry or calibration.

On the same offsets as the coupled samples, the phase-only and coupled E1 spreads were 95.46 and 99.14 µm at 1/32 m, and 108.12 and 107.46 µm at 1/64 m. The spread of the thermal mass offset was 2.05 and 0.91 µm respectively. Thermal feedback changed the half-height-minus-mass shape by at most 0.98 µm. The coupled and phase-only decomposition closed within the frozen tolerance, phase stayed bounded, and the new coupled offsets passed the M11 thermal and conservation checks. Stage A passed. The data resolve the original alignment question without a thermal operator change.

## Stage B references

The advancing case raises the right conductivity from 2 to 3 W/(m K) at fixed capacities. The new root is obtained from the dimensional jump using the similarity profiles, then checked against the dimensionless equation. The finite domain receives the exact right trace. At alignment zero the initial fluxes are 3.346 and 1.240 W/m². The cold side receives about 37.1% of the hot-side flux.

For the receding solution let \(y=x-s_0-vt\), \(v=-0.3\) m/s, and \(b_j=v/\alpha_j\). With prescribed interfacial flux constants \((Q_1,Q_2)=(0.7,1.9)\) W/m², take
$$
T_j(y)=\frac{Q_j}{k_j b_j}\big(e^{-b_j y}-1\big),
\qquad q_j(y)=Q_j e^{-b_j y}.
$$
Then \(-vC_jT'_j=k_jT''_j\), both temperatures vanish at the interface, and \(Q_1-Q_2=\rho L v\). Exact wall traces and cell integrals follow from these fields. The negative analytical displacement corresponds to loss of latent inventory. The numerical displacement is driven by the computed jump. Both references passed the derivative, cut-cell quadrature and phase energy checks. Maximum analytical phase balance residual was \(2.11\times10^{-15}\) J/m².

## Stage B results

Each of the 12 coupled cases passed its preregistered accuracy, sign, boundedness and conservation checks. Entries below are maxima over two alignments. Three entries in a heat-error column denote left, right and net flux separately.

| Reference | dx (m) | Absolute E1 / E2 (mm) | E1 spread (mm) | Peak relative flux errors (%) | Integrated relative heat errors (%) | Sensible / latent error (%) |
|---|---:|---:|---:|---:|---:|---:|
| Advancing | 1/32 | 0.2387 / 0.05533 | 0.1532 | 1.089, 0.791, 2.056 | 0.03703, 0.007298, 0.06274 | 0.1210 / 0.06274 |
| Advancing | 1/64 | 0.1574 / 0.01343 | 0.09879 | 0.546, 0.399, 1.030 | 0.008815, 0.001857, 0.01503 | 0.02848 / 0.01503 |
| Advancing | 1/128 | 0.08876 / 0.003328 | 0.02604 | 0.274, 0.200, 0.516 | 0.002148, 0.0004723, 0.003678 | 0.006899 / 0.003678 |
| Receding | 1/32 | 0.2069 / 0.01519 | 0.2002 | 0.920, 0.313, 0.859 | 0.01933, 0.01071, 0.02700 | 0.1569 / 0.02700 |
| Receding | 1/64 | 0.1287 / 0.003832 | 0.07471 | 0.462, 0.156, 0.430 | 0.004848, 0.002560, 0.006812 | 0.03928 / 0.006812 |
| Receding | 1/128 | 0.08266 / 0.0009382 | 0.05283 | 0.231, 0.0782, 0.215 | 0.001143, 0.0006436, 0.001668 | 0.009493 / 0.001668 |

Peak flux and E2 error envelopes decreased with refinement in both configurations. The two tested offsets do not establish an asymptotic convergence order or characterize the entire alignment cycle. The advancing cases had 2–12 outward crossings, while solidification had 2–8 inward crossings with no opposite crossings. The solidification runs released 0.225004–0.225061 J/m² of latent energy versus the exact 0.225 J/m². Over both configurations, the peak physical energy residual was (1.96	imes10^{-13}) J/m². Shifted temperatures stayed within the corresponding exact boundary intervals, with observed extrema −0.32667 to 1.98568 K in advancing runs and −1.25217 to 0.30238 K in receding runs. No clipping or heat correction was applied.

A physical change in sign of the flux jump was **unexecuted**. The independent solidification reference has a fixed negative velocity and supplies no evidence for transition through zero speed.

## Cost and regression protection

The Stage A pilot projected 10.05 CPU seconds, and the Stage B pilot projected 51.12. They were included in measured stage costs of 6.27 and 31.57 CPU seconds. The selected M4 and M6 coarse-A replays cost 9.28 and reproduced all seven archived terminal fields exactly. The baseline and final suites took 71.52 and 66.39 CPU seconds. Total recorded CPU use was **185.02 of 420 seconds**.

The final suite reported **105 passed and three strict expected failures**, including two new analytical-reference checks. The prescribed-growth golden values and the existing M10 isolated and M11 coupled regressions passed. M12 phase-only controls matched the archived M11 comparator fronts to 2.22e-16 m on the common offsets. M11 coupled endpoints were reused for the common-offset attribution. No historical artifact, existing test or production default changed. The signed solidification displacement fields were recomputed from the recorded start and endpoint geometry after correcting the reporting code. This did not change integration, tolerances or gate outcomes.

## M13 recommendation

**GO**, subject to approval, to derive and independently verify a matched-density planar transient whose Stefan jump crosses zero. Stage A resolved the observed alignment spread and both Stage B configurations passed. The tests cover prescribed finite-domain boundary traces, one new advancing property combination, and one fixed-speed solidification reference. A future sign-changing benchmark should check the individual fluxes, jump and latent inventory through the turn and across repeated face crossings. Keep half-height and mass fronts separate and retain the logit estimate as an alignment diagnostic.
