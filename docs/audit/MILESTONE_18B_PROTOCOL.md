# M18b protocol

Frozen after the reference stage, at commit `a5bea54` plus the Stage A evidence, and **before any production comparison**. `src/`, production defaults and M1–M18a evidence are read-only. Supporting documents: [derivation](MILESTONE_18B_DERIVATION.md) and [M18a report](MILESTONE_18A_REPORT.md).

## Reference methodology and qualification (executed as Stage A)

The reference is the front-fixed Chebyshev–Radau cylindrical solver (`radial_forward_reference.py`) with $N=40$, `rtol` $10^{-12}$ and `atol` $10^{-13}$. The ladders are $N=24,32$ and `rtol` $10^{-10},10^{-11}$, over the full horizon. The uncertainty $U$ is the larger of the $N=32$ and `rtol` $10^{-11}$ differences.

| Quantity | Limit on $U$ | Measured, W1 | Measured, W2 |
|---|---:|---:|---:|
| Front position (m) | $10^{-7}$ | 6.0e-13 | 7.6e-13 |
| Interface flow (W/(m·rad)) | $10^{-6}$ | 6.1e-12 | 2.7e-12 |
| Jump | $10^{-6}$ | 7.7e-12 | 2.9e-12 |
| Heats | $10^{-7}$ | 1.9e-12 | 9.8e-13 |
| Turn time (s) | $10^{-5}$ | 1.8e-12 | 9.2e-13 |
| Turn position (m) | $10^{-7}$ | 5.0e-13 | 2.7e-13 |
| Inventory | $10^{-8}$ | 4.4e-15 | 3.9e-15 |

Every limit is at least 100× below the production tolerance that uses it.

The other reference gates were frozen in the committed code before they ran. All passed:

- **Analytical recovery** of RA, RB and RS at $N=40$, `rtol` $10^{-12}$: position ≤ $10^{-10}$, flow ≤ $10^{-9}$, inventory ≤ $10^{-10}$, profile ≤ $10^{-9}$, sensible ≤ $10^{-10}$, energy ≤ $10^{-10}$, and correct displacement sign.
- **Steady ln r**: drift ≤ $10^{-12}$ and flows ≤ $10^{-10}$.
- **Planar limit**: difference ratio between $R=10^3$ and $10^4$ in [8.5, 11.5].
- **Wall-driven physical checks**:
  - required genuine reversals, matching sampled and event counts, alternating signs
  - $|dJ/dt|\ge0.1$ at turns; $|J|\ge0.01$ outside ±0.025 s
  - front at least 0.1 m from both walls; both flows ≥ 0.1; $g_0>0$ and $g_1<0$
  - heat-equation residual ≤ $10^{-5}$ K/s; sign ≤ $10^{-10}$; Stefan ≤ $10^{-6}$; saturation ≤ $10^{-12}$
  - energy and phase residuals ≤ $10^{-10}$

Later stages re-solve the reference and must reproduce the Stage A turn times within $10^{-12}$ s.

## Physical configurations (fixed)

Both configurations use $k=(1,2)$ W/(m K), $C=(2,3)$ J/(m³ K), $H=4$ J/m³, $q^0=(3,2)$ W/m², period 1 s, and log-plus-quadratic compatible initial profiles (derivation §5).

| Case | Annulus (m) | $s_0$ (m) | $A$ (K) | Horizon (s) | Reference turns (s) | Front range (m) | $\kappa\Delta r$ at N = 32 |
|---|---|---:|---:|---:|---|---|---:|
| W1 (principal) | [0.2, 1.2] | 0.6 | 0.6 | 1.1 | 0.37737 (+→−), 0.75952 (−→+) | 0.600–0.669 | 0.047–0.052 |
| W2 (curvature) | [0.1, 1.1] | 0.3 | 0.4 | 1.1 | 0.27630, 0.65896 | 0.300–0.362 | 0.086–0.104 |

## Production comparison (Stage C)

**Operator.** The unchanged `RadialTwoSidedStefan`, with prescribed $s(t_i)$ from the reference dense output.

**Data flow.**

- Initial inventories are exact, in closed form.
- Walls are the schedule at each step start.
- $\Delta t=H/\lceil H\alpha_{\max}/(0.075\Delta r^2)\rceil$, with positivity enforced every step.
- Errors at step $i$ are measured against the reference at $t_i$.

**Grids.**

| Priority | Case | Grids |
|---:|---|---|
| 3 | W1 | $N\in\{32,33,35,64,66,70,128,132,140\}$ ($\Delta r=1/N$) |
| 5 | W2 | $N\in\{32,64,128\}$ |

A case is skipped as *unexecuted (budget)* if 1.5× its pilot projection exceeds the remaining stage cap.

**Geometric-conservation gate**, executed first:

- advancing, receding, reversal through zero speed, face crossings both ways, thin cut cells ($10^{-15}$ relative)
- the saturated field stays exactly zero
- energy identity ≤ $10^{-13}$ relative, using the exact annular latent change
- signs preserved

**Mandatory criteria per case.** Here $F_{\max}=\max|F_{\text{ref}}|$ over the run, and the heat scale is $\max|$reference interface or wall heat$|$.

| Criterion | Requirement |
|---|---|
| Individual interface flow | peak relative error ≤ 5 % |
| Net Stefan flow | peak absolute error ≤ $0.05F_{\max}$ overall, and ≤ $0.02F_{\max}$ within ±0.025 s of each reference turn |
| Signs | net sign agreement outside the turn windows |
| Reversals | the genuine sign changes of the computed jump equal the reference sequence, with no extra events and every $|\Delta t|\le0.025$ s |
| Accumulated heat | interface heats (each side and net) and wall heats ≤ 0.5 % of the heat scale at every step |
| Energy | global (including the prescribed-motion impulse), phase and local residuals ≤ $10^{-11}$ J/(m·rad), maximum over the run |
| Profile | L1 at each reference turn, at mid-horizon and at the end ≤ 1 % |
| Terminal sensible change | ≤ 1 % |
| Bounds | phase energy signs held; $\max|\theta|$ within the wall and initial envelope + $10^{-12}$ |
| Positivity | margin ≥ 0 throughout |
| Face crossings | ≥ 1 strict traversal each way, wherever the reference traverses both ways on that grid |
| Grouping | largest flow-error jump at a switch ≤ $0.05\min|F_{\text{ref}}|$ |

Individual flows are scored separately, so cancellation in the net cannot hide reconstruction error.

**Refinement (mandatory).** On the base grids 32 → 64 → 128, for each executed configuration, the following decrease monotonically:

- the maximum peak relative flow error
- the maximum interface-heat error
- the maximum absolute reversal error

**Reported only:**

- fitted orders over the actual $\Delta r$: initial error, post-window ($t>10\Delta r^2/\alpha_{\min}$) error, peak error, heat, reversal, profile, energy
- alignment spreads
- the switch log: time, radius, face distance, velocity, errors before and after, margin, energy residual, near-turn flag
- $\kappa\Delta r$
- the planar-latent gap

No general convergence order is claimed.

## Budget

The ceiling is 750 CPU s in total. The ledger includes the baseline (80.20 s), every screening, development and smoke run, Stage A (13.87 s), and everything after.

The Stage C cap is the remaining budget minus a 130 s reserve for the final suite and tests. A 400-step pilot at $N=140$ is run first, and criteria are never relaxed to fit.

## Decision

- **GO:** Stage A passed, the geometric gate passes, every W1 case passes, and W1 refinement is monotone. W2 is required only if executed; any executed W2 failure is NO-GO.
- **CONDITIONAL GO:** W1 passes, but W2 is unexecuted for budget.
- **NO-GO:** any mandatory failure.

Warnings are recorded and never suppressed. The diagnostic floors are $10^{-15}$ relative and $10^{-14}$ J/(m·rad).
