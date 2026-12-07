# M15 protocol

Frozen at base `2bcbebd` on `research/heat-flux-closure` before any production comparison. Production code, production defaults and M1–M14 evidence are read-only. Supporting documents: [derivation](MILESTONE_15_DERIVATION.md) and [M14 review](MILESTONE_14_INDEPENDENT_REVIEW.md). Code: `scripts/heatflux_audit/forward_reference.py`, `m15_reference.py` and `m15.py`.

## Physical problem (fixed)

| Item | Value |
|---|---|
| $C$, $k$, $H$ | (2, 3) J/(m³ K), (1, 2) W/(m K), 4 J/m³ |
| Domain | $L=1$ m, liquid on the left |
| Start | $s_0=0.5$ m |
| Initial flux pair | $q^0=(3,2)$ W/m² |
| Initial profiles | compatible quadratics from the derivation |
| Liquid wall | $g_1=g_1^0+\dot g_1^0\sin(2\pi t)/(2\pi)-0.6(1-\cos 2\pi t)$ |
| Solid wall | $g_2=g_2^0+\dot g_2^0\sin(2\pi t)/(2\pi)$ |
| Horizon | 1.1 s |

The intended benchmark has exactly two genuine sign changes of $q_1-q_2$ in $(0,1.1)$ s, in the order $+\to-$ then $-\to+$. The interface position, its turns and the flux history are taken only from the forward reference.

## Stage A: independent reference qualification (mandatory)

Reference configuration: $N=40$ nodes per phase, Radau with `rtol` $=10^{-12}$ and `atol` $=10^{-13}$. Spatial ladder $N=16,24,32,40$. Temporal and nonlinear ladder `rtol` $=10^{-10},10^{-11},10^{-12}$. Differences are measured at 1101 uniform times, at the turns and over the terminal inventories of every production grid.

Uncertainty $U$ is the larger of the $N=32$ and `rtol` $=10^{-11}$ differences from the reference configuration. Each limit is at most 1% of the tightest production tolerance that uses that quantity.

| Quantity | Limit on $U$ |
|---|---|
| Front position | $10^{-6}$ m |
| Individual flux | $10^{-4}$ W/m² |
| Jump | $10^{-4}$ W/m² |
| Wall and interface heats | $10^{-5}$ J/m² |
| Turn time | $10^{-5}$ s |
| Turn position | $10^{-6}$ m |
| Cell inventory | $10^{-7}$ J/m² |

Physical checks on the reference configuration:

- Exactly two event-detected turns, signs $[(+,-),(-,+)]$, and exactly two sign changes on a 2201-point sampling.
- $|dJ/dt|\ge0.1$ W/(m² s) at each turn, so no tangency.
- $|J|\ge0.01$ W/m² outside ±0.025 s of each turn.
- Front within $[0.05,0.95]$ m.
- Both fluxes at least 0.5 W/m².
- Walls strictly signed ($g_1>0$, $g_2<0$).
- Heat-equation residual in physical coordinates at most $10^{-5}$ K/s (41 times, 9 points per phase).
- Phase-sign violation at most $10^{-10}$ K.
- Saturation residual at most $10^{-12}$ K.
- Stefan residual $|H\dot s-J|\le10^{-6}$ W/m².
- Global and phase energy residuals at most $10^{-10}$ J/m².

Benchmarks:

- M11 Neumann advancing recovery, and M12 receding-wave recovery with negative displacement.
- Each over 0.375 s at $N=24$: position error at most $10^{-10}$ m, flux error at most $10^{-8}$ W/m², energy residual at most $10^{-10}$ J/m², and correct displacement sign.

The reference is solved again identically at the start of Stages B and C, and must requalify.

If Stage A fails, stop. Do not alter the wall schedule or prescribe motion.

## Production grids, alignment and time steps

Cell counts $N\in\{32,33,35\}$, $\{64,66,70\}$ and $\{128,132,140\}$ give three resolution levels with three alignments each. The physical problem is identical across all nine. Alignment changes only through $\Delta x=1/N$. Normalised face distance is $|x/\Delta x-\operatorname{round}(x/\Delta x)|$, reported for the reference turns and for each computed turn. No case is forced to turn on a face.

Steps: $n=\lceil 1.1\,\max\alpha\,N^2/0.075\rceil$ and $\Delta t=1.1/n$, which is within the operator's positivity limit. Walls are evaluated at the start of each step (the M14 convention). Production fluxes at step $i$ are compared with reference fluxes at $t_i$. The reference trajectory and heats are sampled from dense output at the production time levels. Transfer and interpolation error is bounded by the Stage A temporal-ladder difference.

## Stages B and C criteria (every case must pass every criterion)

Let $\epsilon$ be the reference value of $\max_t s-s_0$. Tolerances are absolute where the reference value can be near zero. Comparisons use the reference directly, without subtracting the Stage A uncertainty $U$, which is the conservative direction. Every $U$ is at most 1% of its tolerance. A margin smaller than $U$ would be reported as unresolved.

| Criterion | Requirement |
|---|---|
| Individual flux | peak $|q_j^h-q_j|/q_j\le10\%$ |
| Net flux | peak absolute error ≤ 0.25 W/m², and ≤ 0.15 W/m² within ±0.025 s of each reference turn |
| Accumulated heat | liquid, solid and net interface-heat discrepancy ≤ 0.03 J/m² at every step |
| Signs | genuine numerical reversals exactly $[(+,-),(-,+)]$, no extra reversal, net sign agreement outside the turn windows |
| Reversal time | $|t^h-t|\le0.025$ s for each turn |
| Face traversal | at least one strict traversal in each direction |
| Topology | the largest change in flux error at a topology switch ≤ 0.15 W/m² |
| Energy | global, phase and local residuals ≤ $10^{-9}$ J/m² (Stage B includes the motion impulse) |
| Latent | Stage B ≤ $10^{-11}$ J/m²; Stage C ≤ $0.05\,H\epsilon$ |
| Terminal profile | L1 ≤ 3% of the reference L1 magnitude, per phase |
| Terminal sensible | ≤ 2% of the same magnitude, per phase |
| Bounds | $T_1\ge-10^{-9}$, $T_2\le10^{-9}$, and both inside the wall and initial envelope ±$10^{-9}$ K |

Stage C additionally requires:

- phase in $[-10^{-8},1+10^{-8}]$
- a single $\phi=1/2$ crossing at every step
- phase-mass closure ≤ $10^{-11}$ m
- phase-mass motion signs $[+,-,+]$, with motions at or below $10^{-14}$ m unresolved
- maximum phase-mass front error ≤ $0.05\epsilon$
- maximum half-height error ≤ $\Delta x/2+0.05\epsilon$

The local-logit front is diagnostic only. Zero-speed contacts without a sign change are recorded separately. No hysteresis, clipping or thermal correction is permitted.

## Stage gates and order

1. Baseline suite: 113 passed, 3 strict xfail.
2. Stage A must pass.
3. Stage B must pass for all nine grids, which is required before C.
4. Stage C.
5. Final full suite with the new M15 tests. All previous tests must pass unchanged, and the xfail identities must be preserved.

A stage stops at the first failing case and the outcome is recorded. Code fixes for crashes that do not affect advancing the state may be rerun. Every attempt is logged.

## Reported, not gated

- Refinement per level: maximum and spread of reversal-time errors, flux and heat envelopes, front errors and terminal front spread.
- Turn face distances.
- Topology events near each turn.
- Logit front.

No convergence order is claimed from fewer than three levels, and none is claimed without a consistent ratio across levels.

## Budget

The ceiling is 600 CPU s in total, including the baseline suite (68.82 s), every development and exploratory run (ledgered), pilots, all stages and the final suite.

Before each of B and C, a 400-step pilot at $N=140$ is extrapolated to all nine grids with 1.5× headroom. The stage proceeds only if the projection, plus a reserve of 1.25× the baseline suite (86 s) for the final regression, fits within the remaining budget. Otherwise stop at the last completed gate and request approval. Acceptance criteria and case lists are not reduced to fit.

There is no GPU, HPC or external compute. The diagnostic floors are $10^{-14}$ m, s and K, and $10^{-13}$ W/m² and J/m².

## Decision

- **GO:** Stage A qualified, Stage B passed and Stage C passed.
- **CONDITIONAL GO:** Stage A qualified, but B or C is incomplete for budget or another non-failure reason.
- **NO-GO:** an unreliable reference, any mandatory failure in B or C, a wrong, missing or extra reversal, or a conservation or stability defect.

An unexecuted stage is never counted as passed.
