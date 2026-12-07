# M16 protocol

Frozen at base `3d1ce61` on `research/heat-flux-closure` before any production comparison. `src/`, production defaults and M1–M15 evidence are read-only. Supporting documents: [derivation](MILESTONE_16_DERIVATION.md). Code: `scripts/heatflux_audit/m16_reference.py` and `m16.py`, with the forward solver unchanged from M15.

Before freezing, the work was limited to:

- documented reference-only screens
- the static identity check, which applies production flux routines to analytical averages
- reference-only qualification trials
- truncated or $N=12$ smoke runs of the driver, which is not a protocol grid; their outputs were discarded

All of it is ledgered.

## Configurations (fixed)

The matrix is the table in derivation §2. All cases share:

- $L=1$ m, $s_0=0.5$ m, unit matched density
- $q^0=(3,2)$ W/m²
- wall amplitude 0.6 K, period 1 s

The quadratic profiles satisfy interface compatibility. CL uses linear profiles.

| Case | Horizon (s) | Required genuine reversals |
|---|---:|---:|
| B0L (principal) | 3.1 | ≥ 4; the screen gives 6, which are required in the frozen comparison |
| KC4, AD, SL, SH | 1.1 | 2 each |
| CQ, CL | 0.25 | none; the reference must have none |

A configuration with fewer genuine reversals than required fails Stage A. It is not replaced by prescribed motion or by retuned forcing.

## Stage A: independent references (mandatory, every configuration)

Reference: $N=40$ nodes per phase, Radau `rtol` $=10^{-12}$, `atol` $=10^{-13}$. Ladders: $N=16,24,32$ and `rtol` $=10^{-10},10^{-11}$. Differences are taken at $1000\times$horizon uniform times, at all turns, and over mid-horizon and terminal inventories of every production grid of that configuration.

The uncertainty $U$ is the larger of the $N=32$ and `rtol` $=10^{-11}$ differences. Flux differences before 0.01 s are reported separately, because of corner layers; this applies only to CL. Limits on $U$ (the M15 limits, each at most 1% of the tightest tolerance using it):

| Quantity | Limit |
|---|---|
| Front position | $10^{-6}$ m |
| Fluxes and jump | $10^{-4}$ W/m² |
| Heats | $10^{-5}$ J/m² |
| Turn time | $10^{-5}$ s |
| Turn position | $10^{-6}$ m |
| Inventories | $10^{-7}$ J/m² |

Physical checks:

- event and sampled sign-change counts agree
- the required number of reversals
- alternating signs starting with $+\to-$
- turn slopes of at least 0.1 W/(m² s)
- $|J|\ge0.01$ W/m² outside ±0.025 s of the turns (CL: after 0.01 s)
- front within $[0.05,0.95]$ m
- both fluxes at least 0.25 W/m²
- $g_1>0$ and $g_2<0$
- heat-equation residual at most $10^{-5}$ K/s
- phase-sign violation at most $10^{-10}$ K
- saturation residual at most $10^{-12}$ K
- Stefan residual at most $10^{-6}$ W/m² (CL: after 0.01 s)
- global and phase energy residuals at most $10^{-10}$ J/m²

Benchmarks: the M15 Neumann and receding-wave recoveries with M15 limits.

Static identity C1 (derivation §4) is executed in Stage A.

Later stages re-solve each reference and require its turns to reproduce Stage A within $10^{-12}$ s and $10^{-12}$ m.

## Stage C: initial-flux diagnostics

Cases:

- CQ and CL on $N\in\{32,33,35,64,66,70,128\}$, prescribed and coupled
- CQ with centroid point-value initialization, prescribed only

Each case records the C2 and C3 quantities of derivation §4. The comparison criteria below apply to the CQ and CL exact-average runs. Their failure is recorded as a diagnostic finding, not a stop, but it fails the initial-flux criterion for the decision.

## Mandatory gate before Stage D

All of the following must hold:

- Stage A passes for every configuration, with the benchmarks and C1.
- Every exact-average Stage C run reproduces the predicted $t=0$ error $k_ju_j''V_j/3$ within $10^{-9}$ W/m².
- No reference defect has been found.

## Stages D (prescribed) and E (coupled)

**Grids.**

- B0L: $N\in\{32,33,35,64,66,70,128\}$, with $\{132,140\}$ as priority 5 (stage F).
- KC4, AD, SL, SH: $N\in\{32,33,64\}$.

**Time step and data flow.** $n=\lceil H\max\alpha N^2/0.075\rceil$ (horizon $H$) and $\Delta t=H/n$. The walls are evaluated at the step start. Fluxes at step $i$ are compared with the reference at $t_i$. The coupled runs receive only:

- the initial inventories
- $s_0$ and its logistic cell averages
- the wall schedule
- the mobility $|v_0|$

The comparator row receives a zero rate, and the reference is used only for post-step diagnostics.

**Criteria** (every case, maxima over the whole run). Let $\epsilon=\max_t|s-s_0|$ from the reference.

| Criterion | Requirement |
|---|---|
| Individual flux | peak relative error ≤ 10% |
| Net flux | peak absolute error ≤ 0.25 W/m², and ≤ 0.15 W/m² within ±0.025 s of each reference turn |
| Accumulated heat | liquid, solid and net interface-heat discrepancy ≤ 0.03 J/m² at every step |
| Reversals | genuine numerical sign changes exactly equal the reference sequence (count and order), no extras; net sign agreement outside the windows; every $|t^h-t|\le0.025$ s |
| Face traversal | at least one strict traversal each way, required only when the reference trajectory strictly traverses a face each way on that grid |
| Topology | largest flux-error jump at a topology switch ≤ 0.15 W/m² |
| Energy | maximum global, phase and local residuals ≤ $10^{-9}$ J/m² |
| Latent | D ≤ $10^{-11}$ J/m²; E ≤ $0.05H\epsilon$ |
| Profiles | L1 ≤ 3% of the reference magnitude per phase at every reference turn and at the end |
| Terminal sensible | ≤ 2% |
| Bounds | $T_1\ge-10^{-9}$, $T_2\le10^{-9}$, both within the wall and initial envelope ±$10^{-9}$ K |

Stage E additionally requires:

- phase in $[-10^{-8},1+10^{-8}]$
- a single $\phi=1/2$ crossing at every step
- phase-mass closure ≤ $10^{-11}$ m
- phase-mass motion signs alternating, with one more entry than the reference reversals, starting $+$, and motions at or below $10^{-14}$ m unresolved
- maximum phase-mass error ≤ $0.05\epsilon$
- maximum half-height error ≤ $\Delta x/2+0.05\epsilon$
- for B0L only, no superlinear growth flag (derivation §5)

The logit front is diagnostic only. There is no hysteresis, clipping or correction, and the uncertainty $U$ is not subtracted.

**Gating.** E for a configuration runs only if every D case of that configuration passed. Within a stage, a failing case stops the remaining cases of its configuration only. Stage E requires the principal B0L D cases to pass, and F requires the principal E cases to pass.

## Priorities and budget

The ceiling is 900 CPU s in total, including the baseline suite (75.98 s), every exploratory, failed and smoke run, pilots, all stages and the final suite.

Priority order:

1. Stage A.
2. Stage C.
3. B0L principal D, then E.
4. Secondary D, then E.
5. B0L $N=132,140$ (D, then E).

Execution order is A, C, D (B0L, then secondary), E (B0L, then secondary), F.

**Pilots.** Each stage runs a 400-step pilot per mode on its most expensive case. A case is skipped as *unexecuted (budget)* when 1.5× its pilot-projected cost exceeds the stage cap remaining.

**Stage caps:**

- cap(C) = remaining − 95 s (the final-suite reserve, 1.25× the baseline) − 1.5× the projected cost of principal D and E
- cap(D) = remaining − 95 − 1.5× projected principal E
- cap(E) = remaining − 95
- cap(F) = remaining − 95

Criteria are never relaxed to fit the budget.

## Reported, not gated

- refinement orders from least-squares fits over actual $\Delta x$, for each of:
  - initial flux
  - post-$t_e$ flux
  - accumulated heat
  - phase-mass front error
  - reversal time
- alignment spreads
- per-cycle and per-half-cycle tables and the growth classification (bounded, approximately linear or superlinear)
- grouping-switch logs and the ratio of measured to predicted jumps
- the transient classification of derivation §4
- CQP point-initialization effects

No general convergence order is claimed.

## Decision

- **GO:** Stage A passes, the gate passes, every B0L principal D and E case passes, all four secondary configurations pass D and E, and the initial-flux criteria pass: C1, $t=0$ attribution, and the Stage C exact-average comparisons.
- **CONDITIONAL GO:** B0L principal D and E pass, but a secondary configuration, the initial-flux criteria or priority-5 refinement is incomplete for budget or another non-failure reason.
- **NO-GO:** an invalid reference, any mandatory D or E failure, a wrong, missing or extra reversal, a superlinear-growth flag, or a conservation or stability defect.

Unexecuted cases are never counted as passed. A small global energy residual alone is never sufficient.

Diagnostic floors are $10^{-14}$ m, s and K, and $10^{-13}$ W/m² and J/m².
