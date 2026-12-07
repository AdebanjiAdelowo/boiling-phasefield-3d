# M18a protocol

Frozen at base `0708f3c` on `research/heat-flux-closure` before any comparison campaign. This milestone was authorized by a short instruction ("proceed with Recommended next step"), so the scope, budget and criteria below were set here, following M10–M17 practice.

Supporting documents: [derivation](MILESTONE_18A_DERIVATION.md) and the [M18 proposal](MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md).

**Code.**

- `src/radial_stefan.py`: new, opt-in. No existing `src/` file and no default changes.
- `scripts/heatflux_audit/radial_reference.py`
- `scripts/heatflux_audit/m18.py`

**Development before the freeze** (ledgered):

- reference audits
- operator property checks
- an $N=16$ smoke run, not a protocol grid, with its output discarded
- the sliver-share fix recorded in the derivation §2

## Stage A (mandatory gates)

| Gate | Requirement |
|---|---|
| Reference audits (RA, RB, RS) | Relative heat-equation residual ≤ $10^{-5}$; saturation ≤ $10^{-12}$; interface-flow difference check ≤ $10^{-6}$ relative; Stefan jump ≤ $10^{-12}$; phase signs ≤ $10^{-12}$; closed form against quadrature cell integrals ≤ $10^{-12}$; energy balance ≤ $10^{-11}$ |
| Static identity | $\hat F-F=-k(\beta M_2+\gamma M_3)/M_1$, with relative residual ≤ $10^{-9}$, over 2 grids × 2 front radii × 8 offsets × 3 profiles per phase. Pure $\ell$ profiles (steady) exact to ≤ $10^{-12}$ relative |
| Steady state | Stationary front with equal flows: 1000 steps change the inventories by ≤ $10^{-12}$ relative, and the flows equal $F$ to ≤ $10^{-12}$ |
| Saturated invariance | A zero field under random prescribed motion stays exactly zero |
| Random data | Random signed data with random motion over 3000 steps: energy identity ≤ $10^{-13}$ relative, and signs preserved |
| Planar limit | At $R_{\text{in}}=10^4$, interface fluxes match `TwoSidedStefan1D` on the same quadratic profiles within $10^{-4}$ relative |
| Step rule | $\Delta t$ ≤ the computed worst positivity limit over 41 positions along every trajectory, on every grid |
| Reported only | Planar-formula error ratio to $\kappa V/6$ on steady profiles |

## Stage B: prescribed motion (only if Stage A passes)

**Cases.** RA, RB and RS on $N\in\{32,33,35,64,66,70,128,132,140\}$, so $\Delta r=1/N$ m. This gives three resolution levels with three alignments each, and two melting curvatures plus solidification.

**Time step.** $n=\lceil H\alpha_{\max}/(0.075\Delta r^2)\rceil$ for horizon $H$. The walls take the exact traces at the start of each step. Inventories start from exact cell averages. Flows at step $i$ are compared with the exact (constant) interface flows.

**Criteria per case** (all mandatory):

| Criterion | Requirement |
|---|---|
| Individual flow | peak relative error ≤ 5 % each |
| Net flow | peak error relative to $\lvert F_0-F_1\rvert$ ≤ 10 % |
| Accumulated heat | interface heats ≤ 0.5 % of exact, each side; wall heats (against quadrature) ≤ 0.5 % |
| Energy | global (including the impulse), phase and local residuals ≤ $10^{-11}$ J/(m·rad), maximum over the run |
| Profile | L1 at mid-horizon and end ≤ 1 % |
| Terminal sensible change | ≤ 1 % of the L1 inventory |
| Bounds | phase signs held (sampled every 50 steps and at the end); $\max\lvert\theta\rvert$ ≤ the wall and initial envelope + $10^{-12}$ |
| Face crossings | at least one face traversal in the motion direction and none against it |
| Positivity | margin ≥ 0 at every step (enforced by the operator) |
| Grouping switches | largest flow-error jump ≤ 5 % of $\min\lvert F_j\rvert$ |

**Refinement (mandatory).** On the base grids 32 → 64 → 128, the peak individual flow errors and the maximum interface-heat error decrease monotonically for every case.

**Reported only:**

- fitted orders over the actual $\Delta r$
- alignment spreads per level
- the initial error against the leading prediction $-\lambda^2F\,M_2/M_1$
- group-switch counts

## Budget

The ceiling is 500 CPU s in total, including:

- the baseline suite (97.83 s, recorded)
- development and smoke runs
- Stage A
- the Stage B pilot and campaign
- new tests
- the final full suite

Stage B runs a 400-step pilot at $N=140$ on the costliest case and proceeds only if 1.5× the projection fits within its cap. The cap is the remaining budget minus a 130 s reserve for the final suite and tests. Otherwise, stop and request approval. Criteria are not relaxed to fit the budget.

## Decision

- **GO** (for M18b, the forward radial reference and the coupling plan): Stage A passes, all 27 Stage B cases pass, and refinement is monotone.
- **CONDITIONAL GO:** Stage A passes but Stage B is incomplete for budget.
- **NO-GO:** any gate or criterion fails.

Diagnostic floors are $10^{-15}$ relative and $10^{-14}$ J/(m·rad).
