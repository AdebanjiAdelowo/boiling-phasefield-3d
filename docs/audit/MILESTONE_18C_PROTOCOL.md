# M18c protocol

Frozen at `f1e91f9` (plus the stage code) **before any M18c stage is run**. It follows the [M18c proposal](MILESTONE_18C_RADIAL_PHASEFIELD_PROPOSAL.md), with the review conditions of the M18b approval. `src/` is unchanged throughout, and the phase field lives in `scripts/heatflux_audit/radial_phasefield.py`.

**Development before the freeze** (ledgered): a smoke run on non-protocol settings ($N=16$, short horizons), with its outputs discarded. That run showed my original offset gate (quadrature against closed form ≤ $10^{-6}$ relative) was mis-specified. It was replaced, before any stage ran, by the derived axis-truncation bound below.

## Conventions

- **Profile.** $\phi=\tfrac12\big[1+\tanh\big(d/2\varepsilon\big)\big]$ with $d=c-r$, i.e. $\phi=1/(1+e^{(r-c)/\varepsilon})$, and $\phi=1$ in the inner phase. $\varepsilon=1.5\,\Delta r$.
- **Mobility.** $\gamma=|v_0|=0.25$ m/s, from the initial data.
- **Update.** $A_i\dot\phi_i=r_{i+1}J_{i+1}-r_iJ_i+A_iS_i$, with $J=\gamma(\varepsilon\phi_r-\phi(1-\phi)\,\mathrm{sgn}\,\phi_r)$ and $J=0$ at the walls. Explicit Euler with the thermal step $\Delta t=H/\lceil H\alpha_{\max}/(0.075\Delta r^2)\rceil$.
- **Mass front.** $s_V=\sqrt{R_{\text{in}}^2+2\sum\phi_iA_i}$. The half-height and two-point logit fronts are diagnostic only.
- **Area source.** $S=\dot{\mathcal M}\,w/\sum wA$ with $w=\phi(1-\phi)$, where $\dot{\mathcal M}=(F_0-F_1)/H$ is the per-radian rate $s\dot s$.
- **Planar comparison source.** $S=(\dot{\mathcal M}/s)\,w/(\Delta r\sum w)$.

## Offset law (stage S)

**Untruncated identity.** For an untruncated logistic, the odd part of $\phi-\mathbb 1_{r<c}$ contributes $\int y\,g\,dy=\pi^2\varepsilon^2/6$, so
$$
s_V^2=c^2+\tfrac{\pi^2}3\varepsilon^2,\qquad s_V-c=\tfrac{\pi^2}6\kappa\varepsilon^2\big[1-\tfrac{\pi^2}{12}(\kappa\varepsilon)^2+O((\kappa\varepsilon)^4)\big],\quad \kappa=1/c .
$$

**Truncation at the axis.** Truncating at $r=0$ removes $\varepsilon^2e^{-c/\varepsilon}$ of mass. This changes the offset by $(6/\pi^2)e^{-1/\kappa\varepsilon}$ relative to the leading term.

**Gate.** Over $\kappa\varepsilon\in\{0.005,0.01,0.02,0.05,0.1\}$, using independent composite Gauss–Legendre quadrature on $[\max(c-40\varepsilon,0),\,c+40\varepsilon]$:
- the relative residual from the leading term must have a log-log slope of $2\pm0.1$ against $\kappa\varepsilon$
- its ratio to $-(\pi^2/12)(\kappa\varepsilon)^2$ must be within [0.9, 1.1]
- quadrature against the closed form must be ≤ $1.1\cdot(6/\pi^2)e^{-1/\kappa\varepsilon}+10^{-9}$

The finite-annulus offsets for W1 and W2 on every production grid are reported, including the inner tail.

## Normalisation (stage S, mandatory)

On W1 at $N=32$:

- **Phase-only, 2000 steps at a constant rate.** The area rule must close the phase mass within the round-off bound $4\,n\,u\,\mathcal M$, with $n=$ steps × cells and $u=2^{-53}$. The planar rule must exceed 1000× that bound, which demonstrates failure.
- **Coupled, 2000 steps.** The energy residual, without any impulse term because the coupled impulse must vanish, must be within $4\,(4\,\text{steps}\times\text{cells})\,u\,X$ for the area rule, where $X$ is the energy scale plus the accumulated wall heat. The planar rule must exceed 1000× that bound.

## Drift (stage D)

- **Runs.** No source; W1 ($s=0.6$) and W2 ($s=0.3$) geometries; $N\in\{32,64,128\}$; $\varepsilon/\Delta r\in\{1.5,3\}$; 1 s, which is 5–40 relaxation times $\varepsilon/\gamma$.
- **Reported.** The drift of the half-height and logit fronts (total and late-time rate) and the final offset against the continuum value, as functions of $\kappa\varepsilon$ and $\kappa h$.
- **Mandatory.** Mass closure ≤ $4nu\mathcal M$; $\phi$ within $[-4nu,\,1+4nu]$; a single $\phi=1/2$ crossing.

The drift magnitude is characterised, not gated. There is no prior tolerance it could be justified against, and no correction may be introduced.

## Phase-only with the reference rate (stage P, mandatory before coupling)

- **Runs.** W1 and W2 on $N\in\{32,45,64,90,128\}$, with $\dot{\mathcal M}$ taken from the qualified M18b references at each step start.
- **Exact gates.**
  - mass closure ≤ $4nu(\mathcal M_0+|\text{injected}|)$
  - $|s_V-s_{\text{left rule}}|$ ≤ 10× that bound
  - single crossing
  - $\phi$ bounds as in stage D
- **Accuracy gate.** The $s_V-s_{\text{ref}}$ error, the left-rule time-quadrature error, must pass the asymptotic-consistency and order tests below, with $p=2$ and $K=2$.

## Coupled (stage C, only if S, D and P pass)

**Step.** Read the jump at the current geometry (predictor discarded), inject $\dot{\mathcal M}=(F_0-F_1)/H$ with the area rule, set $s'=s_V$, and advance the unchanged `RadialTwoSidedStefan`. W1 and W2 run on $N\in\{32,45,64,90,128\}$. The reference enters only the post-step diagnostics.

**Exact checks** (every case):

| Check | Requirement |
|---|---|
| Reversals | genuine reversal sequence equal to the reference, with no zero contacts |
| Signs | net sign agreement outside ±0.025 s |
| Motion | phase-mass motion signs $[+,-,+]$ |
| Energy | global and phase energy and local residual ≤ the round-off bound |
| Impulse | $|J|$ ≤ the round-off bound |
| Mass | phase mass ≤ the round-off bound |
| Positivity | margin ≥ 0 |
| Phase field | single crossing; $\phi$ bounds |

**Accuracy tolerances, relative to the grid-converged error.** For each metric $e$ and configuration, the finest-grid error $e(h_{\min})$ is the grid-converged reference. Every grid must satisfy
$$
e(h)\le K\,e(h_{\min})\,(h/h_{\min})^p,
$$
and the least-squares order over all five grids must be at least $p-0.3$. The reports give the 95 % CI and $R^2$.

| Metric | Definition | $p$ | $K$ | Justification |
|---|---|---:|---:|---|
| Pointwise flux | max over run and sides of $|F^h_j-F_j|/|F_j|$, **each side scored separately** | 1 | 3 | first order $ku''V/3$; $V/h\in[\tfrac12,\tfrac32)$ varies by a factor 3 with alignment (pre-work: the W2/W1 ratio of 1.42 came from $V/h$) |
| Near-turn net flux | max $|e_0-e_1|$ within ±0.025 s of each turn | 1 | 3 | as pointwise; the leading term is proportional to $|\dot s|$ |
| Accumulated heat | max over time of interface-heat errors (each side and net) | 2 | 2 | second order; pre-work fits deviate from a power law by ≤ 1.3× |
| Reversal timing | max $|t^h-t|$ | 2 | 2 | pre-work orders 1.88–2.01 |
| Profile | L1 at turns, mid-horizon and end | 2 | 2 | pre-work orders 2.00–2.03 |
| Mass front | max $|s_V-s_{\text{ref}}|$ | 2 | 2 | phase mass is exact; the thermal error is second order |

The order margin of 0.3 comes from the pre-work fits, which lay within 0.15–0.25 of theory. No fixed absolute accuracy threshold is used.

The round-off bounds are $4nuX$, the deterministic accumulation bound for $n$ rounded operations on quantities of size $X$. The half-height and logit front errors, the curvature-corrected half-height, the switch logs (time, radius, face distance, velocity, errors before and after, margin, energy) and $\kappa h$ and $\kappa\varepsilon$ are reported, not gated.

## Budget and decision

The ceiling is 750 CPU s. It covers the pre-work (ledgered), stages S, D, P and C with a pilot before C, the new tests and the final suite. The baseline is the archived M18b final suite (139 passed, 3 xfail, 1 warning at `e84447f`) and is not rerun.

- **GO:** S, D, P and C pass.
- **CONDITIONAL GO:** the phase-only stages pass, but coupling is incomplete for budget.
- **NO-GO:** any mandatory failure.

Coupling does not start unless S, D and P pass. Warnings are recorded, never suppressed.
