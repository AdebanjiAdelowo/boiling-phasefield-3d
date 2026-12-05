# KD-2 fix: design note (no code; nothing implemented)

**Purpose.** This note compares ways to give this code's projection a source that is correct when liquid is displaced (KD-2), without breaking what is verified. It changes nothing.

Notation:

- $r=\rho_v/\rho_l$, $L=\rho_vh_{lv}$, $\mathbf w=\rho\mathbf u$.
- The phase update is Roccon Eq. 14: $\phi^{n+1}=\phi^n+\Delta t\,A^n$, where $A$ holds advection, Allen–Cahn diffusion and sharpening, and the source $\dot m'''/\rho_v$.
- The projection follows Eqs. 16–20.

## Constraint common to every option: net expansion needs an open boundary

- With unequal phase densities, net evaporation requires a net volume flux for incompressible phases. In option (i), the integral of the momentum-divergence target is the negative rate of change of the domain mass.
- `solve_poisson_2d` and `solve_poisson_3d` drop the zero mode. So on a fully periodic box, **any** correct source is silently replaced by $S-\overline S$, a uniform sink across the whole box.
- So no option below should be enabled on a periodic box for net-expanding cases. Each needs the open-outlet (non-periodic) projection of M20 Stage 2, or an explicitly modelled sink that is declared and gated.

## Options

| | (i) Discrete continuity: $\nabla\cdot\mathbf w^{n+1}=-(\rho^{n+1}-\rho^n)/\Delta t$ | (ii) Volume form: $\nabla\cdot\mathbf u^{n+1}=\dot m'''(1/\rho_v-1/\rho_l)$ | (iii) Eq. 3 completed: $\nabla\cdot\mathbf w=\rho^{n+1}\dot m'''(1/\rho_v-1/\rho_l)+\mathbf u^n\cdot\nabla\rho^{n+1}$ |
|---|---|---|---|
| **Basis** | Continuity $\partial_t\rho+\nabla\cdot(\rho\mathbf u)=0$, discretised exactly with the $\rho^{n+1}$ that Eq. 14 already provides | The incompressible-phase constraint derived in KD-2 | The identity $\nabla\cdot(\rho\mathbf u)=\rho\nabla\cdot\mathbf u+\mathbf u\cdot\nabla\rho$, with the second term lagged |
| **FFT / constant-coefficient Poisson** | **Kept.** Only the right-hand side of Eq. 18 changes. | **Lost** if done consistently. A variable-density velocity projection needs $\nabla\cdot(\rho^{-1}\nabla p)$. It can be recovered by a pressure-splitting scheme (constant $\rho_0$ plus an explicit correction with extrapolated pressure, using a constant reference density). That adds an extrapolation error and a time-step restriction. | **Kept.** |
| **Integrated jump, planar** | Equals $(\rho_l-\rho_v)$ times the rate of change of the vapour inventory in the domain. In the planar sharp-interface limit that rate is $\dot s$, yielding the signed jump $[\rho u]=(\rho_l-\rho_v)\dot s$ in both configurations.  | Exact volume jump for both configurations | Recovers the sharp-interface jump for both configurations if the discrete product terms converge. Lagged velocity introduces first-order temporal error. |
| **Discrete mass conservation** | **Exact to round-off**, when the projection uses compatible face divergence and gradient operators and converges to round-off. Summing the cell equations gives the inventory change plus the time-integrated boundary mass flux | The projected velocity enforces discrete volume balance. Mixture mass also depends on the discrete transport of $\phi$ and requires a separate compatible mass ledger. | Not exact (lagged term) |
| **Side effects** | The source includes **all** of $A$, so Allen–Cahn sharpening and diffusion of an unequal-density profile also drive $\nabla\cdot\mathbf w$. That can give spurious velocity at a static interface with no phase change. Its size must be measured. | A new solver path and a new momentum-consistency question | An extra term with a lagged velocity; spurious feedback near the interface is possible |
| **Periodic case** | Net source removed by the zero mode, as above. Valid only with no net expansion, e.g. $r=1$, where it reduces to $(\rho_l-\rho_v)=0$, so no change. | Same | Same |
| **Open-outlet case** | Works with a Neumann-wall / Dirichlet-outlet transform solver (Stage 2 design) | Needs the split or iterative variable-coefficient solver plus an outlet | Works with the Stage 2 solver |
| **Prescribed-growth 2-D bubble** (`test_bubble_convergence.py`, bitwise golden values) | Unchanged if opt-in. If made default, the golden metrics may change and require re-verification. The corresponding net-expansion case needs an open boundary. | Same | Same |
| **3-D tests** | Poisson manufactured solution, smooth projection convergence and phase-mass identity: unaffected. Sharp-bubble parity and 2-D/3-D consistency: unaffected if opt-in; they would need their own version for the new source. | Poisson tests unaffected, but the projection tests would need a variable-coefficient counterpart | As (i) |
| **Matched density** | Source identically 0, the same as today, so the divergence target is the same at matched density | Source 0 | Source 0 |

## How each would be verified (gates to be preregistered at the time)

- **Common to all.**
  - The M20 Stage 2 open-outlet planar case at $r\in\{1,0.1,10^{-3}\}$ (vapour at rest, liquid displaced): $u_l$ against $(1-r)\dot s$ in the cumulative outflow and pointwise.
  - The mirror configuration (liquid at rest, vapour displaced through the outlet).
  - Wall velocity exactly 0, outlet balance, and the T- and D-series gates.
  - All existing tests bitwise unchanged with the option off.
- **(i):**
  - discrete mass conservation, $\sum\rho\,\Delta V$ plus outlet mass outflow, to round-off;
  - a static flat interface at $r=10^{-3}$ with no phase change and no flow, measuring the velocity induced by Allen–Cahn relaxation, to be bounded, with its grid trend reported;
  - a manufactured $\phi(x,t)$ with a known $\partial_t\rho$.
- **(ii):** the divergence constraint to round-off; the convergence and stability of the split solver at $r=10^{-3}$; and a momentum-consistency check (Galilean invariance of a translating flat interface).
- **(iii):** convergence in $\Delta t$ of the lagged term, plus the (i) checks without the round-off mass identity.

## Recommendation: (i), as an opt-in on the open-outlet projection

1. It keeps Roccon's momentum-variable, constant-coefficient structure and the FFT or transform solver. Only the right-hand side changes.
2. It is configuration-independent by construction: it is discrete continuity, so it cannot regress to the $\rho_l/\rho_v$ error in either displacement direction.
3. It gives exact discrete mass conservation, which matches the round-off conservation standard of the verified planar work.

**Its known risk** is the Allen–Cahn-driven spurious divergence at unequal density. That must be measured first, on a static interface, under a preregistered bound, before any phase-change case is run.

**Scope rule.** No option is enabled on a periodic box for net-expanding cases. The defaults, the existing projection and all golden values stay unchanged until a separate decision.

## Addendum after review: two conditions on verifying option (i)

The recommendation above is unchanged. These conditions tighten how (i) would be verified.

1. **The static-interface gate measures peak induced velocity and its grid trend.**
   - At a static flat interface with no phase change, Allen–Cahn relaxation keeps $\int\phi\,dV$ constant, so the source $-(\rho^{n+1}-\rho^n)/\Delta t$ integrates to zero.
   - Locally it is a dipole across the interface, which induces a velocity with zero net flux.
   - So a net-flux or outlet-balance measure cannot detect it. The gate must bound the **peak** induced $|\mathbf u|$ (and $|\mathbf w|$), at $r=10^{-3}$, on at least three grids, and report its grid trend, to be preregistered with the gate.
2. **Option (i) is verified only after the KD-3 fix.**
   - With unequal densities, $\partial_t\rho=(\rho_v-\rho_l)\,\partial_t\phi$ wherever $\phi$ changes, so the source sees **every** change in $\phi$.
   - Far-field growth of $\phi$ under the current regularisation ([KD-3](KNOWN_DEFECTS.md)) would therefore drive a spurious bulk divergence of order $(\rho_l-\rho_v)\,\partial\phi/\partial t$ away from the interface. That divergence has nothing to do with phase change.
   - Any (i) gate run before the KD-3 fix (planned as M21) would mix the two effects. The (i) gates therefore run only through the KD-3-fixed phase operator, once M21 has passed.

**Superseded (2026-12-06).** Condition 2 above cannot be met, because M21 ended NO-GO. [M20 Amendment C](MILESTONE_20_PROTOCOL.md) replaces it with a paired `legacy`/`bounded` counterfactual and a direct far-field source bound. Condition 1 is kept as gate C3.
