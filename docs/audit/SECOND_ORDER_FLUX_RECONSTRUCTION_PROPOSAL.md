# Proposal: second-order interface-flux reconstruction (design only)

**Status: proposal.** Nothing here is implemented or tested. `src/` and the production defaults are unchanged. Adoption would require a separately approved milestone with the verification plan in §8.

## 1. Existing reconstruction

Each phase of the production operator (`src/cutcell_stefan.py`) uses three ingredients:

- **Interface control volume.** It is $[j\Delta x,\delta]$ with $j=\lfloor\delta/\Delta x-\tfrac12\rfloor$, so its width satisfies $V\in[\tfrac12\Delta x,\tfrac32\Delta x)$. Here $\delta$ is the distance from the wall to the front.
- **Interface flux.** With mean superheat $\bar u_G$ over the control volume, it is a Dirichlet conductance to the saturated front:
$$
q_G=\frac{2k\,\bar u_G}{V}.
$$
- **Redistribution.** When the front moves, the control-volume energy is shared over its new cells with the mean-preserving *linear* profile that vanishes at the front.

Writing $u(r)$ for the superheat magnitude at distance $r$ from the front, M16 derived and verified the error for exact averages:
$$
q_G-q=\tfrac13ku''(0)V+\tfrac1{12}ku'''(0)V^2+O(V^3).
$$
The error is first order whenever $u''(0)\neq0$, which the front condition forces whenever the interface moves: $u''(0)=\pm s'q/(k\alpha)$. The linear redistribution re-imposes the same error at every regrouping.

## 2. Proposed reconstruction

Fit the one-sided quadratic $u=ar+br^2$, which satisfies $u(0)=0$ exactly, to two averages:

- the control-volume mean $\bar u_G$ over $[0,V]$
- the mean $\bar u_U$ of the adjacent upstream full cell over $[V,V+h]$, where $h=\Delta x$

Matching both averages gives
$$
\tfrac V2a+\tfrac{V^2}3b=\bar u_G,\qquad \Big(V+\tfrac h2\Big)a+\Big(V^2+Vh+\tfrac{h^2}3\Big)b=\bar u_U .
$$
The determinant is $V(V+h)^2/6>0$ for all $V>0$. Solving for the gradient:
$$
q_G^{(2)}=k\,a=k\left[w_G\,\bar u_G-w_U\,\bar u_U\right],\qquad
w_G=\frac{6\,(V^2+Vh+h^2/3)}{V\,(V+h)^2},\qquad
w_U=\frac{2V}{(V+h)^2}.
$$

**Checks.**

- *Linear profiles* ($\bar u_G=aV/2$, $\bar u_U=a(V+h/2)$): $q_G^{(2)}=ka$ exactly.
- *Quadratic profiles*: exact by construction.
- *Comparison with the existing weight.* At $V=h/2$: $w_G=52/(9h)\approx5.78/h$ and $w_U=4/(9h)\approx0.44/h$, against the existing $2/V=4/h$. At $V=3h/2$: $w_G=49/(18.75h)\approx2.61/h$ and $w_U=0.48/h$, against $1.33/h$.

## 3. Expected truncation error

The cubic term is no longer reproduced, so
$$
q_G^{(2)}-q=c_3\,k\,u'''(0)\,h^2+O(h^3),
$$
with $c_3$ depending on $V/h$. It must be derived exactly in the follow-up milestone. The error is second order for profiles smooth over the two-cell stencil. At $t=0$ in the M16 problems the initial profiles are quadratic, so $q_G^{(2)}$ would be exact there for exact averages. The predicted initial net error for B0L, $0.75\Delta x$ W/m², would vanish to round-off. That gives a sharp, falsifiable test.

## 4. Required temperature information and irregular cut cells

- **Data.** The reconstruction needs the control-volume mean and one upstream full-cell mean in the same phase. Both already exist in the state, so no new unknowns are needed.
- **Cut widths.** The upstream cell is always a full cell by the grouping rule, and $V$ already covers the whole $[\tfrac12,\tfrac32)\Delta x$ range. The formula above is valid for every $V$ in that range without case distinctions.
- **Near-wall fallback.** When $j=1$, the upstream cell is the wall cell, whose face flux uses the Dirichlet wall value. Two options must be compared:
  - fall back to $q_G$
  - fit through the wall value instead

  This case does not occur in the tested problems, where the front stays far from the walls.
- **Two-sided operator.** Each phase is reconstructed separately in its own reflected coordinates, exactly as now.

## 5. Stability consequences

- **Explicit-Euler bound.** The interface control-volume update coefficient on $\bar u_G$ becomes $1-\frac{\Delta t\,k}{CV}\big(\tfrac1d+w_G\big)$, where $d=(\Delta x+V)/2$, instead of $1-\frac{\Delta t\,k}{CV}\big(\tfrac1d+\tfrac2V\big)$. At $V=h/2$, $w_G\approx5.78/h$ exceeds $2/V=4/h$. The existing limit $0.09375\,\Delta x^2/\alpha$ must therefore be re-derived. At $V=h/2$, the diagonal sum $1/d+w_G$ grows from $5.33/h$ to $7.11/h$, so the limit shrinks by about 25 %.
- **Sign structure.** The coefficient on the upstream mean in the control-volume update becomes $\frac{\Delta t\,k}{CV}\big(\tfrac1d+w_U\big)>0$, so non-negativity of the control-volume update is preserved under the new limit. However, the interface flux itself acquires a **negative** dependence on $\bar u_U$. $q_G^{(2)}$ can become negative, meaning heat flows *from* the saturated front into the phase, when $\bar u_U>(w_G/w_U)\bar u_G$: exactly 13× at $V=h/2$, and about 5.4× at $V=3h/2$. That is a strongly convex profile. A negative interface flux at a positive-superheat state violates the discrete maximum principle at the front.
- **Required analysis.** A justified bound on $q_G^{(2)}$, derived rather than tuned, must accompany any implementation. For example, show the condition cannot occur under the step limit for data within the physical envelope, or revert to $q_G$ only where it would. An empirical limiter is not acceptable under the campaign rules.
- **Coupling.** The interface speed $s'=(q_1-q_2)/H$ changes through the new fluxes. The phase-field mobility, explicit source bound and regrouping frequency are unaffected in form.

## 6. Conservation consequences

- **Energy identity unchanged.** The same $q_G^{(2)}$ value is used as the interface outflux and as the latent and phase source, so the per-step identity
$$
\Delta(\text{sensible})+H\Delta s=\Delta t\,(q_{\text{wall},1}-q_{\text{wall},2})
$$
continues to hold exactly. Conservation does not depend on the reconstruction formula.
- **Redistribution.** Replacing the linear profile with the fitted quadratic (mean-preserving, zero at the front) would remove the re-initialization error at regroupings. Quadratic shares can be negative in thin cells. Positivity of shares must be proven for the admissible $(a,b)$, or the linear redistribution must be kept, with the expected recurrence of the first-order spike.

## 7. Alternatives to evaluate

- **Flux-continuity fit.** Use the computed upstream face flux $F_{\text{in}}$ as the second datum instead of $\bar u_U$. This is local, but it couples to the time level of $F_{\text{in}}$.
- **Wider stencil.** A three-cell fit gives third order, with a larger stencil and greater sensitivity to near-wall cases.

## 8. Required verification before any adoption

1. **Manufactured.**
   - Extend the M16 C1 static harness: exactness for linear and quadratic profiles, and residual against the derived $c_3ku'''h^2$ for cubics over 32 offsets × 3 grids.
   - Keep the stationary linear steady state.
   - Check positivity and energy identity on random data under the new step limit.
2. **Analytical.** The M10 travelling waves and linear cases, M11 Neumann, and M12 advancing and receding, prescribed and coupled. Peak flux errors should now refine at about second order.
3. **Inverse and forward physical references.**
   - M13 and M14.
   - M15 B0 and M16 B0L, KC4, AD, SL, SH, CQ and CL, against the existing qualified references with unchanged tolerances.
   - The t = 0 error for CQ and B0L should vanish to round-off. Regrouping spikes should be reduced, by an amount the derivation must predict.
4. **Historical regression protection.**
   - The new reconstruction is an opt-in option only, and the default stays unchanged.
   - All 126 tests and the 3 strict expected failures must remain.
   - The M4/M6 bitwise replays, M10 to M16 golden values and prescribed-growth golden values must reproduce exactly with the default.
5. **Budget and stop rules.** Preregistered as in M15 and M16.
