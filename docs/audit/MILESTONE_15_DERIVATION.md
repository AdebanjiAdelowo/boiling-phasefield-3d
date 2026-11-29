# M15 forward free-boundary reference

## Physical problem

The domain is planar, $0\le x\le L$ with $L=1$ m, and both phases have unit matched density. Liquid (phase 1, higher enthalpy) occupies $0<x<s(t)$ and solid (phase 2) occupies $s(t)<x<L$. The material set is that of M14: $C=(2,3)$ J/(m³ K), $k=(1,2)$ W/(m K), $\alpha_j=k_j/C_j=(1/2,2/3)$ m²/s, and volumetric latent heat $H=4$ J/m³. Temperatures are measured relative to saturation. Fluxes $q=-kT_x$ point along $+x$.

$$
C_jT_{j,t}=k_jT_{j,xx},\qquad T_1(0,t)=g_1(t),\quad T_2(L,t)=g_2(t),\qquad T_1(s,t)=T_2(s,t)=0,
$$
$$
H\,s'(t)=q_1-q_2,\qquad q_1=-k_1T_{1,x}(s^-,t),\quad q_2=-k_2T_{2,x}(s^+,t).
$$

Matched density means there is no bulk flow. Integrating total enthalpy, with the latent term $H\,\chi_{\text{liquid}}$, over $[0,L]$ gives the global balance
$$
\frac{d}{dt}\Big(\textstyle\int_0^s C_1T_1\,dx+\int_s^L C_2T_2\,dx+Hs\Big)=q(0,t)-q(L,t).
$$
The interface terms from the moving limits vanish because $T=0$ there. The phase balances are $\dot E_1=q(0)-q_1$ and $\dot E_2=q_2-q(L)$.

## Physical data

The data are fixed before solving and are never adjusted from production output.

**Initial profiles.** With $y=x-s_0$ and $s_0=0.5$ m, each phase starts as a quadratic:
$$
T_j(x,0)=a_jy+b_jy^2,\qquad a_j=-q_j^0/k_j,\qquad b_j=-\frac{v_0a_j}{2\alpha_j},\qquad v_0=\frac{q_1^0-q_2^0}{H}.
$$
The initial interface fluxes are $q^0=(3,2)$ W/m², so $v_0=0.25$ m/s. The choice of $b_j$ enforces the first compatibility condition at the interface. Differentiating $T_j(s(t),t)=0$ gives $T_t+s'T_x=0$, and therefore $\alpha_jT_{xx}+v_0T_x=0$ at $t=0$. This removes the leading corner singularity at the interface. The profiles have the physical phase signs, $T_1\ge0$ and $T_2\le0$.

**Wall schedules.**
$$
g_1(t)=g_1^0+\dot g_1^0\frac{\sin\omega t}{\omega}-A(1-\cos\omega t),\qquad g_2(t)=g_2^0+\dot g_2^0\frac{\sin\omega t}{\omega},
$$
- $g_j^0=T_j(\text{wall},0)$, giving $g_1^0=1.6875$ K and $g_2^0=-0.453125$ K.
- $\dot g_j^0=2\alpha_jb_j$, so each wall satisfies $g'=\alpha T_{xx}$ at $t=0$. This is first-order wall compatibility.
- $A=0.6$ K and $\omega=2\pi$ rad/s (period 1 s).

The liquid wall is cooled and then reheated. The wall temperatures stay strictly signed, with $g_1\in[0.476,1.699]$ K and $g_2\in[-0.493,-0.413]$ K. Second and higher compatibility conditions are not imposed. Their mismatch only produces weak, smoothed singularities at $t=0$. Refinement in space and time measures any effect on accuracy.

None of these inputs mentions an interface position, velocity, reversal time or flux history beyond $t=0$. The turns are outputs.

## Front-fixing transformation

Each phase is mapped onto a fixed unit interval:
$$
\xi=x/s\in[0,1]\ \text{(liquid)},\qquad \eta=(x-s)/(L-s)\in[0,1]\ \text{(solid)}.
$$
At fixed $\xi$, $\partial_tx=\xi s'$. At fixed $\eta$, $\partial_tx=(1-\eta)s'$. Applying the chain rule $\partial_t|_\xi=\partial_t|_x+(\partial_tx)\partial_x$ to the heat equation gives the transformed equations, including the coordinate-motion terms:
$$
T_{1,t}\big|_\xi=\frac{\alpha_1}{s^2}T_{1,\xi\xi}+\frac{\xi s'}{s}T_{1,\xi},\qquad
T_{2,t}\big|_\eta=\frac{\alpha_2}{(L-s)^2}T_{2,\eta\eta}+\frac{(1-\eta)s'}{L-s}T_{2,\eta},
$$
$$
s'=\frac1H\Big(-\frac{k_1}{s}T_{1,\xi}(1,t)+\frac{k_2}{L-s}T_{2,\eta}(0,t)\Big),
$$
with $T_1(0,t)=g_1$, $T_1(1,t)=0$, $T_2(0,t)=0$ and $T_2(1,t)=g_2$. The system is closed and autonomous apart from the walls. The interface position is a state variable governed only by the Stefan condition.

## Discretisation

The reference is independent of the production code. It imports nothing from `src/`.

- **Space.** Chebyshev Gauss–Lobatto collocation with $N$ nodes per phase, using the standard differentiation matrix on $[0,1]$. The Dirichlet values occupy the end nodes, and the $2(N-1)$ interior temperatures and $s$ are the unknowns. The fluxes are the end rows of the differentiation matrix scaled by $1/s$ or $1/(L-s)$.
- **Time.** SciPy's implicit Radau IIA (order 5) with adaptive steps, relative tolerance `rtol` and its built-in simplified Newton iteration. Newton convergence is tied to `rtol`, so the temporal ladder over `rtol` also tests the nonlinear-solver tolerance. The continuous extension gives dense output.
- **Heat accumulators.** Four extra ODE states integrate $q(0)$, $q(L)$, $q_1$ and $q_2$ in time, giving wall and interface heats to the same accuracy as the state.
- **Reversals.** Root events on $q_1-q_2$, polished with Brent's method on the dense output. Each root is classified as a genuine sign change by the jump signs at $\pm10^{-6}$ s, and its slope is recorded so that tangencies are excluded.
- **Sensible energy and cell inventories.** Clenshaw–Curtis quadrature of the collocation polynomial. For each finite-volume cell, the Chebyshev interpolant of each phase is integrated exactly over the cell's intersection with that phase. Inventories therefore carry spectral accuracy and need no remapping.

The transformed equations are in non-conservative form. The global energy residual is therefore an independent check, not an identity of the discretisation.

## Independent verification

1. **Advancing benchmark.** The analytical M11 Neumann similarity solution (M11 properties, $L=2$, start at 0.5 m, exact traces) is recovered over 0.375 s.
2. **Solidification benchmark.** The analytical M12 receding travelling wave ($k=(1,3)$, negative speed) is recovered with the correct sign.
3. **Spatial ladder.** $N=16,24,32$ against $N=40$ at fixed `rtol`.
4. **Temporal and nonlinear ladder.** `rtol` $=10^{-10},10^{-11}$ against $10^{-12}$ at $N=40$.
5. **Uncertainty.** The uncertainty $U$ of each quantity is the larger of the $N=32$ and `rtol` $=10^{-11}$ differences from the reference configuration. The quantities are front position, individual fluxes, jump, heats, turn times, turn positions and cell inventories. These are differences from the next-coarser rung, so they conservatively over-estimate the error of the finest rung.
6. **Physical checks on the reference.**
   - heat-equation residual in physical coordinates, using time differences at fixed $x$ and exact second derivatives of the interpolant
   - saturation at the front
   - $H\dot s-(q_1-q_2)$, with $\dot s$ differenced from the dense output
   - global and phase energy residuals
   - phase signs and wall signs
   - the front staying interior
   - individual fluxes positive
   - exactly two sampled sign changes of the jump, with non-tangent slopes and the jump bounded away from zero outside the turn windows

## Reference-only parameter selection

Before any production comparison, the reference alone screened $A\in\{0.5,0.6,0.7\}$ K and periods of $\{0.8,1.0,1.2\}$ s at $N=20$, `rtol` $=10^{-9}$, to 1.6 s. Every candidate reversed at least twice before 1.6 s. The choice $A=0.6$ K and period 1 s was made for three reasons:

- the liquid wall keeps a positive margin, staying at or above 0.476 K
- both fluxes stay at or above 1.05 W/m²
- the first two sign changes, near 0.375 and 0.834 s, are well separated from each other and from the 1.1 s horizon, while the third falls outside it

The 1.1 s horizon was set to bracket exactly these two reversals at limited cost.

Production alignments vary only the cell count at fixed physics. This uses the rule $N\in\{N_\ell,\ N_\ell(1+1/32),\ N_\ell(1+3/32)\}$ with $N_\ell=32,64,128$. The rule is fixed in advance and was not tuned to turn positions. The turns' resulting normalised face distances are reported, not chosen. The screening cost is in the M15 ledger.

## Production comparison data flow

- **Prescribed motion (Stage B).** The production operator advances its sensible inventories with the front set to the reference $s(t)$, sampled from dense output at each production time level. Each step's $H\Delta s-\Delta t\,(q_1-q_2)$ is accounted for as a motion impulse, as in M14.
- **Coupled (Stage C).** The production run receives only the following:
  - the initial cell inventories, integrated exactly from the quadratic profiles
  - the initial front $s_0$ and logistic phase averages at that front
  - the wall schedule $g_j(t)$ at the start of each step, the same convention as M14
  - a fixed mobility equal to the initial physical speed $v_0=0.25$ m/s, obtained from the initial data

  The phase field moves by the existing normalized logistic injection of the computed jump. The M14 comparator row receives a zero rate. Reference quantities are used only after each step, for error diagnostics.
