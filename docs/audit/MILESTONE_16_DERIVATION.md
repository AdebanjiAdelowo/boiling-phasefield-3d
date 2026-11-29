# M16 derivation: long-duration reference, parameter matrix and interface-flux truncation

## 1. Reference extension

The M15 forward solver, `forward_reference.py`, is reused unchanged. It uses front-fixed Chebyshev collocation in space and Radau IIA in time, and imports nothing from `src/`. Only the horizon and the physical data change. Each configuration is fixed physical data:

- materials $k_j$, $C_j$ and $H$
- the initial interface fluxes $q^0=(3,2)$ W/m²
- a profile shape: quadratic and interface-compatible, or linear
- the M15 wall-schedule family with $A=0.6$ K and period 1 s

As in M15:
$$
T_j(x,0)=a_jy+b_jy^2,\qquad a_j=-q^0_j/k_j,\qquad b_j=-\frac{v_0a_j}{2\alpha_j}\ \text{(quadratic) or }0\ \text{(linear)},
$$
$$
g_1=g_1^0+2\alpha_1b_1\frac{\sin\omega t}{\omega}-A(1-\cos\omega t),\qquad g_2=g_2^0+2\alpha_2b_2\frac{\sin\omega t}{\omega}.
$$
Here $y=x-s_0$ with $s_0=0.5$ m, $v_0=(q_1^0-q_2^0)/H$, and $g^0_j=T_j(\text{wall},0)$. In the linear case the wall rates vanish, so the walls are compatible, but $\alpha T_{xx}+s'T_x=0$ fails at the interface at $t=0$. The solution then develops a thin layer near the front, and its reference uncertainty is reported separately for $t<0.01$ s.

The reference is requalified over each full horizon using the M15 ladders:

- spatial: $N=16,24,32$ against 40
- temporal: `rtol` $=10^{-10},10^{-11}$ against $10^{-12}$

The ladders are applied at $1000\times$horizon uniform times, at both mid-horizon and terminal inventories of every production grid, and at all turns. Nothing is carried over from the 1.1 s M15 estimate.

## 2. Which material parameters are independent

Let $\theta_j=k_jT_j$. Then
$$
\theta_{j,t}=\alpha_j\theta_{j,xx},\qquad Hs'=-\theta_{1,x}(s^-)+\theta_{2,x}(s^+),\qquad \theta_j(\text{wall},t)=k_jg_j(t),\qquad \theta_j(x,0)=k_jT_j(x,0).
$$
The interface motion therefore depends on the conductivities only through the wall and initial data expressed in $\theta$. In this family, $k_ja_j=-q^0_j$ and $k_jb_j=v_0q^0_j/(2\alpha_j)$, so the initial data in $\theta$ depend only on $(\alpha_j,H,q^0)$. The same holds for the solid wall data and the liquid wall rate. The only remaining conductivity dependence is the liquid forcing amplitude $k_1A$.

**Consequence 1 (screened).** Changing $(k_2,C_2)$ at fixed $\alpha_2$ leaves the interface trajectory exactly unchanged. Changing $k_2$ alone is indistinguishable from changing $C_2$ alone at the same $\alpha_2$. The reference-only screen confirmed this:

- $k=(1,4)$, $C=(2,6)$ reproduced the B0 turns. A later test measured the trajectories as equal within $3\times10^{-12}$ m at `rtol` $=10^{-10}$, the level expected from the differing adaptive step sequences.
- $k=(1,4)$, $C=(2,3)$ and $k=(1,2)$, $C=(2,1.5)$ share $\alpha_2=4/3$.

A meaningful conductivity-contrast case must therefore act through the temperature-specified liquid wall. The case `KC4` changes $(k_1,C_1)$ from $(1,2)$ to $(0.5,1)$. That holds $\alpha$ and both Stefan numbers fixed and raises $k_2/k_1$ from 2 to 4. The effective liquid forcing $k_1A/q^0_1$ is halved.

**Consequence 2.** The production operator is linear in temperature with fluxes $k\,\Delta T/\Delta x$, so the invariance also holds discretely, up to rounding. It is not tested separately.

**Stefan numbers.** $\mathrm{St}_j=C_j|g_j^0|/H$, using the initial wall temperatures. With $q^0$ fixed this equals $\big(q^0_jL_j/(\alpha_jH)\big)(1\pm v_0L_j/(2\alpha_j))$, with $+$ for the liquid and $-$ for the solid. Here $L_j$ is the initial phase width, 0.5 m. Changing $H$ alone (cases SL and SH) varies both Stefan numbers at fixed $k$, $C$ and $\alpha$. Changing $C_2$ at fixed $k$ (case AD) varies $\alpha_2$, and necessarily $\mathrm{St}_2\propto1/\alpha_2$. AD and SL share $\mathrm{St}_2=0.179$, so comparing them partly separates the solid diffusivity from the solid Stefan number. They still differ in $\mathrm{St}_1$.

| Case | Varied | Held fixed | $k$ | $C$ | $H$ | $\alpha$ | $k_2/k_1$ | $\alpha_2/\alpha_1$ | $\mathrm{St}_1,\mathrm{St}_2$ | Horizon (s) | Reversals required |
|---|---|---|---|---|---|---|---:|---:|---|---:|---:|
| B0L | horizon | everything else (= M15) | 1, 2 | 2, 3 | 4 | 0.5, 0.667 | 2 | 1.33 | 0.844, 0.340 | 3.1 | 6 |
| KC4 | $k_1$, $C_1$ together | $\alpha$, St, H | 0.5, 2 | 1, 3 | 4 | 0.5, 0.667 | 4 | 1.33 | 0.844, 0.340 | 1.1 | 2 |
| AD | $C_2$ | $k$, $H$ | 1, 2 | 2, 1.5 | 4 | 0.5, 1.333 | 2 | 2.67 | 0.844, 0.179 | 1.1 | 2 |
| SL | $H$ | $k$, $C$, $\alpha$ | 1, 2 | 2, 3 | 8 | 0.5, 0.667 | 2 | 1.33 | 0.398, 0.179 | 1.1 | 2 |
| SH | $H$ | $k$, $C$, $\alpha$ | 1, 2 | 2, 3 | 2 | 0.5, 0.667 | 2 | 1.33 | 1.875, 0.609 | 1.1 | 2 |
| CQ | horizon (diagnostic) | M15 | 1, 2 | 2, 3 | 4 | as B0 | 2 | 1.33 | 0.844, 0.340 | 0.25 | none |
| CL | linear profile (diagnostic) | M15 materials | 1, 2 | 2, 3 | 4 | as B0 | 2 | 1.33 | 0.750, 0.375 | 0.25 | none |

**Reference-only screen** ($N=20$, `rtol` $=10^{-9}$, ledgered), run before the protocol was frozen:

- B0 to 4 s: eight turns, at 0.375, 0.834, 1.366, 1.842, 2.364, 2.843, 3.363 and 3.844 s. A 3.1 s horizon contains exactly six turns, at least 0.26 s from the end.
- $k=(1,4)$, $C=(2,6)$: identical to B0 (Consequence 1).
- $C_2=1.5$: turns at 0.361 and 0.831 s.
- $C_1=4$: turns at 0.475 and 0.905 s; rejected because it changes $\mathrm{St}_1$ to 1.875 and so duplicates SH.
- SL: turns at 0.342 and 0.831 s.
- SH: turns at 0.417 and 0.860 s.
- $k_1\in\{0.8,0.5,1.25\}$ at fixed $\alpha_1$: two turns before 1.1 s in each case. $k_1=0.5$ was chosen for the largest contrast; the 1.25 case runs closer to a zero liquid wall temperature.
- CL to 0.5 s: its first turn is at 0.267 s, so the 0.25 s diagnostic horizon contains none.

## 3. Truncation error of the production interface-flux reconstruction

For one phase, measure $r\ge0$ from the front into the phase and write $u(r)=|T|$, with $u(0)=0$ and $q=k\,u'(0)$. The production interface control volume (ICV) is $[j\Delta x,\delta]$ with $j=\lfloor\delta/\Delta x-\tfrac12\rfloor$. Its width therefore satisfies $V\in[\tfrac12\Delta x,\tfrac32\Delta x)$. The flux is
$$
q_G=\frac{k\,\bar u}{V/2},\qquad \bar u=\frac1V\int_0^Vu\,dr .
$$
For $u=u_1r+u_2r^2/2+u_3r^3/6+\dots$ we have $\bar u=u_1V/2+u_2V^2/6+u_3V^3/24+\dots$, and therefore
$$
\boxed{\,q_G-q=\frac{k\,u''(0)}{3}\,V+\frac{k\,u'''(0)}{12}\,V^2+O(V^3)\,}
$$
when $\bar u$ is the exact phase average, as with exact cell-average initialization. The error is first order in $\Delta x$ through $V$. It is zero for linear profiles. It depends on alignment through $V/\Delta x\in[\tfrac12,\tfrac32)$, and it jumps by $k\,u''\Delta x/3$ whenever the grouping changes $V$ by $\Delta x$ at the mid-cell threshold.

**Why curvature is generic at a moving front.** Differentiating $T(s(t),t)=0$ along the front gives $T_t+s'T_x=0$ there. With $T_t=\alpha T_{xx}$:
$$
u''(0)=\frac{s'}{\alpha}\,u'(0)\cdot\sigma_j,\qquad \sigma_1=+1\ \text{(liquid, } r=s-x),\quad \sigma_2=-1\ \text{(solid, } r=x-s).
$$
This holds for all $t>0$, whatever the initial profile. Two consequences follow:

- **The curvature is tied to the speed.** For exact averages the reconstruction error is $\pm\,|s'|\,q\,V/(3\alpha)$. It vanishes at reversals to first order, which is consistent with second-order reversal times.
- **A linear initial profile with $s'(0)\ne0$ is incompatible.** It is exact at $t=0$, but the true solution acquires the curvature above within a layer of thickness $\sqrt{\alpha t}$.

The predicted size of a grouping-switch error jump is therefore $|s'|\,q_j\,\Delta x/(3\alpha_j)$ for exact averages.

**Mechanism attribution.**

| Candidate | Role | How M16 tests it |
|---|---|---|
| Reconstruction formula | primary: the one-sided mean-to-gradient map is exact only for linear $u$ | static identity C1 |
| Interface alignment and thin-cell grouping | set $V$, the coefficient | alignment variants; switch jumps |
| Initialization | exact cell averages realise the leading error exactly at $t=0$; centroid point values change $\bar u$ by $O(V^2u'')$ and so the coefficient | CQP |
| Cut-cell averaging | the true average of a curved profile, combined with the linear-profile assumption | part of the reconstruction formula |
| Numerical state | after $t=0$ the evolved ICV mean is no longer the exact average | decomposition C3 |

## 4. Initial-flux diagnostics

- **C1 (static identity).** Apply the production `CutCellStefan1D.fluxes` to exact averages of $u=u_1r+u_2r^2/2+u_3r^3/6$, over 32 offsets $\times$ 3 grids $\times$ 3 profiles. Require $q_G-q$ to equal $ku_2V/3+ku_3V^2/12$, which is exact for cubics, with a relative residual of at most $10^{-9}$. Require linear profiles to be exact within $10^{-12}$ W/m².
- **C2 (dynamic error histories).**
  - CQ and CL on every diagnostic grid, both prescribed and coupled.
  - CQ with centroid point-value initialization, prescribed only.
  - Record:
    - $e(0)$
    - the maximum error in the early window $t\le t_e=10\,\Delta x^2/\alpha_{\min}$, ten ICV diffusion times
    - the maximum after $t_e$
    - the early-window integrated net error
    - the maximum accumulated heat error
    - the front-position error (coupled)
- **C3 (decomposition).** At about 46 log-spaced step indices per run, compare three quantities:
  - the total production error $e_{\text{tot}}(t)$
  - the reconstruction error $e_{\text{rec}}(t)$, obtained by applying the production operator to the exact reference averages at $t$
  - the prediction $ku''V/3$, with $u''$ from the reference interpolant

  The state contribution is $e_{\text{tot}}-e_{\text{rec}}$.
- **Attribution test.** On every non-point run, $e(0)$ must equal the prediction within $10^{-9}$ W/m².
- **Transient classification** (reported; rule fixed in advance):
  - *Short-lived transient:* the maximum error after $t_e$ is at most half of $|e(0)|$, and the early-window integrated net error is at most 25% of the run's maximum accumulated net heat error.
  - *Persistent first-order:* the maximum error after $t_e$ refines with an observed order below 1.5 on the CQ grids.
  - *Mixed:* otherwise.

## 5. Long-duration and per-cycle measures

Cycles are the forcing periods $[k-1,k)$ s, $k=1,2,3$, plus the 0.1 s remainder. They are defined from the physical forcing, independently of the numerics. Half-cycles are the intervals between consecutive reference turns. For each segment the following are recorded:

- maximum and endpoint front errors (phase-mass, half-height, logit)
- maximum absolute net-flux error
- signed accumulated heat increment
- absolute heat increment $\int|e_{\text{net}}|\,dt$
- maximum energy residual
- maximum phase-mass closure
- at cycle ends, the shape deviation $\max|\phi-\phi_{\text{logistic}}(c)|$, with $c$ fitted to the same phase mass

**Growth.** Let $e_k$ be the maximum phase-mass error in complete cycle $k$. The run is flagged as *superlinear* when $e_3>10^{-6}$ m, $e_1<e_2<e_3$ and $e_3-e_2>2(e_2-e_1)$.

**Grouping switches.** Each switch records:

- its time
- the cell fraction after the switch
- the interface velocity $\Delta s/\Delta t$
- the flux-error vectors before and after
- the predicted exact-average jump $|v|q_j\Delta x/(3\alpha_j)$

**Refinement orders.** Observed orders are least-squares slopes of $\log e$ against $\log\Delta x$ over all executed grids of a family, using actual $\Delta x$.
