# M18b derivation: independent forward cylindrical Stefan reference

Scope: matched-density, radially symmetric cylinders. The isolated M18a operator (`src/radial_stefan.py`, unchanged) is compared under prescribed, independently computed, wall-driven motion. No phase field is involved.

## 1. Quantities and conventions

- **Phases and enthalpy.** Phase 0 is inner, on $R_{\text{in}}<r<s(t)$; phase 1 is outer, on $s<r<R_{\text{out}}$. $H$ is the signed volumetric enthalpy difference, inner minus outer, so $H>0$ with $\dot s>0$ is melting.
- **Local flux density** $q=-k\,\partial_rT$ (W/m²), positive along $+r$.
- **Heat flow per radian and unit length** $F=r\,q$ (W/(m·rad)). The total radial heat flow per unit axial length is $2\pi F$, through the interface area per unit length $2\pi s$.
- **Annular phase areas** per unit length are $\pi(s^2-R_{\text{in}}^2)$ and $\pi(R_{\text{out}}^2-s^2)$. Per radian, the latent inventory is $Hs^2/2$, and its change is $H(s'^2-s^2)/2$, not the planar $Hs\,\Delta s$.

The governing equations are
$$
C_j\,\partial_t\theta_j=\frac1r\partial_r\big(r\,k_j\,\partial_r\theta_j\big),\qquad \theta_j(s,t)=0,\qquad H\,s\,\dot s=F_0(s^-)-F_1(s^+),
$$
$$
\frac{d}{dt}\Big[\sum_jC_j\!\!\int\theta_j\,r\,dr+\frac{Hs^2}2\Big]=F(R_{\text{in}})-F(R_{\text{out}}),\qquad
\dot E_0=F(R_{\text{in}})-F_0,\quad \dot E_1=F_1-F(R_{\text{out}}).
$$

## 2. Front-fixing transformation

Map each phase onto a fixed interval:
$$
\xi=\frac{r-R_{\text{in}}}{W_0}\in[0,1],\quad W_0=s-R_{\text{in}},\qquad \eta=\frac{r-s}{W_1}\in[0,1],\quad W_1=R_{\text{out}}-s .
$$
The node velocities are $\partial_tr|_\xi=\xi\dot s$ and $\partial_tr|_\eta=(1-\eta)\dot s$. Combining $\partial_t|_{\text{fixed}}=\partial_t|_r+(\partial_tr)\,\partial_r$ with $\partial_t\theta|_r=\alpha(\theta_{rr}+\theta_r/r)$:
$$
\theta_{0,t}\big|_\xi=\alpha_0\Big(\frac{\theta_{\xi\xi}}{W_0^2}+\frac{\theta_\xi}{rW_0}\Big)+\frac{\xi\dot s}{W_0}\theta_\xi,\qquad r=R_{\text{in}}+\xi W_0,
$$
$$
\theta_{1,t}\big|_\eta=\alpha_1\Big(\frac{\theta_{\eta\eta}}{W_1^2}+\frac{\theta_\eta}{rW_1}\Big)+\frac{(1-\eta)\dot s}{W_1}\theta_\eta,\qquad r=s+\eta W_1,
$$
$$
\dot s=\frac{F_0-F_1}{Hs},\qquad F_0=-k_0\,s\,\frac{\theta_\xi(1)}{W_0},\quad F_1=-k_1\,s\,\frac{\theta_\eta(0)}{W_1}.
$$
The terms $\theta_\xi/(rW_0)$ and $\theta_\eta/(rW_1)$ are the radial geometric terms. The $\dot s$ terms are the coordinate motion.

## 3. Discretisation (`scripts/heatflux_audit/radial_forward_reference.py`)

- **Space.** Chebyshev Gauss–Lobatto collocation with $N$ nodes per phase. Only the differentiation-matrix helper is shared with the M15 planar reference. Dirichlet walls and $\theta=0$ at the front sit at the end nodes.
- **Time.** SciPy Radau IIA (order 5) with adaptive steps and dense output. Accumulators integrate both wall flows and both interface flows.
- **Energies.** Sensible energies and cell inventories integrate the collocation polynomial times $r$ *exactly*: in $u\in[-1,1]$, $r$ is a degree-1 Chebyshev series, so the product is integrated as a series. Inventories therefore need no remapping and carry spectral accuracy.
- **Independence.** Nothing is imported from `src/`. The transformed equations are non-conservative, so the global energy residual is an independent check.
- **Turns.** Turns are event roots of $F_0-F_1$, polished by Brent's method and classified by sign and slope, as in M15.

## 4. Independent checks before any production comparison

1. **Analytical recovery.** The three M18a line-source solutions (RA, RB, RS) are solved as the *same* physical problems: annulus [0.1, 1.1] m, initial data equal to the exact solution at its positive start age, and exact wall traces. The comparison covers position, both interface flows, cell inventories, temperature profiles at mid-horizon and the end, sensible energies, the energy residual and the sign of the displacement. The ladder is $N=24,32,40$ with `rtol` $10^{-11}$ and $10^{-12}$.
2. **Steady state.** $\theta_j=-(F/k_j)\ln(r/s)$ with equal flows must keep the front stationary and every flow equal to $F$ over 1 s.
3. **Planar limit with the geometric correction.** Use the M15 planar B0 data on the annulus $[R,R+1]$, with $x=r-R$. The radial equation differs only by $\alpha\theta_r/r=O(1/R)$, so the front difference from the planar M15 reference must scale like $1/R$: the difference at $R=10^3$ must be $10\pm1.5$ times that at $R=10^4$.
4. **Quadrature investigation.** The M18a identity is recomputed with three independent integration methods (`m18b_quadrature.py`).

## 5. Wall-driven configurations

The initial profiles are a steady radial part plus a small quadratic correction:
$$
\theta_j(r,0)=A_j\ln(r/s_0)+b_j(r-s_0)^2,\qquad A_j=-q_j^0s_0/k_j,\qquad b_j=-\frac{v_0A_j}{2\alpha_js_0},\qquad v_0=\frac{q_0^0-q_1^0}H.
$$
- **Compatibility.** The ln part is harmonic, and $\alpha(\theta_{rr}+\theta_r/r)=2\alpha b(2-s_0/r)$. The choice of $b$ enforces the front condition $\alpha\cdot2b+v_0\theta_r(s_0)=0$.
- **Walls.**
$$
g_0=g_0^0+\dot g_0\frac{\sin\omega t}{\omega}-A(1-\cos\omega t),\qquad g_1=g_1^0+\dot g_1\frac{\sin\omega t}{\omega},
$$
with $\dot g_j=2\alpha_jb_j(2-s_0/R_j)$ (first-order wall compatibility) and $\omega=2\pi$. The other parameters are $q^0=(3,2)$ W/m², $k=(1,2)$, $C=(2,3)$ and $H=4$.

**Reference-only screen** (ledgered; $N=24$, `rtol` $10^{-9}$, to 2 s):

| Attempt | Geometry and amplitudes | Outcome |
|---|---|---|
| 1 | Purely quadratic profiles; [0.2, 1.2] with $s_0=0.6$ and [0.1, 1.1] with $s_0=0.3$; $A\in\{0.6,0.8,1.0\}$ | **Inadmissible.** The compatibility curvature forced wall rates up to about 11 K/s; the inner wall fell below saturation and the inner flow turned negative. The higher-curvature solves failed (Radau step underflow) |
| 2 | Log-plus-quadratic, same grid of cases | [0.2, 1.2], $s_0=0.6$: admissible at $A=0.6$ (walls ≥ 0.886 and ≤ −0.289 K, flows ≥ 0.78) with turns at 0.377 and 0.760 s. $A=0.8$ and $1.0$ were admissible but with smaller margins. [0.1, 1.1], $s_0=0.3$ at $A=0.6$: inner wall < 0 (inadmissible); at 0.8 and 1.0 the solve failed |
| 3 | [0.1, 1.1], $s_0=0.3$, $A\in\{0.3,0.35,0.4\}$ | $A=0.4$: walls ≥ 0.20 and ≤ −0.20 K, flows ≥ 0.17, turns at 0.276 and 0.659 s |

Selected configurations:

- **W1 (principal):** [0.2, 1.2] m, $s_0=0.6$, $A=0.6$ K, horizon 1.1 s, two reversals required.
- **W2 (secondary curvature):** [0.1, 1.1] m, $s_0=0.3$, $A=0.4$ K, horizon 1.1 s, two reversals required.

At $N=32$, $\kappa\Delta r$ is about 0.05 for W1 and 0.10 for W2. In both cases the third turn lies after 1.1 s. The amplitudes were chosen for admissibility margins and turn separation, not from any production result.

## 6. Production comparison (prescribed motion)

- **Inputs.** The unchanged operator receives the same physical data: exact initial inventories (closed form for the log-plus-quadratic profiles), the wall schedule at each step start, and the reference trajectory $s(t_i)$ from dense output.
- **Motion energy.** The per-step impulse $J=H(s'^2-s^2)/2-\Delta t(F_0-F_1)$ is accounted for explicitly.
- **Not a coupled run.** This is not a free-boundary production simulation, because the interface does not move by its own flux jump.

## 7. Geometric conservation (isolated operator)

These checks run on the [0.2, 1.2] annulus at $N=32$ over 400 steps:

- **Motions.** Advancing, receding, a reversal through zero speed, crossings of a face in both directions, and fronts alternating within $10^{-15}$ (relative) on either side of a face, which produces repeated thin cut cells.
- **Required.**
  - A saturated field stays exactly zero.
  - Random signed data obey the energy identity, with the exact annular latent change, to $10^{-13}$ relative.
  - Energy signs are preserved.
- **Reported.** The gap that a planar $Hs\Delta s$ approximation would leave.
