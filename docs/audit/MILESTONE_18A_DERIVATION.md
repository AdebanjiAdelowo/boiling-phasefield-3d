# M18a derivation: cylindrical two-sided cut-cell thermal operator

Scope: the first step of the [M18 proposal](MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md). The problem is a radially symmetric cylindrical front ($m=1$) on an annulus, with matched density, no flow and $T_\Gamma=T_{\text{sat}}$. The operator is tested isolated with prescribed motion. There is no phase field, no coupling and no sphere.

## 1. Continuous problem

Phase 0 occupies $R_{\text{in}}<r<s(t)$ and phase 1 occupies $s<r<R_{\text{out}}$. With $\theta=T-T_{\text{sat}}$:
$$
C_j\theta_{j,t}=\frac{k_j}{r}\partial_r(r\,\theta_{j,r}),\qquad \theta_j(s)=0,\qquad H\,s\,\dot s=F_0-F_1,\qquad F_j=-k_j\,r\,\theta_{j,r}\big|_s .
$$
$F$ is the heat flow per radian and unit length, positive along $+r$. $H$ is **signed**: it is the inner minus the outer volumetric enthalpy, so $H<0$ describes an inner solid and outer liquid, and outward motion with $H<0$ is solidification. Energy per radian obeys
$$
\frac{d}{dt}\Big[\sum_j C_j\!\int\theta_j\,r\,dr+\frac{H s^2}{2}\Big]=F(R_{\text{in}})-F(R_{\text{out}}),
$$
because the moving-limit terms vanish at saturation. The latent inventory is $Hs^2/2$, and the interface length $s$ weights the Stefan balance.

## 2. Discrete operator (`src/radial_stefan.py`, new and opt-in)

The grid has uniform faces $r_i=R_{\text{in}}+i\,\Delta r$. The unknowns are full-cell sensible inventories $E_{j,i}=C_j\int_{\text{cell}\cap\text{phase }j}\theta\,r\,dr$.

**Log-distance flows.** Let $\bar\ell$ be the area-weighted mean of $\ell=\ln r$ over a region. For two regions or points $a$ and $b$:
$$
F_{ab}=-k\,\frac{\bar\theta_b-\bar\theta_a}{\bar\ell_b-\bar\ell_a}.
$$
This rule is used for the walls (point values $\ln R$), interior faces, the face into the interface control volume, and the interface itself (the point $\ln s$, where $\theta=0$). For $\theta=A\ln r+B$, cell averages satisfy $\bar\theta=A\bar\ell+B$ **exactly**, so every flow equals $-kA$. The operator is therefore exact for the steady radial solutions, which is the curved analogue of planar exactness for linear profiles. The means are evaluated as $\ln a+$ an offset, with `log1p`, to avoid cancellation at large radius.

**Interface control volume.** For phase 0 it is $[r_{j_0},s]$, with $j_0=\lfloor(s-R_{\text{in}})/\Delta r-\tfrac12\rfloor$. Phase 1 is the mirror image from $R_{\text{out}}$. Cut cells thinner than $\Delta r/2$ are merged, so $V\in[\tfrac12,\tfrac32)\Delta r$, as in M4 and M10.

**Update.** Explicit Euler on the inventories. The same interface flows feed the speed $\dot s=(F_0-F_1)/(Hs)$ and the prescribed-motion impulse $J=H(s'^2-s^2)/2-\Delta t\,(F_0-F_1)$.

**Remap.** After motion, the energy of each interface control volume (together with merged cells) is re-shared over the new cut region with the mean-preserving profile $\propto|\ln(r/s')|$. That profile vanishes at the front and is exact for steady profiles. The shares are integrals of a nonnegative integrand, evaluated by 8-point Gauss–Legendre quadrature of the `log1p` form, and the rounding remainder goes to the largest share. A difference-of-primitives formula was tried first in development. It gave a wrong-signed share of $1.9\times10^{-18}$ J for a $10^{-16}$-wide sliver cell, and was replaced before the protocol was frozen.

**Conservation.** The sum of the full-cell updates and the interface-control-volume update telescopes, giving the per-step identity
$$
\Delta\Big(\sum E\Big)+\Delta\Big(\tfrac H2 s^2\Big)=\Delta t\,(F_{\text{wall},0}-F_{\text{wall},1})+J .
$$

**Positivity.** Each updated inventory is a nonnegative combination of old values when, for every full cell and interface control volume,
$$
\frac{\Delta t\,k}{C\,A}\Big(\frac1{d_-}+\frac1{d_+}\Big)\le1,
$$
where $A$ is the region's $\int r\,dr$ and $d_\pm$ are its log-distances. The operator evaluates this every step and raises an error if it is violated. To leading order in $\Delta r/r$ the bound is the planar $0.09375\,\Delta r^2/\alpha$ at $V=\Delta r/2$. The run rule is $\Delta t\le0.075\,\Delta r^2/\alpha_{\max}$, and Stage A checks it against the computed worst limit over each trajectory.

## 3. Truncation of the interface flow

Write $\theta=\alpha\ell+\beta\ell^2+\gamma\ell^3$ with $\ell=\ln(r/s)$, and let $M_n$ be the area-weighted mean of $\ell^n$ over the interface control volume. The interface rule is $\hat F=-k\bar\theta/M_1$, so
$$
\boxed{\hat F-F=-k\,\frac{\beta M_2+\gamma M_3}{M_1}}
$$
**exactly**. This is verified in Stage A against independent quadrature. Since $M_2/M_1\approx-\tfrac23\lambda$ with $\lambda\approx V/s$, the leading error is $\tfrac13k\,\theta_{\ell\ell}(0)\,V/s$.

**Front condition.** Differentiating $\theta(s(t),t)=0$ and using the heat equation, $\alpha\,\theta_{\ell\ell}/s^2=-\dot s\,\theta_\ell/s$. So $\theta_{\ell\ell}=-s\dot s\,\theta_\ell/\alpha$, and
$$
\hat F-F\approx\frac{\dot s\,V}{3\alpha}\,F .
$$
This is the planar M16 result. The leading curvature term has been removed, and the error vanishes for a stationary front.

**Contrast with the planar formula.** Apply the planar formula $q=2k\bar\theta_G/V$, with area-weighted means, to the steady profile $\theta=-(F/k)\ell$. It gives the relative error
$$
\frac{q_{\text{planar}}-q}{q}=\pm\frac{\kappa V}{6}+O\big((\kappa V)^2\big),\qquad \kappa=1/s,
$$
with $+$ for the inner phase. The error is first order **even at steady state**. Stage A measures the ratio to $\kappa V/6$.

**Planar limit.** As $R_{\text{in}}\to\infty$, $\bar\ell_b-\bar\ell_a\to(\bar r_b-\bar r_a)/R$ and $F/s\to q$. The operator must then reproduce `TwoSidedStefan1D` on the same profile to $O(\Delta r/R)$.

## 4. Independent analytical reference (`scripts/heatflux_audit/radial_reference.py`)

The function $E_1\!\big(r^2/(4\alpha t)\big)$ solves $\theta_t=\alpha r^{-1}(r\theta_r)_r$ for $r>0$: it is the continuous line-source solution. With $s=2\lambda_0\sqrt{\alpha_0t}$ and $\lambda_1=\lambda_0\sqrt{\alpha_0/\alpha_1}$,
$$
\theta_j=A_j\big[E_1(r^2/4\alpha_jt)-E_1(\lambda_j^2)\big],\qquad F_j(r)=2k_jA_je^{-r^2/4\alpha_jt},\qquad F_j(s)=2k_jA_je^{-\lambda_j^2}\ \text{(constant)}.
$$
Since $s\dot s=2\lambda_0^2\alpha_0$, the Stefan condition gives $F_0=F_1+2H\lambda_0^2\alpha_0$, and choosing $F_1$ fixes both amplitudes explicitly. No root solve is needed.

- **Cell inventories.** Closed form, from $\int E_1\,dz=zE_1-e^{-z}$ and $r\,dr=2\alpha t\,dz$.
- **Wall traces.** Exact. The annulus excludes the singular axis, and the start is at positive age.
- **Audit.** Each configuration is checked independently:
  - the heat-equation residual by finite differences
  - saturation
  - interface flows by a one-sided difference
  - the Stefan jump
  - the phase signs
  - closed-form against quadrature cell integrals
  - the global energy balance, with wall heats by quadrature

  The derivation was made here and does not rely on the uncited literature named in the M18 proposal.

| Case | $H$ | $\lambda_0$ | $F_1$ (outer) | $F_0$ (inner) | $s$: start → end (m) | $\kappa$ (1/m) | Horizon (s) | Physics |
|---|---:|---:|---:|---:|---|---|---:|---|
| RA | 4 | 0.30 | 0.36 | 0.72 | 0.25 → 0.35 | 4.0 → 2.9 | 0.333 | melting, high curvature |
| RB | 4 | 0.45 | 0.81 | 1.62 | 0.60 → 0.70 | 1.7 → 1.4 | 0.321 | melting, low curvature |
| RS | −4 | 0.35 | −0.40 | −0.89 | 0.40 → 0.50 | 2.5 → 2.0 | 0.367 | solidification (inner solid) |

All three use $k=(1,2)$, $C=(2,3)$, $R_{\text{in}}=0.1$ and $R_{\text{out}}=1.1$ m.
