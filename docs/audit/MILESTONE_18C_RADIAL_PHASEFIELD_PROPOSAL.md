# M18c proposal: radial (cylindrical) phase-field transport and its coupling (design only)

**Status: proposal. Nothing is implemented.** It builds on the verified isolated cylindrical operator ([M18a](MILESTONE_18A_REPORT.md), [M18b](MILESTONE_18B_REPORT.md)) and on the planar coupling of M11–M16.

## 1. Radial conservative Allen–Cahn

Let $\phi=1$ in the inner phase and 0 outside. Per radian and unit length:
$$
\partial_t\phi+\frac1r\partial_r(rJ)=S,\qquad J=\gamma\big(\varepsilon\,\partial_r\phi+\phi(1-\phi)\big),
$$
- **Sharpening sign.** The outward normal of the $\phi=1$ region is $-\nabla\phi/|\nabla\phi|=+\hat r$, so the sharpening term enters as $+\phi(1-\phi)$ for $\partial_r\phi<0$.
- **Discretisation.** Conservative finite volume with face areas $r_f$ and cell areas $A_i=(r_{i+1}^2-r_i^2)/2$. The update is $A_i\dot\phi_i=r_{i}J_{i}-r_{i+1}J_{i+1}+A_iS_i$.
- **Walls.** $J(R_{\text{in}})=J(R_{\text{out}})=0$, which closes the phase mass. The phase must stay far from both walls, with $\phi\to1$ and $\phi\to0$ there.

## 2. Phase volume and position estimators

The phase "mass" per radian is $\mathcal M=\int\phi\,r\,dr=\sum_i\phi_iA_i$. The **mass-equivalent front** $s_V$ is defined by
$$
\frac{s_V^2-R_{\text{in}}^2}2=\mathcal M .
$$
This is the radial analogue of the planar phase-mass front, and the latent-consistent quantity, because the thermal latent inventory is $Hs^2/2$.

For a logistic profile $\phi=\{1+e^{(r-c)/\varepsilon}\}^{-1}$, the odd part of $\phi-\mathbb 1_{r<c}$ times $r$ does not integrate to zero:
$$
s_V^2=c^2+\tfrac{\pi^2}3\varepsilon^2+\text{(exponentially small)} \quad\Rightarrow\quad s_V-c\approx\frac{\pi^2\varepsilon^2}{6c}=\frac{\pi^2}6\,\kappa\varepsilon^2 .
$$
This must be **derived and verified** in M18c before use. If it holds, the half-height (φ = 0.5) and logit estimators are offset from the mass front by a curvature term, even for an exact equilibrium profile. With $\varepsilon=1.5\Delta r$ and $\kappa\Delta r\approx0.05$, the offset is about $0.18\Delta r$. It decreases as $\Delta r^2\kappa$, not with the planar shape bias alone. **Thermal geometry should follow $s_V$, not $c$.**

## 3. Source normalisation: why the planar rule cannot be assumed

The planar M5–M16 rule injects $S_i=\dot s\,w_i/(\Delta x\sum w)$ with $w=\phi(1-\phi)$, so that $\Delta x\sum S_i=\dot s$, the planar latent rate. In a cylinder:

1. **Measure.** The thermal latent rate is $H s\dot s$, so the phase mass must change by $s\dot s=(F_0-F_1)/H$ per radian. The normalisation must use cell **areas**: $S_i=s\dot s\,w_i/\sum_i w_iA_i$. Reusing the planar weights $\Delta x$ would inject the wrong mass whenever $A_i\neq\bar r\Delta x$, which has an $O(\varepsilon\kappa)$ relative error.
2. **Shape.** A radially translating logistic satisfies $\partial_t\phi=\dot c\,\phi(1-\phi)/\varepsilon$ pointwise. But keeping $s_V$ consistent requires $\dot c=s\dot s/(c+\dots)$. Because of §2 this differs from $\dot s$ at $O(\kappa\varepsilon^2)$, so a kernel that is exact for planar translation reshapes the radial profile slightly.
3. **Weight asymmetry.** $w_iA_i$ is skewed toward larger $r$. The injected mass is centred outside $c$, which biases the profile shape at $O(\varepsilon\kappa)$, an effect absent in planar geometry.

Item 1 is a hard conservation requirement. Items 2 and 3 are accuracy effects that must be measured.

## 4. Curvature terms and possible artificial motion

- **Continuum.** The continuous radial conservative Allen–Cahn has $J=0$ for the exact logistic, so it has no curvature-driven motion in the radially symmetric continuum. This is unlike non-conservative Allen–Cahn, which moves by mean curvature.
- **Discrete.** A discrete logistic, combined with face-area weighting, makes $r_fJ_f$ nonzero and non-uniform. This can drift the profile shape, and with the source it can drift the estimators.
- **Test.** With $S=0$ and a stationary front, phase mass must be conserved exactly, and any motion of $c$ or the shape must be measured against $\Delta r$, $\varepsilon/\Delta r$ and $\kappa$. Report its rate and whether it saturates. This decides whether a curvature correction is needed. No empirical correction may be introduced.

## 5. Verification sequence (each stage gated)

1. **Static.** Exact cell averages of logistic profiles in $r$, and the $s_V$–$c$ relation of §2 against quadrature over several $\kappa\varepsilon$.
2. **Phase-only, no source.** Stationary profiles over many relaxation times $\varepsilon/\gamma$: mass closure to round-off, drift of $c$, and shape deviation.
3. **Phase-only with prescribed rate.** Inject $s\dot s$ from the qualified M18b references (W1, W2) and the M18a line-source solutions. Compare $s_V(t)$ with $s_{\text{ref}}(t)$ (mass bookkeeping should be exact up to time quadrature), and the half-height and logit offsets with the curvature prediction. Use three resolutions, three alignments and two curvatures.
4. **Coupled.** The thermal geometry follows $s_V$, and the injection uses the operator's computed jump. Compare with the W1 and W2 references for reversal times, $s_V$ error, flows, energy and the cycle behaviour of M16, with no reference data entering the update.

## 6. Interfaces with the existing code

- **New code.** Any implementation should be a new opt-in module, with `src/radial_stefan.py` unchanged.
- **Reuse.** The planar `phase_rhs_batch` must not be reused as is: its fluxes lack the $r_f$ weights.
- **Regression.** Every planar and M18a/M18b test must remain unchanged.

## 7. Open questions to settle in the M18c derivation

- The exact discrete equilibrium of the radial conservative Allen–Cahn on a uniform $r$ grid, and whether the M5 kernel-shape lag reappears with a curvature-dependent sign.
- Mobility selection. Planar runs used $\gamma=|v_0|$. In radial geometry the relaxation time $\varepsilon/\gamma$ and the front speed vary with $s$.
- The interaction of the merge threshold, which follows $s_V$, with the phase profile when $s_V$ and $c$ straddle a face.
