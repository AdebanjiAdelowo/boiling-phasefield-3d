# M10 two-sided planar thermal derivation

## Audit of the M9 proposal

The proposal places the higher-enthalpy phase on the left. Its jump, similarity equation and sensible balances are consistent with that ordering. The alternate sign in the M10 brief corresponds to the lower-enthalpy phase on the left. Assigning the latent inventory to the phase with higher enthalpy resolves the apparent sign difference. The proposal's moving Neumann problem remains a useful later benchmark. M10 uses a bidirectional exact traveling profile on a finite interval for prescribed motion, with no phase-field or free-boundary integration.

## Sign and conservation

Take the normal from left to right and define superheat \(\theta_j=T_j-T_\Gamma\) relative to constant saturation temperature. Use positive, constant phase conductivity \(k_j\) and volumetric heat capacity \(C_j=\rho c_j\). A common constant density and a quiescent bulk are consistent with conversion mass flux \(\rho\dot s\) in magnitude. In each phase,
$$
C_j\partial_t\theta_j=k_j\partial_{xx}\theta_j,\qquad
q_j=-k_j\partial_x\theta_j,\qquad \theta_1(s^-)=\theta_2(s^+)=0.
$$
For M10 take phase 1 as liquid and phase 2 as solid for melting, or equivalently the higher-enthalpy and lower-enthalpy phases. The enthalpies are \(h_1=C_1\theta_1+\rho L_h\) and \(h_2=C_2\theta_2\), with \(L_h>0\) per unit mass. Distributional conservation \(\partial_t h+\partial_x q=0\) gives \(q_2-q_1=\dot s(h_2-h_1)\). Thus
$$
\rho L_h\dot s=q_1(s^-)-q_2(s^+)
=-k_1\partial_x T_1(s^-)+k_2\partial_x T_2(s^+).
$$
A hot left phase with flux 1.4 into the interface and a cold right phase carrying 0.6 away gives melting, with liquid expanding to the right. Fluxes 0.6 and 1.4 give solidification with liquid retreating. Equal positive fluxes balance at the interface. These are signed fluxes along the same axis. The normal heat input from the right is \(-q_2\).

Differentiating sensible integrals over \([0,s]\) and \([s,D]\) produces moving boundary terms \(+C_1\theta_1(s^-)\dot s\) and \(-C_2\theta_2(s^+)\dot s\). Both vanish at saturation. Hence
$$
\dot E_1=q(0)-q_1(s^-),\quad
\dot E_2=q_2(s^+)-q(D),\quad
\frac{d}{dt}(E_1+E_2+\rho L_h s)=q(0)-q(D).
$$

## Discrete inventory and crossing

Store two sensible inventories per cell, each \(E_{ji}=C_j\int_{\text{cell}\cap\Omega_j}\theta_j\,dx\) per unit area. The exact cell latent inventory is \(\rho L_h\lvert\text{cell}\cap\Omega_1\rvert\). A single mixed temperature multiplied by a blended heat capacity cannot recover the two inventories or both gradients in general.

Use the M4 merged control volume once in each wall-to-interface coordinate. Reflect the right coordinate and negate its fluxes when reporting them along +x. Each merged interval starts at a grid face and extends at least half a cell to the interface. Interior face heat cancels in pairs and each interface flux is used once in its phase sensible balance. The explicit step uses the stricter M4 monotonicity limit, including the wall and interior bounds. On movement, M4 re-partitions the union of the old and new merged regions with a mean-preserving linear reconstruction through saturation. On contraction it first includes the cells entering the merged region. This conservative remap, applied independently to each phase's inventory, implements the change of control-volume support without injecting sensible heat. It does introduce profile approximation. The explicit conduction bound by itself proves neither split-temperature bounds nor moving-interface accuracy.

For prescribed motion, the impulse \(J=\rho L_h\Delta s-\Delta t(q_1-q_2)\) measures the signed mismatch between imposed latent transfer and the computed flux jump. Count geometry-based latent change once. The conservative step identity is \(\Delta(E_1+E_2+\rho L_h s)=\Delta t[q(0)-q(D)]+J\). Report \(J\) independently of algebraic closure. For free Stefan motion the continuous physical balance requires zero mismatch. M10 evaluates the Stefan velocity but drives the update only with externally specified geometry.

## Independent moving reference

For constant speed \(v\ne0\), set \(s=s_0+vt\), \(y=x-s(t)\), and \(b_j=v C_j/k_j\). Choose
$$
\theta_j(y)=g_j(1-e^{-b_j y})/b_j,\qquad g_j=-Q_j/k_j.
$$
Differentiation gives \(k_j\theta_j''=-v C_j\theta_j'\), \(\theta_j(0)=0\), and \(q_j(y)=Q_j e^{-b_j y}\). Choosing \(Q_1-Q_2=\rho L_h v\) satisfies the jump. Prescribe both exact endpoint temperatures, and integrate the profile over each phase segment for initial and reference inventories. For fixed walls, integrate their exponential time traces independently. At \(v=0\) use the linear limit. Unbalanced linear fields test instantaneous flux only.
