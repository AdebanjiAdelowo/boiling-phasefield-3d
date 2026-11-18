# Heat-flux closure analysis

## Primary-source comparison

Equation and page numbers below refer to the locally downloaded publisher copy of Roccon (2025), *Boiling heat transfer by phase-field method*, Acta Mechanica 236, 5623–5638. [Publisher DOI](https://doi.org/10.1007/s00707-024-04122-7)

| Reference | Paper | Repository and M1 disposition |
|---|---|---|
| Eq. (1), pp. 5624–5625 | Vapour fraction satisfies conservative Allen–Cahn with flux $J=\gamma[\epsilon\nabla\phi-\phi(1-\phi)n]$ and source $M/\rho_v$. | The library has the same terms, nested central differences and explicit clipping. Clipping changes the discrete phase budget when active. The prescribed-rate default mobility is inherited by the heat-flux path. |
| Eq. (2), p. 5625 | $M=j\lvert\nabla\phi\rvert$, with $\phi(1-\phi)/\epsilon$ as the equilibrium-profile approximation. | The legacy function multiplies an already localized jump by a second localization. The probe method first extends the surface rate, then applies the discrete gradient magnitude once. |
| Eq. (3), p. 5625 | The paper writes a phase-change term in the continuity constraint and identifies equal densities as its divergence-free limit. | E1 uses matched densities and zero velocity. A periodic divergence operator has zero integral. The FFT zero-mode removal prevents the current solver from satisfying a nonzero-mean expansion constraint. |
| Eqs. (9)–(11), p. 5626 | Conservative temperature advection, phase-interpolated diffusivity, and $S_T=-(h_{lv}/C_p)[\partial_t\phi+\nabla\cdot(u\phi)]$. The text permits omitting $S_T$ under the one-phase saturation assumption. | The legacy RHS implements advective form and receives the Allen–Cahn update with phase change excluded. A temperature reset is then applied. With nonzero divergence the advective form also lacks the $T\nabla\cdot u$ contribution of Eq. (9). |
| Eq. (12), pp. 5626–5627, §2.4 | $j=(k_v\nabla T_v-k_l\nabla T_l)\cdot n/h_{lv}$. Reconstruct the interface, probe along both normals at grid-scale distances, and extend the result into the layer. | Legacy stencils lean toward each phase at every node and generally do not sample fluxes at the two sides of the same interface point. M1 adds a standalone implementation of the paper's sequence. |
| §2.5, pp. 5627–5628, Eqs. (14)–(15) | Advance phase with the vaporisation term, advance temperature with advection and diffusion, then impose saturation in the non-driving phase. | The legacy calculation additionally applies a volumetric latent term. E1 uses wall and interface fluxes in a one-phase thermal control-volume budget. |
| §3.2, pp. 5629–5631, Fig. 3, Eqs. (24)–(26) | Isothermal hot wall, saturated liquid, and a pressure outlet. At unequal densities the liquid moves toward the outlet. The paper refers to Brown et al. [47] for the mobility setting. | The general solver has periodic stencils throughout and no held wall. M1 restricts the equivalence argument to the motionless matched-density problem. No mobility rule is inferred from the reference. |

Here $M$ is mass per volume per time in kg m⁻³ s⁻¹, $j$ is mass per area per time in kg m⁻² s⁻¹, and $n=\nabla\phi/\lvert\nabla\phi\rvert$ points from liquid to vapour. A vapour temperature gradient pointing into the vapour therefore contributes positively to evaporation. On the right Stefan front $n=-e_x$, $T_x<0$, and the conductive heat flux points in $+e_x$.

## Probe discretisation

For an equilibrium logistic profile, $\psi=\epsilon\log[\phi/(1-\phi)]$ is distance signed positive into vapour. The chain rule gives $\lvert\nabla\phi\rvert=\phi(1-\phi)\lvert\nabla\psi\rvert/\epsilon$. The two localization formulas agree at the continuum level when $\lvert\nabla\psi\rvert=1$. The gradient form integrates to one along a complete monotone planar transition in the continuum, independent of how steep the profile is. Curved layers have an area Jacobian and the discrete gradient norm introduces directional quadrature error.

The experimental entry point is `src.energy.mdot_from_probes_2d(T, phi, p)`. It uses centred differences of the bounded logit to get the normal and projects the cell centre to $x_\Gamma=x-\psi n$. In the periodic bilinear interpolant it samples at $x_\Gamma\pm hn$ and $x_\Gamma\pm2hn$, where $h=\lvert n_x\rvert \Delta x+\lvert n_y\rvert \Delta y$ bounds the projected span of a bilinear cell. For exact planar geometry, this keeps interpolation support on the intended side. The secants give the two directional derivatives. A secant centred $1.5h$ away from the interface has first-order offset error for a smooth one-sided profile. The paper specifies grid-scale probes. This implementation chooses their spacing and interpolation explicitly and reports their error.

Weights use centred differences of the original phase, with probing limited to `abs(psi) <= 16 * eps` and nonzero reconstructed gradient. The omitted continuum mass of a full planar logistic derivative outside this band is about $2.25\times 10^{-7}$. The implementation applies no rate rescaling. Projection and same-phase interpolation assume a resolved approximate signed distance, moderate curvature, and room for probes on both sides. Topology changes, closely spaced interfaces, near-wall probes, and dynamically distorted profiles still need verification.

## Mirrored Stefan boundary-value problem

On $0<s<L$, solve the one-phase diffusion equation in $0<s<\delta(t)$, with $T(0,t)=T_w$, $T(\delta,t)=T_{sat}$, saturated liquid beyond, and $\rho_v h_{lv}\dot\delta=-k_vT_s(\delta^-)$. Matched density permits $u=0$. The restriction of the reflected solution $T(x,t)=T(\lvert x\rvert ,t)$, with even vapour indicator and fronts at $x=\pm\delta$, gives the same half-domain problem as long as saturated liquid separates the fronts from the seam at $\pm L$. The wall lies at the internal face $x=0$, where each half receives its own Dirichlet wall flux. For the exact solution those fluxes have opposite Cartesian signs and equal magnitudes. A smooth even periodic temperature would have zero derivative at the symmetry plane and supply no heat. The reflected hot wall instead has a gradient jump, equivalent to a planar heater of strength $2q_w$ in the distributional conduction equation.

At the outer seam both sharp fields are constant. The finite-width sampled phase is a mirrored logistic with exponentially small tails in the liquid. Reflection makes adjacent seam values identical. The two physical front orientations have opposite signs and neither belongs to the wrap. The sharp solution has constant phase at the wall. The diffuse initialization reflects a tail that can have a small cusp there. A future phase evolution should enforce zero wall phase flux per half and check the near-wall layer. E1 uses warm-start similarity data and a frozen phase field.

## Latent heat and discrete conservation

$h_{lv}/C_p$ has units K and $\partial_t\phi+\nabla\cdot(u\phi)$ has units s⁻¹. When the phase term is positive, Eq. (11) removes sensible heat. Substituting Eq. (1) gives

$$
S_T=-\frac{h_{lv}}{C_p}\left(\nabla\cdot J+\frac{M}{\rho_v}\right).
$$

For constant matched density and heat capacity, using the full conservative phase increment in Eq. (11) yields the sensible-plus-latent energy identity for $E=\rho C_p(T-T_{sat})+\rho h_{lv}\phi$. With common conservative advective fluxes, the advective phase terms cancel locally in the production budget. Diffusion and boundary fluxes account for the rest. With explicit Euler and no clipping, the matching discrete phase and heat increments give the corresponding one-step identity. Variable properties, clipping, a saturation reset, and advective-form discretisation require separate treatment. Applying a variable $C_p(\phi)$ in Eq. (11) alone does not establish total enthalpy conservation.

The coupled legacy call supplies $\nabla_h\cdot J-\nabla_h\cdot(u\phi)$. It omits $M/\rho_v$ and retains phase advection with the wrong role in the source. Even at zero velocity it applies local numerical redistribution as heating and cooling without absorbing the heat of phase change. In Phase 0 that calculation drove the normalized temperature to −39 K. In the new periodic manufactured check with $u=\gamma=0$, the legacy calculation creates $3.125\times10^{-5}$ J per metre depth of excess sensible-plus-latent energy. Supplying full Eq. (11) under the constant-property assumptions closes to $2.5\times10^{-22}$ J per metre depth.

For the one-phase Stefan formulation, $T_{sat}$ is the interface temperature and the outgoing vapour heat flux equals the latent consumption. Thus `dE_sensible/dt + h_lv * integral(M) = q_wall` per half, with zero sensible-energy density relative to saturation at the moving front. Adding Eq. (11) on top of this sharp-interface energy budget would count latent heat twice. In a diffuse solver with a staircase saturation reset, omission alone gives no discrete guarantee. The clamp heat, phase clipping, flux used in the energy update, and $h_{lv}\int M$ must all be measured. The E1 frozen-region update uses the prescribed analytical interface flux and a conservative sensible-heat update. This gives a bookkeeping and boundary test independently of probe error.

The periodic manufactured audit is an algebraic check of Eq. (11). With matched constant properties, a conservative compact Laplacian with explicit Euler has a Fourier diffusion limit $\alpha\Delta t/\Delta x^2\le 1/2$ in one dimension with uniform interior cells. Half-cell wall distances and cut cells can impose stricter local bounds. In E1 the maximum interior diffusion number is 0.2 and the cell next to the wall has one doubled face coefficient. The finite-volume step stays in the saturation-to-wall interval for the tested exact inputs. This does not establish stability for the coupled moving-front equations or guarantee positivity for a prescribed outgoing face flux with arbitrary data.

## M2 discrete coupling

The opt-in mirrored wall path in §2.5's one-phase regime imposes saturation on the liquid grid cells. Its phase equation uses a conservative face flux with zero net phase flux at the wall and at the reflected liquid seam. Per half and per unit wall area, the exact identity of the conservative updates is

$$
\begin{aligned}
\Delta m_v &= \Delta t\,\Delta x\sum_i M_i,\\
\Delta E_{\mathrm{sens}} &= \Delta t\,q_w - h_{lv}\Delta m_v + E_{\mathrm{remap}}.
\end{aligned}
$$

The second line holds for the corrected path with zero additional volumetric source. The saturation remap $E_{\mathrm{remap}}$ is the sensible increment of cells reassigned to the saturated phase. In the reported combined runs it was zero. The physical audit subtracts only wall heat from sensible plus latent energy, so a nonzero remap would appear in that residual. Zero phase clipping and velocity rescaling preserve the audited identity. The separate thermal update residual includes all numerical increments, also in the legacy-source comparison.

The cell-centred temperature update uses the half-cell wall flux and compact conductive fluxes in vapour. At a phase crossing lying a fraction $f$ between the last vapour centre and the next liquid centre, it withdraws the latent flux with weights $1-f$ from the penultimate vapour cell and $f$ from the last. This is a conservative transfer over a distance of order $\Delta x$ and leaves the combined heat withdrawal exactly $h_{lv}\Delta x\sum_i M_i$. The resolved temperature probes sit at two and three grid spans upstream and downstream. For a planar front the vapour-side secant samples upstream of the sink transfer. The saturated liquid contributes zero flux under the test assumptions. This discrete sink regularisation and the finite offset in the secants can bias the thermal field, even when the discrete total energy closes. The separately measured sensible and latent terms quantify this distinction.

The option is limited to planar, transversely uniform initial conditions, equal densities and heat capacities, and zero flow and surface tension. The periodic path exposes the probe selector independently and retains its legacy energy update. Neither path adds an outlet or a variable-density expansion constraint. [M2 verification and scope](MILESTONE_2_REPORT.md)
