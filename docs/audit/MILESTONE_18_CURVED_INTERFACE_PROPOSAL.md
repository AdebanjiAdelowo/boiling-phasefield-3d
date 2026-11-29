# M18 proposal: from planar to curved Stefan interfaces

**Status: proposal for discussion, not authorization.** No curved-interface code exists, and none was written in M17. Literature solutions named below are candidates. Each must be derived and verified in the milestone that uses it before it is trusted.

## 1. Two different targets

| | Radial-symmetry benchmark | General Cartesian curved interface |
|---|---|---|
| Geometry | 1D in $r$: an annulus $R_{\text{in}}\le r\le R_{\text{out}}$, front at $r=s(t)$ | A circle or surface cutting a 2D or 3D Cartesian grid |
| New ingredients | Metric weights $r^m$ ($m=1$ cylinder, $m=2$ sphere), interface area $s^m$, curvature $m/s$ | Cut-cell volume and face fractions, interface normal and area reconstruction, anisotropic grid effects, topology of cut regions |
| What it tests | Geometric conservation, curvature-induced reconstruction error, and latent accounting with a changing interface area | Everything in the left column, plus geometric reconstruction error and orientation dependence |
| Reference | Analytical, manufactured and independent 1D forward solutions | Requires the radial results first, then multi-dimensional manufactured solutions |

**Recommendation.** The first step is the radial benchmark only. Its successes do **not** verify a Cartesian curved-interface implementation. They isolate the geometric terms in a setting where the planar M4/M10 machinery and the M15 reference style transfer directly.

## 2. Continuous problem (matched density, no flow)

For phase $j$ with constant $k_j$, $C_j$ and $\alpha_j=k_j/C_j$:
$$
C_jT_{j,t}=\frac{k_j}{r^m}\,\partial_r\!\big(r^mT_{j,r}\big),\qquad T_1(s^-)=T_2(s^+)=T_{\text{sat}},\qquad H\,\dot s=q_1-q_2,\quad q_j=-k_jT_{j,r}.
$$
This keeps the planar convention: phase 1 is inside and has the higher enthalpy, and fluxes point along $+r$.

**Interface temperature.** $T_\Gamma=T_{\text{sat}}$ is kept. Curvature undercooling (Gibbs–Thomson, $T_\Gamma=T_{\text{sat}}(1-\sigma\kappa/(\rho L))$) is deliberately excluded in the first step, because there is no surface tension. It would be a separate physical extension.

**Energy.** Per unit solid-angle measure,
$$
\frac{d}{dt}\Big[\int_{R_{\text{in}}}^{R_{\text{out}}}C\,(T-T_{\text{sat}})\,r^m\,dr+\frac{H\,s^{m+1}}{m+1}\Big]=R_{\text{in}}^m\,q(R_{\text{in}})-R_{\text{out}}^m\,q(R_{\text{out}}).
$$
The moving-boundary terms vanish at saturation, as in the planar case. The latent inventory is $H\,s^{m+1}/(m+1)$. Its rate is $H s^m\dot s=s^m(q_1-q_2)$, so the interface area $s^m$ weights the Stefan balance.

## 3. Discrete requirements (each needs a derivation)

1. **Geometric control-volume measures.** Cell volumes are $\big(r_{i+1}^{m+1}-r_i^{m+1}\big)/(m+1)$ and face areas are $r^m$. The cut interface control volume is $\int_{r_j}^{s}r^m\,dr$, computed exactly rather than as $s^mV$.
2. **Signed normal heat flux.** The radial flux $q=-kT_r$ is normal to the interface by symmetry, so the sign rules of M10 carry over.
3. **Reconstruction consistent with curvature.** Apply the planar formula $q_G=2k\bar u/V$ to a *steady* radial profile, for example $u=g\,s\ln(r/s)$ for $m=1$. It is no longer exact. Expanding about the front with $\rho=r-s$ gives $u''=-mg/s$, and the metric weight shifts the centroid by $O(\kappa V^2)$. Together they give a first-order error proportional to $\kappa\,V\,q$ **even at steady state**.

   The radial operator must therefore be built to be exact for the steady radial solutions ($\ln r$ for $m=1$, $1/r$ for $m=2$), just as the planar operator is exact for linear profiles. This is the curved analogue of the M16 truncation identity. It must be derived as a static identity before any time stepping.
4. **Conservative latent accounting and geometric conservation.** When the front moves from $s$ to $s'$:
   - the latent change must be $H\big(s'^{m+1}-s^{m+1}\big)/(m+1)$
   - the remap of the interface-control-volume energy must use exact $r^m$ integrals

   Required tests:
   - a uniform saturated field stays exactly saturated under arbitrary prescribed motion
   - the per-step identity "sensible + latent = net wall heat (+ prescribed-motion impulse)" holds to round-off
5. **Thin cut cells.** Keep a merging threshold. Re-derive the positivity step limit with the radial volume-to-area ratio, which differs on the inner and outer sides of the front and depends on $s/\Delta r$.
6. **Grid alignment.** Reuse the M14–M16 face-distance and topology diagnostics in $r$. Avoid the axis by keeping $R_{\text{in}}\ge$ several $\Delta r$.
7. **Curvature-related discretization error.** Report the error against $\kappa\Delta r=m\Delta r/s$, as well as against $\Delta r$. Include fronts at several radii, so that curvature and resolution are not confounded.

## 4. Independent references

| Type | Candidate | Role | Prerequisite |
|---|---|---|---|
| Manufactured (static) | Two-phase steady radial profiles $A_j\ln r+B_j$ ($m=1$) or $A_j/r+B_j$ ($m=2$), plus polynomial perturbations | Reconstruction identity and exactness for steady states, as in M16 C1 | Closed form; trivially verified |
| Manufactured (dynamic) | Prescribed $s(t)$ with the moving-coordinate Cauchy series of M13/M14, adapted to the radial operator | Exact unforced solutions with derived wall traces (inverse construction) | Convergence of the radial series must be shown, learning from the [M14 review](MILESTONE_14_INDEPENDENT_REVIEW.md) |
| Analytical | Radially symmetric similarity solutions for diffusion-controlled phase growth from a line or point nucleus. The temperature is an exponential-integral function of $r^2/(4\alpha t)$ (cylinder) and an erfc-type function (sphere), for example Frank (1950); Carslaw and Jaeger (1959), Ch. XI | Like M11: positive-age start in an annulus with exact traces | Derive and verify the two-phase forms independently; the citations are not yet checked |
| Forward numerical | Radial front-fixing Chebyshev–Radau solver: $\xi=(r-R_{\text{in}})/(s-R_{\text{in}})$ and $\eta=(r-s)/(R_{\text{out}}-s)$, carrying the metric terms. Implemented independently of the cut-cell code, like M15 | Wall-forced repeated reversals, as M16 | Recovery of the manufactured and analytical solutions above, and spatial and temporal ladders |

## 5. Phase-field considerations (later stages)

- **Radial conservative Allen–Cahn.** It takes the form $\phi_t+r^{-m}\partial_r(r^mJ)=S$. The planar equilibrium logistic gives $J=0$ pointwise, so it is also a continuum equilibrium in $r$. The **discrete** face-area weighting is not guaranteed to preserve this, so a curvature-induced phase-transport bias is possible.
- **Order of testing.** Test this with an exact rate and no thermal coupling first, as M5 did for the planar lag.
- **Mass-equivalent front.** The phase-mass front becomes $s_V=\big[(m+1)\int\phi\,r^mdr+R_{\text{in}}^{m+1}\big]^{1/(m+1)}$.

## 6. Recommended smallest independently verifiable first step (M18a)

The first step is a **cylindrical ($m=1$) two-sided cut-cell thermal operator on an annulus, isolated, with prescribed motion only**. It has no phase field, no coupling and no sphere.

1. **Derivation.** Radial measures, a reconstruction exact for steady $\ln r$ profiles, the exact-volume remap, the latent identity, and the radial positivity limit.
2. **Static identity.** A manufactured identity in the style of M16 C1. Exact for steady profiles, with a derived leading error term in $\kappa$ and $\Delta r$.
3. **Geometric conservation.** A saturated field remains saturated under arbitrary motion, and the energy identity holds to round-off.
4. **Prescribed motion.** Against one analytical or inversely constructed radial solution, at fronts with two or more different $\kappa\Delta r$, three resolutions and three alignments.
5. **Gates.** Preregistered thresholds and budget in the style of M15 and M16.

The forward radial reference and coupling would be M18b and M18c, and the spherical case M18d. General Cartesian curved cut cells would come after those, in separately approved milestones. The planar operator, defaults and evidence would stay unchanged throughout.

## 7. Risks to state up front

- A reconstruction exact for $\ln r$ may not be exact for linear profiles. The planar limit as $s\to\infty$ must be recovered, which is the regression link to M4–M16.
- Thin cut cells near small radii can make the step limit restrictive, so the inner radius sets the cost.
- Literature similarity solutions are often one-phase or semi-infinite. A finite annulus with exact traces needs the same care as the M11 outlet trace.
