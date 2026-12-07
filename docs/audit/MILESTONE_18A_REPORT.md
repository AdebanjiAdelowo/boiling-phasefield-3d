# M18a cylindrical two-sided cut-cell operator: isolated prescribed-motion verification

**GO for M18b, subject to approval.** Every Stage A gate and all 27 Stage B cases passed, and refinement was monotone in every configuration. The verified claim is narrow: an **isolated** cylindrical operator, with **prescribed** analytical motion, on an annulus. It was not coupled to a phase field.

## Provenance

M18a started from `0708f3c` on `research/heat-flux-closure` with a clean tree. The baseline suite gave 126 passed and 3 strict expected failures, in 97.83 CPU s. Because the authorization was a short instruction, the scope, criteria and the 500 CPU s budget were set in the [protocol](MILESTONE_18A_PROTOCOL.md). They were committed at `677f1a9` before Stage A, and the evidence followed in the next two commits.

The new operator is the opt-in file [src/radial_stefan.py](../../src/radial_stefan.py). No existing `src/` file and no default changed. [Derivation](MILESTONE_18A_DERIVATION.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_18a.json)

**Development before the freeze.** One defect was found and fixed. The first remap computed sliver-cell shares as a difference of primitives. When the front landed $10^{-16}$ m below a face, cancellation gave a wrong-signed share of $1.9\times10^{-18}$ J ($N=16$ smoke run). Shares now use Gauss–Legendre quadrature of a nonnegative integrand, with the rounding remainder placed on the largest share. This is recorded in the derivation §2.

## Method in brief

- **Log-distance flows.** Heat flows are $F=-k\,\Delta\bar\theta/\Delta\bar\ell$, using area-weighted means of $\ell=\ln r$. They are exact for every steady $\ln r$ profile, and they reduce to the planar operator as $r\to\infty$.
- **Grouping.** Merged interface control volumes ($V\in[\tfrac12,\tfrac32)\Delta r$), as in M4 and M10.
- **Remap.** A mean-preserving $|\ln(r/s)|$ redistribution.
- **Energy.** Signed latent inventory $Hs^2/2$, with an exact per-step energy identity.
- **Positivity.** Checked every step.
- **Reference.** An independently derived two-phase line-source similarity solution, $\theta_j=A_j[E_1(r^2/4\alpha_jt)-E_1(\lambda_j^2)]$, with constant interface flows, closed-form cell inventories and exact wall traces.

## Stage A results

| Gate | Result | Limit |
|---|---|---|
| References RA, RB, RS | Heat-equation residual ≤ 1.2e-6 (relative, finite-difference limited); saturation ≤ 2.2e-16; closed form against quadrature ≤ 3.2e-16; energy balance ≤ 1.1e-16; Stefan jump ≤ 5.6e-17 | see protocol |
| Truncation identity $\hat F-F=-k(\beta M_2+\gamma M_3)/M_1$ (192 cases) | 4.9e-12 relative; steady $\ln r$ exact to 1.6e-14 | 1e-9 and 1e-12 |
| Steady state, 1000 steps | Change 1.6e-17 relative; flows exact to 1.3e-14 | 1e-12 |
| Saturated field under random motion | Exactly 0 | 0 |
| Random signed data, 3000 random-motion steps | Energy identity 2.0e-14 relative; signs preserved | 1e-13 |
| Planar limit ($R_{\text{in}}=10^4$) | Matches `TwoSidedStefan1D` to 1.4e-6 | 1e-4 |
| Step rule against the computed worst positivity limit | At most 0.80 | ≤ 1 |

**Curvature finding (reported, not gated).** On steady $\ln r$ profiles, the naive planar formula $2k\bar\theta/V$ errs by **0.9945–0.99999 × the derived $\kappa V/6$**, up to 2.7 % at $N=32$ and $s=0.25$. The log-distance operator is exact there. This confirms the requirement stated in the M18 proposal.

## Stage B results

The pilot projected 87.4 CPU s and the campaign used 63.45. Errors are maxima over the run: peak flow errors are relative to each exact interface flow, net to $|F_0-F_1|$, and heats to the exact integrals.

| Case | N | Peak inner / outer / net flow error | Max interface-heat error | Wall-heat error | Terminal profile | Max energy residual | Face moves fwd / back | Group switches |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| RA | 32 | 0.592 / 0.688 / 1.873 % | 0.0172 % | 0.0350 % | 0.0615 % | 5.9e-16 | 3 / 0 | 3 / 3 |
| RA | 64 | 0.294 / 0.398 / 0.846 % | 0.0043 % | 0.0087 % | 0.0155 % | 2.0e-15 | 6 / 0 | 6 / 6 |
| RA | 128 | 0.224 / 0.145 / 0.561 % | 0.0011 % | 0.0022 % | 0.0039 % | 1.5e-15 | 12 / 0 | 13 / 13 |
| RB | 32 | 0.701 / 0.538 / 1.931 % | 0.0176 % | 0.0088 % | 0.0367 % | 1.8e-15 | 3 / 0 | 3 / 3 |
| RB | 64 | 0.351 / 0.271 / 0.966 % | 0.0045 % | 0.0022 % | 0.0092 % | 2.6e-15 | 6 / 0 | 6 / 6 |
| RB | 128 | 0.176 / 0.135 / 0.483 % | 0.0010 % | 0.0005 % | 0.0023 % | 5.5e-15 | 12 / 0 | 13 / 13 |
| RS | 32 | 0.483 / 0.678 / 1.246 % | 0.0110 % | 0.0148 % | 0.0364 % | 1.7e-15 | 3 / 0 | 3 / 3 |
| RS | 64 | 0.381 / 0.249 / 0.849 % | 0.0027 % | 0.0037 % | 0.0092 % | 1.4e-15 | 6 / 0 | 7 / 7 |
| RS | 128 | 0.223 / 0.127 / 0.463 % | 0.0007 % | 0.0009 % | 0.0024 % | 4.9e-15 | 13 / 0 | 13 / 13 |

The alignment variants (33, 35, 66, 70, 132, 140) are in the evidence file and pass every criterion.

**Bounds.**

- Phase signs held: the inner phase stays positive and the outer phase negative in melting, and the reverse in RS.
- $\max|\theta|$ stayed inside the envelope: 0.925 against 0.955 (RA), 3.597 against 3.673 (RB) and 1.523 against 1.562 (RS) at $N=128$.
- The minimum positivity margin was 0.20.
- Every case crossed 3–14 faces in the motion direction and none against it.
- The largest flow-error jump at a group switch was 4.2e-3 W/(m·rad) (RB, $N=32$), against a limit of 0.04.

**Refinement.** Least-squares fits use the actual Δr over nine grids. They are benchmark-specific, not demonstrated orders.

| Case | Peak flow error (inner, outer) | Net | Interface heat | Terminal profile |
|---|---|---:|---:|---:|
| RA | 0.98, 1.02 | 1.00 | 2.01 | 2.01 |
| RB | 0.87, 1.17 | 0.87 | 2.01 | 2.01 |
| RS | 0.81, 1.10 | 0.88 | 2.01 | 2.00 |

The pattern matches planar M16: the pointwise flow error is first order, and the accumulated quantities are about second order. It also matches the derived leading term $\dot sVF/(3\alpha)$. The initial flow errors agree with the leading prediction $-\lambda^2F\,M_2/M_1$ to within 2–6 %, for example 4.27e-3 against 4.47e-3 (RA, $N=32$, inner). Because the error depends on $V$, which is set by alignment, $N=64$ and $N=128$ can share the same initial error (RA, 1.613e-3).

## Cost and regressions

| Item | CPU s |
|---|---:|
| Baseline suite | 97.83 |
| Development, smoke runs and diagnostics | 6.92 |
| Stage A | 6.83 |
| Stage B, including pilot | 63.98 |
| New tests and warning check | 2.66 |
| Final suite | 86.51 |
| **Total** | **264.73** of 500 |

The final suite gave **132 passed and 3 strict expected failures**: 126 plus 6 new tests in [tests/test_radial_stefan.py](../../tests/test_radial_stefan.py). The xfail identities are unchanged.

There is **one new warning**, a SciPy `IntegrationWarning`. It comes from the reference-side quadrature in the static-identity check, which requests `epsabs=1e-16`, below what `quad` can certify. The identity still closes to 4.9e-12, so no gate is affected. Stage A was executed with warnings suppressed. The code that produced the frozen evidence was left unchanged.

## Limitations

- **Isolated and prescribed only.** No phase-field coupling, and no interface motion driven by the operator's own flows.
- **Reference family.** One family: monotone $\sqrt t$ similarity motion with constant interface flows. There are no reversals and no wall-forced (non-similarity) data.
- **Geometry.** Cylindrical $m=1$ only. The sphere is untested. Front radii are 0.25–0.70 m, so $\kappa\Delta r\le0.125$ at $N=32$.
- **Parameters.** One material set, $k=(1,2)$ and $C=(2,3)$, and $|H|=4$.
- **Pointwise flow error.** It remains first order, as planar.
- **Scope.** General Cartesian curved cut cells, unequal densities and 3D are out of scope.

## Recommendation for M18b

**GO**, subject to approval, for an **independent forward radial reference**. This would be a front-fixed Chebyshev–Radau solver in $r$ carrying the metric terms, implemented separately from `src/`. It would be qualified by recovering the line-source solutions and by spatial and temporal ladders. It would then be used to compare the isolated operator under wall-forced, non-similarity motion, including at least one reversal.

Phase-field coupling in radial coordinates should follow as M18c. Its first stage should test phase-only transport with an exact rate, checking for a possible discrete curvature-induced bias.
