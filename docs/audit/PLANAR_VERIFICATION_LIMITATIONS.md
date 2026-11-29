# Planar verification limitations register

This register accompanies the [verification summary](PLANAR_STEFAN_VERIFICATION_SUMMARY.md) and the [qualification](PLANAR_VERIFICATION_QUALIFICATION.md). Each entry has exactly one primary class:

| Class | Meaning |
|---|---|
| **Characterized numerical property** | Measured and explained on the tested benchmarks; not a defect, but it bounds claims. |
| **Untested edge case** | Inside the planar scope, but no evidence exists. |
| **Scope restriction** | Deliberately outside what was tested. |
| **Unresolved scientific problem** | Requires new derivation or model work, not only more runs. |
| **Potential future improvement** | A known way to remove a characterized property, not yet derived or verified. |

None of these entries is a resolved defect. The only defect found and repaired during the campaign was the M2 and M3 thermal interface sink. It was replaced by the M4 cut-cell operator on the opt-in path, and its failure remains encoded as a strict xfail on the legacy stencil.

| # | Limitation | Class | Evidence and current status | What would change it |
|---:|---|---|---|---|
| 1 | **First-order instantaneous interface-flux peaks** | Characterized numerical property | The error is $ku''V/3$, exact at $t=0$ for cell averages (M16 C1 and the gate). Peaks are 0.75 Δx W/m² for B0L, with first order in Δx. Integrated quantities are about second order on the tested benchmarks (M16 §5, §8). | Item 15 |
| 2 | **Recurring regrouping errors** | Characterized numerical property | At each mid-cell merge or split the error jumps by up to $|v|q\Delta x/(3\alpha)$, with measured jumps up to 1.26 × that. It decays over tens of steps (e-fold 0.06–0.85 interface-cell diffusion times). There were 13, 27 and 58 switches per phase at N = 32, 64 and 128, with no cumulative drift detected over three cycles (M16 §6, §7). | Item 15; regrouping-consistent redistribution |
| 3 | **Exact-face coupled turning points** | Untested edge case | Exact face contact was verified only with prescribed motion (M14 Stage A). Free coupled turns came within 0.00034 cells (M14) and 0.002 cells (M16) without being forced. They are not physically generic and cannot be forced without prescribing the trajectory. | A separately designed degenerate-case test |
| 4 | **Boundary temperatures evaluated at the start of each step** | Characterized numerical property (not isolated) | The walls are first order in time (explicit Euler). The effect is bundled into the overall errors and was never separated. All runs use $\Delta t\propto\Delta x^2$, which keeps it below the spatial error. | A time-refinement study at fixed Δx |
| 5 | **Slowly converging half-height and logit estimators** | Characterized numerical property | B0L coupled orders were 0.68 (half-height) and 0.56 (logit), against 2.00 for the phase-mass front. The cause is a resolution-independent profile deformation of about $6\times10^{-3}$ in φ, with $\varepsilon=1.5\Delta x$ (M16 §6), and linear interpolation (M12 Stage A). The phase-mass front is the verified position measure. | Width studies; diagnostic only |
| 6 | **Limited wall-forcing families** | Scope restriction | The M15/M16 forward problems use one family: a liquid-wall cosine of amplitude 0.6 K with period 1 s, and a slowly varying solid wall. M13 and M14 use derived traces, and M11 and M12 use similarity traces. | New forced problems with requalified references |
| 7 | **Limited material-property configurations** | Scope restriction | Seven two-phase property sets were run (summary §4). Every case has $k_2/k_1\ge2$ and $\alpha_2/\alpha_1\ge1.33$; **no case has the liquid more conductive or more diffusive than the solid**. The liquid-side $\mathrm{St}_1$ spans 0.40–1.88 and the solid-side 0.18–0.61. Intermediate combinations are interpolations, not evidence. Conductivity changes at fixed α, St and flux data were shown to be an exact invariance (M16 §2), so only the liquid forcing channel was varied. | A ratio-below-1 matrix |
| 8 | **Finite simulation horizons** | Scope restriction | Coupled two-sided runs reach at most 3.1 s (three cycles), and one-sided runs 5 s. The phase-mass rounding drift was measured to 20 s and grows super-linearly (exponent 1.72, M8), with the growth law not derived. Longer behaviour is extrapolated. | Longer monitored runs, or a compensated state update |
| 9 | **No general convergence-order proof** | Unresolved scientific problem | All orders are least-squares slopes on single benchmarks with $\Delta t\propto\Delta x^2$, typically over three resolution levels. The coexistence of first-order peaks with second-order accumulation (summary §6) is explained heuristically, not proven. | Error analysis of the cut-cell scheme with regrouping |
| 10 | **Matched-density restriction** | Scope restriction | Every case has $\rho_1=\rho_2$, so the bulk phases are quiescent and the latent inventory is $Hs$. | See item 13 |
| 11 | **Planar geometry restriction** | Scope restriction | The interface control volume and merging rule are one-dimensional. M1's circle test was a frozen-field closure check only. | [M18 proposal](MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md) |
| 12 | **Sharp cut-cell operator against Roccon's diffuse thermal formulation** | Unresolved scientific problem | The verified thermal operator discretises the sharp Stefan problem. It agrees with Roccon (2025) Eqs. (9)–(12) only through integrated mass and energy identities (M4 derivation; M4 report §8). **The diffuse-interface thermal formulation is not verified.** The legacy closure and the Eq. (11) input remain strict xfails. | Derivation of a diffuse-interface thermal discretisation with its own benchmarks |
| 13 | **Unequal-density expansion and pressure-projection compatibility** | Unresolved scientific problem | The periodic FFT projection removes the zero mode, so it cannot represent a nonzero-mean expansion (closure analysis, Eq. (3)). No outlet-compatible pressure formulation exists. Density-ratio Stefan flow is unverified. | A non-periodic projection and an expansion-compatible boundary condition, then density-ratio benchmarks |
| 14 | **No general 2D or 3D boiling verification** | Scope restriction | `run_2d(mode="heat_flux")` failed Phase 0. `run_3d` heat-flux mode is not implemented. No curved, flowing or 3D phase-change benchmark has passed. | Staged milestones after M18 |
| 15 | **Second-order interface-flux reconstruction** | Potential future improvement | Design only ([proposal](SECOND_ORDER_FLUX_RECONSTRUCTION_PROPOSAL.md)). It would address items 1 and 2, but changes the positivity limit and regrouping redistribution. Not implemented. | A separately approved milestone |
| 16 | **Coupled driver location** | Scope restriction | Two-sided coupling (M11–M16) runs through the audit-harness driver `scripts/heatflux_audit/m11_coupled.py`, `m13_coupled.py` and `m15.py`. It composes production `src/` routines (`TwoSidedStefan1D`, `source_kernel`) with a phase update bitwise equal to `phase_rhs_1d` (M5). It is not exposed as a `src/` solver option. | Promotion to `src/` with its own regression tests |
| 17 | **Single interface width and mobility rule** | Characterized numerical property | All two-sided coupled runs use $\varepsilon=1.5\Delta x$ and a fixed mobility set from the initial speed. Width and mobility sensitivity were characterised only for the one-sided phase-only path (M5, M7, M8). | A width and mobility sweep in the two-sided coupled setting |
| 18 | **Reference solver heuristic warning** | Characterized numerical property | The loosest temporal rung of the B0L ladder (N = 40, `rtol` $10^{-10}$) triggered SciPy finite-difference Jacobian overflow warnings, with 931 Jacobian evaluations. The solve completed, and the adopted uncertainty uses tighter rungs (M16 §1). | An analytic Jacobian, if the reference is extended |

## Provenance note (not a limitation class)

Failed criteria stand as recorded:

- M3 (all criteria)
- M4 first-update rate
- M5 mass and alignment
- M7 A3 and M1
- M8 B-reference

Unexecuted items are the M7 finest grid and the M12 sign change. The M6 re-scoring was post hoc. The README's historical general-path figures (5.7 %, 24 %, −0.97 K) are unreproducible (Phase 0 §5.2). These remain visible in the [summary](PLANAR_STEFAN_VERIFICATION_SUMMARY.md) §2.
