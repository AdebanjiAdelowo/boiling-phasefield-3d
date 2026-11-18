# Phase-field continuation: Phase 0 baseline audit

Date: 2026-11-18. Branch `research/heat-flux-closure`, created from `main` at `f04b458`
(identical to `origin/main`). No file under `src/`, `tests/` or `examples/` was modified for
this audit. The only additions are this document, a lockfile, and the diagnostic scripts in
`scripts/heatflux_audit/` with their JSON outputs.

Labels used throughout: **[Observed]** a result measured in this audit, with the script that
produced it; **[Derived]** a mathematical argument; **[Hypothesis]** not yet tested;
**[Historical]** a figure carried from earlier work, with its provenance.

---

## 1. Repository and environment state

| Item | State |
|---|---|
| HEAD | `f04b458` (main = origin/main); work branch `research/heat-flux-closure` |
| Working tree | clean apart from an untracked `.DS_Store` (left alone) |
| Other local refs | `backup/pre-sync-20261023-162539` (`f7d1c54`, README/CI differences only); a broken duplicate ref `refs/heads/main 2` (iCloud conflict copy; makes `git log --all` fail; not touched) |
| Unmerged remote branches | `origin/audit/scientific-audit` (3 commits, docs only: `docs/scientific_audit.md`, `HANDOFF_VERIFICATION.md`; conclusions consistent with this audit); `origin/ci/scientific-validation` (CI workflow, already merged via #2) |
| Environment | project-local `.venv` (uv, Python 3.12.2, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, pytest 9.2.0), pinned in `requirements-lock.txt`. CI uses Python 3.11 with unpinned `requirements.txt` |
| Hardware | Apple Silicon (arm64) Mac, shared with other sessions; load average 22 to 62 during this audit, so wall-clock times are not meaningful |

### Baseline tests [Observed]

`python -m pytest tests -q`: **45 passed, 0 failed, 0 skipped** (234 s wall, 86 s CPU under heavy
external load). This matches the README's "45 passed".

---

## 2. Three distinct numerical models

The repository contains three models that share some code but are not interchangeable.
Evidence for one does not carry over to another.

| Model | Entry point | Boundary conditions | Status |
|---|---|---|---|
| A. Prescribed-rate one-fluid solver | `run_2d` / `run_3d`, `mode='prescribed'` | fully periodic | 2-D bubble growth: error decreases under refinement (10.4, 2.8, 1.0 %), no order claimed. 3-D: Poisson/projection manufactured solutions, phase-mass identity, 2-D/3-D extruded consistency. Not physical validation |
| B. Dedicated 1-D Stefan solver | `src/stefan1d.py::run_stefan_1d` | wall (Dirichlet `T_wall`) + outlet (`T_sat`), zero AC flux at both ends | Verified against the similarity solution, first order, 0.079 % at Δx = 0.125 mm; budgets close to round-off. Matched densities only |
| C. General heat-flux solver | `run_2d`, `mode='heat_flux'` | fully periodic, no wall condition | **Not verified.** No test exercises it. 3-D heat-flux raises `NotImplementedError` |

---

## 3. Governing equations against the implementation (model C)

Equation numbers (R.n) refer to Roccon (2025) as transcribed in
`docs/Phase_Field_Boiling_Solver_Technical_Documentation.md`. The primary paper was not
re-consulted in this audit (the earlier documentation records that it could not be accessed
either). Every statement below about "what Roccon does" is therefore second-hand and must be
checked against the paper before Phase 3 changes are finalised.

| Term | Intended (R.n) | Implemented in model C | Assessment |
|---|---|---|---|
| Allen-Cahn | (R.1) ∂φ/∂t + ∇·(uφ) = ∇·[γ(ε∇φ − φ(1−φ)n)] + ṁ‴/ρᵥ | `ac_rhs_2d`: nested central differences D₁(J(D₁φ)), explicit Euler, then `clip(0,1)` | Conservative to round-off without source (tested). The nested operator pins a front at large γ when combined with the φ(1−φ)/ε source (documented for model B's diagnosis; test `test_legacy_nested_operator_with_equilibrium_source_pins_front_at_large_gamma`) |
| Mobility γ | velocity scale of order \|u\|max (Mirjalili et al. 2020) | `SimParams` default `max(mdot_surf/ρᵥ, 1e-3 Δx/Δt)` = **0.1 m/s** in heat-flux mode, inherited from a prescribed-mode parameter | 320 to 1000 × the Stefan front speed (3.1e-4 m/s at t = 24.7 s, 9.7e-5 m/s at t = 250 s) [Derived] |
| ṁ‴ kernel | (R.2) ṁ‴ = ṁ\|∇φ\| ≈ ṁφ(1−φ)/ε | φ(1−φ)/ε | Equal to \|∇φ\| only for the equilibrium profile; known to be refinement-unstable in model B (leave-one-out: 5.5, 24, 30 % at N = 200, 400, 800) [Historical, docs §11.2] |
| Surface rate ṁ | (R.12) ṁ = (kᵥ∇Tᵥ − kₗ∇Tₗ)·n / h_lv, gradients at probe points x_Γ ± Δn | `mdot_from_heatflux_2d`: φ-masked one-sided differences at every grid node, dotted with n = ∇φ/\|∇φ\| | **Inconsistent with (R.2); see §5.1.** Under-produces vapour by the factor Δx/(4ε) [Observed + Derived] |
| Energy | (R.9) ∂T/∂t + ∇·(uT) = ∇·(α∇T) + Sₜ | non-conservative −u·∇T; nested D₁(αD₁T); explicit Euler; T := T_sat where φⁿ⁺¹ < 0.5 | The nested operator has a 2Δx null mode (sawtooth); shown defective in isolation for model B [Historical, docs §11.2] |
| Latent source Sₜ | (R.11) −(h_lv/Cₚ)(∂φ/∂t + ∇·(uφ)); Roccon states it "can be neglected" under the saturation assumption | −(h_lv/Cₚ) × `ac_rhs_2d(…, mdot=0)` = −(h_lv/Cₚ)(∇·J − ∇·(uφ)) | Neither (R.11) nor its omission (documented Defect 4). With h_lv/Cₚ = 50 K (Stefan) or 534 K (water), the sharpening flux divergence becomes a spurious heat source/sink in the vapour half of the layer |
| Mass/pressure | (R.3) ∇·(ρu) = ṁ‴(1 − ρᵥ/ρₗ); (R.18) constant-coefficient Poisson | FFT Poisson, periodic; k = 0 mode set to zero | Exact for ρᵥ = ρₗ (no flow). For ρᵥ ≠ ρₗ with net phase change the mean of the source is silently removed, i.e. a uniform volumetric sink is added (already noted in `tests/test_verification_3d.py`) |
| Momentum | (R.4) conservative form | non-conservative advection; ∇uᵀ viscous part dropped (both 2-D and 3-D) | Documented Defects 2 and 3; inactive for matched-density Stefan |
| Boundaries | Stefan: wall Dirichlet T_wall, outlet | `np.roll` everywhere; no wall condition at all in `run_2d` | The extruded run is **a different boundary-value problem**: hot vapour at x = 0 is adjacent (through the wrap) to liquid at x = L, and nothing holds T_wall |
| Safeguards | none | `clip(φ, 0, 1)` (not mass-conserving when active); velocity clamp at Lx/Δt (inert, Defect 6) | Clipped mass is not reported by `run_2d` |
| Time stepping | explicit Euler, AC → energy → NS (R. §2.5) | same; ṁ uses φⁿ, Tⁿ; energy uses αⁿ | First order; ṁ lag documented |

Stability numbers for the extruded Stefan case (Δx = 1 mm, Δt = 5e-4 s, ε = 1.5 mm) [Derived]:
α Δt/Δx² = 0.0125; γεΔt/Δx² = 0.075 at γ = 0.1 m/s. Neither explicit limit is close, so the
failure is not a time-step instability.

---

## 4. Verification coverage

| Test file | What it checks | Model |
|---|---|---|
| `test_poisson_manufactured.py` | FFT Poisson inverts the discrete Laplacian; 2nd order (2-D) | A, C |
| `test_verification_3d.py` | 3-D Poisson/projection orders; phase-mass identity; sphere volume consistency | A (3-D) |
| `test_consistency_2d_3d.py` | z/y/x-extruded 3-D runs reproduce 2-D runs | A |
| `test_mass_conservation.py` | AC RHS conserves mass without source | A, C (AC only) |
| `test_bubble_convergence.py` | error decreases N = 32 → 64; golden values | A |
| `test_stefan_1d.py` | reference solution; discrete identities; front-speed tests; coupled convergence, budgets, other St | B |
| `test_stefan_known_failure.py` | legacy inline 1-D scheme still fails (> 15 %) | legacy inline scheme (neither B nor C) |

**Gap.** No test calls `mdot_from_heatflux_2d`, `energy_rhs_2d/3d`, or `run_2d(mode='heat_flux')`.
`energy_rhs_3d` is unreachable (Defect 7).

---

## 5. Phase 0 diagnostics

### 5.1 D1: closure consistency on exact fields (`scripts/heatflux_audit/closure_unit.py`)

The library closure was evaluated on the exact similarity temperature and the equilibrium tanh
profile placed at the exact front (16 sub-cell offsets), with no time stepping. The quantity
reported is ∫ṁ‴ dx / (ρᵥ dδ/dt), which must equal 1. The integral excludes the periodic wrap.

[Observed] (ε = 1.5 Δx, t ≈ 30 s; `results/closure_unit.json`)

| N | Δx [mm] | library kernel φ(1−φ)/ε | same ṁ with \|∇φ\| kernel |
|---|---|---|---|
| 50 | 4.0 | 0.174 [0.172, 0.176] | 0.168 |
| 100 | 2.0 | 0.172 [0.170, 0.175] | 0.166 |
| 200 | 1.0 | 0.169 [0.167, 0.172] | 0.163 |
| 400 | 0.5 | 0.166 [0.165, 0.169] | 0.161 |
| 800 | 0.25 | 0.165 [0.164, 0.168] | 0.160 |

Interface-thickness sweep at N = 400:

| ε/Δx | 1.0 | 1.5 | 2.0 | 3.0 | 4.0 |
|---|---|---|---|---|---|
| measured ratio | 0.243 | 0.166 | 0.126 | 0.085 | 0.065 |
| Δx/(4ε) | 0.250 | 0.167 | 0.125 | 0.083 | 0.063 |

[Derived] Why. Along the interface normal, the φ-masked one-sided differences give
∇Tᵥ·n ≠ ∇Tₗ·n only at the one or two nodes adjacent to the gradient kink at the front. Elsewhere
the two one-sided stencils sample the same smooth profile and nearly cancel. Summed over those
nodes, the "surface rate" returned by the closure equals the exact ṁ. In other words, it is already a
discrete delta function of weight ṁ, not a field equal to ṁ across the layer. Multiplying it by a
second delta function, φ(1−φ)/ε ≤ 1/(4ε), and integrating gives ∫ṁ‴ dx ≈ ṁ · Δx · 1/(4ε) =
ṁ Δx/(4ε). The measured ratios follow this law to within 3 % over a fourfold change in ε/Δx.
Changing the kernel to \|∇φ\| does not help (0.16), so the defect is in how ṁ is represented,
not only in the kernel.

**Consequence.** With ε/Δx fixed, the coupled general solver receives about one sixth of the
correct vaporisation rate at every resolution. Refinement cannot repair it, and the error grows as
ε/Δx grows. This is a discrete consistency (dimensional) defect, not a truncation error.

Also observed: on exact fields, the wrap at x = 0/L produces a spurious negative (condensation)
contribution when the front is within a few ε of the wrap (−0.18 of the true rate at N = 50,
−0.02 at N = 100). It is negligible at N ≥ 200 on exact fields. In the coupled run the wall
temperature is not held, so this region evolves (§5.2).

### 5.2 D2: the extruded Stefan run through `run_2d(mode='heat_flux')` (`scripts/heatflux_audit/extruded_stefan.py`)

**Provenance of the historical figures.** The README's "5.7 % at t = 28 s, 24 % at t = 40 s, T
undershoot to −0.97 K" was introduced in commit `affaf42` as prose. No script was committed. The
grid is inferred: the dedicated-solver comparison figures quoted beside it (0.42 %, 0.76 %) are
reproduced only at Δx = 1 mm (0.416 %, 0.756 %; Δx = 0.5 mm gives 0.27 %, 0.41 %, and
Δx = 2 mm gives 0.41 %, 1.28 %). The reconstruction therefore uses N = 200, L = 0.2 m, Ny = 4,
Δt = 5e-4 s, t₀ = 24.7 s, SimParams defaults.

[Observed] (`results/extruded_stefan.json`; one change at a time, applied by patching the
`src.solver` namespace, so `src/` is untouched. "Crossings" counts φ = 0.5 crossings on a row; a
clean front has 1. "Mass error" uses ∫φ dx over x < L/2.)

| Case | err at 28 s | err at 40 s | err at 60 s | mass err at 60 s | crossings at 60 s | min T [K] | T(x=0) at 60 s |
|---|---|---|---|---|---|---|---|
| baseline (committed code, γ = 0.1) | −25.5 % | +23.7 % | +1.0 % | +97 % | 51 | **−39.0** | −7.1 |
| Sₜ removed | −12.2 % | −25.6 % | +29.6 % | +119 % | 32 | 0.000 | 0.000 |
| T_wall held on column 0 | −40.3 % | +49.1 % | +21.8 % | +89 % | 54 | −42.2 | 10 |
| γ = 3e-4 m/s (front-speed scale) | −7.1 % | −21.0 % | −35.6 % | −38 % | **1** | −0.03 | 0.001 |
| closure × 6 (= 4ε/Δx; diagnostic scaling only) | −5.3 % | −1.4 % | −0.8 % | +93 % | 85 | −23.1 | 0.000 |
| Sₜ removed + wall | −30.1 % | −42.7 % | +29.7 % | +102 % | 32 | 0.000 | 10 |
| Sₜ removed + wall + γ = 3e-4 | −4.8 % | −21.9 % | −37.3 % | −49 % | 9 | 0.000 | 10 |
| … + closure × 6 | −1.3 % | −19.7 % | −35.6 % | −47 % | 9 | 0.000 | 10 |

Reading, case by case:

1. **The historical figures are not reproduced.** The best reconstruction gives −25.5 % / +23.7 % /
   min T −39 K against the recorded 5.7 % / 24 % / −0.97 K. The original configuration is unknown,
   so those three numbers should be treated as unreproducible, not as the current state.
2. **At γ = 0.1 m/s the interface disintegrates.** Every γ = 0.1 case has 32 to 85 φ = 0.5
   crossings and +90 to +180 % spurious vapour. The "nearest-crossing error" is meaningless
   there, including the deceptively small −0.8 % of `closure × 6`, which has 85 crossings and +93 %
   mass error. With γ at the front-speed scale, the front stays single and clean (1 crossing).
3. **Sₜ is the source of the temperature undershoot.** Removing it changes min T from −39 K to
   exactly 0 (T_sat) in every case, and nothing else in the solver produces T < T_sat beyond −0.03 K.
4. **The extruded set-up is not the Stefan boundary-value problem.** Without a wall condition, the
   temperature at x = 0 decays to T_sat (0.37 K at 28 s, 0.001 K at 60 s): the problem has no heat
   source, so the front *must* stall, as it does (15.1 to 15.3 mm, δ₀ = 15.2 mm, with γ = 3e-4).
   Holding T_wall on column 0 of a periodic grid instead puts the hot wall directly against the
   T_sat liquid at x = L through the wrap. That creates a second, spurious interface (3 to 9 crossings)
   and a vapour-mass deficit (−47 % to −49 %). Neither variant is the benchmark problem.
5. **The closure deficit is real but cannot be judged in this set-up.** Scaling the closure by 4ε/Δx
   improves the early front (−4.8 % to −1.3 % at 28 s) but cannot overcome the boundary
   defect after that. Its effect on a correct boundary-value problem is untested.

Conclusion: the general-path failure has at least four independent causes (closure consistency,
mobility default, spurious Sₜ, boundary-value problem). Each is confirmed by a single-change experiment,
and any one of them alone is enough to fail the benchmark. No single fix should be expected to pass it.

---

## 6. Confirmed limitations (as of this baseline)

Confirmed in this audit (§5) or by committed tests:

1. `mdot_from_heatflux_2d` delivers Δx/(4ε) ≈ 1/6 of the correct vaporisation rate on exact
   fields, at every resolution (D1). Non-convergent by construction.
2. The heat-flux-mode γ default (0.1 m/s, inherited from `mdot_surf`) disintegrates the interface in
   the coupled general solver (D2).
3. The implemented Sₜ is neither Roccon (R.11) nor its omission, and produces T undershoots of
   order 40 K in the extruded Stefan problem (D2).
4. `run_2d` cannot pose the wall-bounded Stefan problem. It has no wall condition, and imposing one
   on a periodic grid creates a spurious hot interface at the wrap (D2).
5. No test exercises any part of the heat-flux path; `energy_rhs_3d` is unreachable.
6. Periodic FFT Poisson discards the mean of the phase-change mass source when ρᵥ ≠ ρₗ (a net
   uniform sink). Irrelevant to matched-density Stefan; relevant to any density-ratio benchmark
   and possibly to the 2-D bubble slope deficit (not quantified).
7. `run_2d` clips φ without reporting the clipped mass.
8. The historical extruded-run figures are unreproducible from the repository.

Carried from earlier documentation, not re-measured here: the nested energy stencil's 2Δx null
mode and the refinement instability of the φ(1−φ)/ε kernel (both established for the 1-D model,
docs §11.2). The non-conservative momentum and energy advection, and the missing ∇uᵀ viscous term,
are inactive in matched-density Stefan.

---

## 7. Ranked hypotheses for the heat-flux failure

Ranked by the strength of the evidence that each one causes the general-path failure and must be fixed before
the benchmark can pass.

| Rank | Cause | Evidence | Status |
|---|---|---|---|
| 1 | **Closure representation**: the φ-masked one-sided closure yields a node-localised surface rate that, multiplied by a second delta kernel, under-produces vapour by Δx/(4ε) | D1, exact fields, matches the derived law within 3 % over ε/Δx = 1 to 4 and N = 50 to 800 | Confirmed (unit level) |
| 2 | **Boundary-value problem**: `run_2d` is fully periodic and has no wall; the extruded test is a different problem | D2: T(0) decays to T_sat without the wall; spurious wrap interface with it | Confirmed |
| 3 | **Mobility default**: γ = 0.1 m/s in heat-flux mode, ~300 to 1000 × the front speed, combined with the nested AC operator and φ(1−φ)/ε kernel | D2: 32 to 85 crossings at γ = 0.1; 1 at γ = 3e-4. Consistent with the pinning test for model B | Confirmed (coupled); the rule for choosing γ is still open |
| 4 | **Spurious Sₜ** | D2: undershoot −39 K, 0 when removed | Confirmed |
| 5 | **φ(1−φ)/ε kernel** (vs \|∇φ\|): refinement-unstable layer width | Model B leave-one-out (historical); not yet isolated in model C | Hypothesis for model C |
| 6 | **Nested energy stencil** D₁(αD₁T): 2Δx null mode | Model B isolation (historical); not yet isolated in model C | Hypothesis for model C |
| 7 | Orientation-dependent per-axis one-sided selection in genuinely 2-D fronts | Code inspection only; the extruded test cannot see it | Hypothesis |

Ranks 1 to 4 are independently sufficient to fail the benchmark. Ranks 5 and 6 should be expected
to surface once 1 to 4 are fixed, as they did in model B.

---

## 8. Discrepancies between the task brief, the documentation and the code

* The brief says the README reports 45 passing tests; confirmed (45 passed).
* The technical documentation (Defect 5 and Limitations §12.1) still says `examples/stefan_1d.py`
  inlines its own closure. It no longer does: it calls `src/stefan1d.py`. The inline scheme now
  survives only in `tests/test_stefan_known_failure.py`.
* The documentation's Defect 5 "interim fix applied" paragraph presents the φ-masked one-sided
  closure as reducing "exactly" to the correct one-sided formula in the Stefan limit. That is true
  of the summed nodal values but not of the vaporisation rate actually delivered to the
  Allen-Cahn equation, which is short by Δx/(4ε) (§5.1).
* `examples/stefan_1d.py --refine` runs N = 50 to 400 on L = 0.2 m (Δx = 4 to 0.5 mm). The README's
  headline 0.079 % at Δx = 0.125 mm comes from the diagnosis harness on L = 0.1 m (N = 800) and is
  not reproducible from the example's `--refine` option. Consistent, but the reproduction path for
  the headline number should be stated explicitly.
* The historical extruded-run figures have no committed script (§5.2); they are reconstructed here.
* The primary paper was not consulted in this audit. The (R.n) equations are as transcribed in
  the repository documentation.

---

## 9. Qualification

**DO NOT HEADLINE YET.** The central claim of the project (a heat-flux-driven phase-field
boiling solver) rests on model C, which has a demonstrated consistency defect in its
vaporisation closure and no passing benchmark. Verified components (models A and B) are
genuine but do not support that claim.

---

## 10. Proposed numerical experiments (Phase 1 and 2, not started)

All experiments are CPU-only NumPy and deterministic. Error definitions: relative φ = 0.5 front error,
mass-based front error, crossing count, clipped mass, and discrete mass and energy budget residuals.

| ID | Experiment | Question answered |
|---|---|---|
| E1 | **Mirrored-periodic Stefan problem.** Domain [−L, L], vapour slab \|x\| < δ, liquid outside, T_wall held at the interior node x = 0. By symmetry this is exactly the wall-bounded problem, and the periodic wrap lies in the T_sat liquid far field. First check it against model B with model B's own operators | Can the periodic `run_2d` pose the benchmark at all? (cause 2) |
| E2 | **Closure unit tests** for a probe-based closure: signed distance ψ = ε ln(φ/(1−φ)), foot point x − ψn, probes at ±h n, bilinear interpolation, ṁ extended as a field across the layer, \|∇φ\| kernel. Cases: planar fronts at 0°, 30° and 45°, and a circular front with an exact harmonic temperature. Report the integral ratio and its refinement | Does the corrected closure converge to (R.12), independently of orientation? (causes 1 and 7) |
| E3 | **Coupled mirrored Stefan through `run_2d`** with each corrected component switchable (closure, kernel, Sₜ omitted, γ = c·ṁ/ρᵥ, compact energy stencil); leave-one-out as for model B | Which components are necessary for the general path? (causes 1 to 6) |
| E4 | Refinement N = 100 to 800 (Ny = 4), Δt halving, ε/Δx = 1 to 4, γ sensitivity (c = 0.5 to 4) | Convergence order and parameter sensitivity, with at least four resolutions |
| E5 | Oblique planar Stefan front (rotated 30° in a 2-D box) | First genuinely 2-D check of the heat-flux path |
| E6 | Budget instrumentation in `run_2d` (clipped mass, wall heat, clamp removal) | Distinguish numerical error from model discrepancy |

## 11. Estimated computational cost

Measured at 1.3 ms CPU per `run_2d` step at N = 200 × 4 under heavy external load (an unloaded estimate
is lower but was not measured).

| Experiment | Size | Estimate |
|---|---|---|
| E1, E2 | 1-D or short runs; exact-field evaluations | minutes |
| E3 | ~10 coupled runs, N = 200, t = 24.7 → 100 s (150 k steps) | ~3 to 4 CPU-hours under current load |
| E4 | N = 100 to 800 to t = 100 s, plus Δt and ε sweeps | ~5 to 8 CPU-hours; can run overnight, single core |
| E5 | 2-D, e.g. 200 × 200 | ~50 × per-step cost of E3; restrict to short windows or coarse grids. Estimate before running |

No GPU, no downloads, and memory is negligible (arrays under 10 MB).

## 12. Recommended first implementation milestone

**M1: correct problem, correct closure, unit level only.**

1. Add E1: the mirrored-periodic Stefan harness for `run_2d`, verified against model B with
   model B's operators (no change to `run_2d` defaults).
2. Add strict-xfail regression tests that encode the defects found here: closure integral ratio
   → 1; no T < T_sat from Sₜ. They flip to passing as each defect is fixed.
3. Implement the probe-based closure with the \|∇φ\| kernel as a new, opt-in function, leaving
   `mdot_from_heatflux_2d` and the prescribed path bit-identical (golden test). Verify it with E2.
4. Make the Sₜ treatment explicit (omitted under the saturation assumption, with the R.11
   transcription checked against the primary paper).

Coupled claims (E3, E4) belong to M2. The γ rule (tied to the run-time interface speed with the
Mirjalili bound) is chosen in M2 from evidence, not tuned to the benchmark.

**Prerequisite:** access to Roccon (2025) to confirm (R.11), (R.12) and the probe details (§2.4).
The repository's transcription is second-hand.
