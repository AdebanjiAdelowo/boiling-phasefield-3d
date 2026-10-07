# Scientific Audit — Phase-Field Boiling Prototype

## Verdict
This repository contains several related but scientifically distinct solvers. They must not be collapsed into a single claim of a verified 3D boiling DNS solver.

- Dedicated 1D Stefan solver: **verified for its matched-density one-phase benchmark**.
- 2D prescribed vaporisation bubble benchmark: **supported with refinement evidence**.
- 3D prescribed-rate numerical machinery: **numerically verified in several consistency tests, not physically validated as 3D boiling**.
- General 2D heat-flux pathway: **not verified against the Stefan benchmark**.
- 3D heat-flux boiling pathway: **not implemented**.

## Governing-model choice
A diffuse-interface/phase-field treatment coupled to one-fluid Navier–Stokes and energy equations is a legitimate approach to phase-change flow. That does not make every discrete closure in the prototype verified.

## Dedicated Stefan solver
The Stefan module solves a deliberately narrower problem with non-periodic thermal boundaries, a compact conservative diffusion stencil, a one-sided/probe interface heat flux, and a gradient-shaped mass source. It is compared against a classical similarity solution and has mass/energy diagnostics.

This is strong verification of **that dedicated model path**. It does not validate `run_2d(mode='heat_flux')`.

## General heat-flux closure
The library 2D closure estimates one-sided gradients locally from neighbouring grid values and smears interfacial mass production with `phi(1-phi)/eps`. The repository itself records that this pathway does not reproduce the analytical Stefan benchmark.

Therefore this path is currently **implemented but scientifically unverified**. Results from it should not be presented as validated boiling predictions.

## 3D scope
The 3D code has useful numerical verification: Poisson/projection tests and extruded consistency checks can expose dimensional implementation errors. But the physical heat-flux phase-change pathway is not implemented in 3D, and no experimental/physical 3D boiling validation has been performed.

## Wrong-problem / wrong-method classification
- Phase-field boiling as a research problem: **right problem**.
- Phase-field/one-fluid methodology: **reasonable method**.
- Dedicated Stefan method: **supported for its narrow benchmark**.
- General heat-flux closure: **not established; requires further correction/verification**.
- Calling the repository a fully verified 3D boiling solver: **unsupported**.
- Keeping failed legacy/general-pathway experiments: **valuable diagnostic evidence**.

## Required next work
Before any general heat-flux result is promoted, reproduce a canonical Stefan/phase-change benchmark through the same library path that will be used in 2D/3D, demonstrate refinement, mass/energy consistency, and then add a genuinely multidimensional physical benchmark.

## Final classification
**Scientifically promising prototype with a verified narrow Stefan path and an unresolved general heat-flux pathway.** The unresolved pathway is the highest-priority methodological issue in this repository.
