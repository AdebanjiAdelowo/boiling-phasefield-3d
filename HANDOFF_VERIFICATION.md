# Handoff: phase-field boiling verification

## Current scientific status
The project is a development/verification prototype, not yet a validated production 3D boiling DNS solver. The dedicated 1D Stefan path is the strongest physical verification. The prescribed-rate 3D path has numerical consistency checks. The general 2D heat-flux path is not physically verified, and 3D heat-flux is not implemented.

Known evidence: the dedicated matched-density Stefan solver shows first-order convergence and about 0.079% interface error at dx=0.125 mm, t=250 s. Prescribed-rate bubble refinement improves final-radius error from about 10.4% to 2.8% to 1.0% for N=32,64,128; do not claim an order that is not reproduced. The general heat-flux run does not reproduce the analytical Stefan benchmark and has shown temperature undershoot. Historical diagnosis found several interacting issues; do not attribute failure to one cause without proof.

## Local work
1. Run the complete tests and preserve known-failure tests as such.
2. Reproduce the dedicated 1D Stefan convergence/budget evidence.
3. Trace the general heat-flux energy/phase-change source term term-by-term against the intended equations, including latent heat, phase interpolation, dimensions, signs and boundary closure.
4. Build the smallest 1D/2D manufactured or Stefan-type test that exercises the *general* heat-flux closure rather than the dedicated Stefan solver.
5. Separate discretization error, boundary treatment, constitutive/model error and implementation error.
6. Only after the general closure is verified should a 3D heat-flux implementation be attempted.
7. Regenerate README/results only from verified reruns. Do not convert prescribed-rate numerical verification into a claim of physical boiling validation.

## Claude prompt
Continue the rigorous scientific audit of this repository. Read this handoff, the scientific-audit document, README, Stefan solver/diagnosis files, heat-flux implementation, and all verification tests first. Run existing tests. Treat the dedicated 1D Stefan solver, general 2D heat-flux solver, and prescribed-rate 3D solver as distinct numerical models. Derive the implemented general heat-flux equations term-by-term and check dimensions/signs/latent-heat coupling against the intended formulation. Design the smallest verification that exercises the same production heat-flux closure. Do not hide the current failure, do not claim 3D physical boiling validation, and do not implement 3D heat-flux until the lower-dimensional closure is supported. Before substantive commits, show findings, equations, tests, old/new results and changed files. Do not merge or force-push.