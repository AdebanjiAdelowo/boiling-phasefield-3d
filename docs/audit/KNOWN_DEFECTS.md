# Known defects (parked)

## KD-1. Near-turn regrouping amplification in the cylindrical cut-cell coupling (M18d)

**Status: known defect, parked.** No fix milestone has been started.

- **Where.** The radial coupled method: `src/radial_stefan.py`, driven by the audit-harness phase field `scripts/heatflux_audit/radial_phasefield.py` (M18c). It occurs at reversals where the front **regroups twice inside the ±0.025 s turn window**. That happened on 4 of the 10 near-threshold grids of the [M18d sweep](MILESTONE_18D_REPORT.md).
- **Measured size.**
  - The local near-turn net-flux error was amplified by up to **A = 4.76** (W2, N = 74) and 3.13 (W1, N = 66), against the away-grid second-order trend. The preregistered limit was 3.
  - The absolute error was **at most 2.4×10⁻⁴ W/(m·rad)**, against interface heat flows of about 0.3–1 W/(m·rad).
- **Effect on integrated quantities.** None beyond the scatter band. Accumulated heat, profile and the mass-equivalent front are within 0.96–1.03 of their trends. Reversal timing is within 1.17–1.18 at the amplified grids, a few µs, inside the [0.5, 2] band. Conservation, positivity and the reversal sequence were exact in every run.
- **Not a function of threshold distance alone.** The closest case (δ = 0.0006 cells, W1 at N = 117) also regrouped twice in the window, yet had A = 1.00.
- **Hypothesis (untested).** The amplification is set by how long the wider interface cell ($V=\tfrac32\Delta r$, the maximum first-order coefficient) persists around the zero-speed instant. That duration depends on when the two switches fall relative to the turn.
- **Prerequisite.** This must be resolved, or shown harmless under a preregistered criterion, before **any future curved-interface coupling** is accepted. Candidate directions are a speed-aware or hysteresis regrouping rule with its own conservation and positivity derivation. None is to be implemented without approval.
- **Planar relevance.** The planar operator uses the same regrouping rule. Planar near-turn regroupings were seen in M15, M16 and M18b without exceeding their criteria, but the planar operator has not been tested against this specific amplification criterion.
