# Phase 0 heat-flux audit diagnostics

Diagnostics for `docs/audit/PHASEFIELD_CONTINUATION_BASELINE.md`. They never modify `src/`:
ablations temporarily replace names in the `src.solver` namespace (`_common.patched`).
Each script writes JSON with provenance (commit, versions, platform) to `results/`.

Run from this directory with the project venv:

    ../../.venv/bin/python closure_unit.py       # D1, seconds
    ../../.venv/bin/python extruded_stefan.py    # D2, ~12 CPU-min for 8 cases to t = 60 s

The machine was heavily loaded during the recorded runs; CPU times in the JSON are not benchmarks.
