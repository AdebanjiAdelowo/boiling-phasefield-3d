"""M7: batched alignment runs are composition-independent and mass-consistent (CPU, offline)."""
from scripts.heatflux_audit.m7 import make_rows, run_rows


def test_rows_are_bitwise_independent_of_batch_composition_and_order():
    rows = make_rows("coarse", [("logistic", 1.5), ("central", 1.5)])
    pair = [rows[1], rows[10]]
    alone, _ = run_rows("coarse", pair, duration=0.6)
    mixed, _ = run_rows("coarse", [rows[10], rows[3], rows[1], rows[14]], duration=0.6)
    by = {(r["kernel"], r["offset"]): r for r in mixed}
    for r in alone:
        m = by[r["kernel"], r["offset"]]
        assert r["e1_series"] == m["e1_series"] and r["mass_residual_m"] == m["mass_residual_m"]


def test_offsets_preserve_phase_mass_and_single_crossing():
    rows = make_rows("coarse", [("logistic", 1.5)])
    out, _ = run_rows("coarse", rows, duration=0.6)
    assert len({r["t0"] for r in out}) == 8
    for r in out:
        assert abs(r["mass_residual_m"]) < 1e-15
        assert r["e2_max_abs"] < 1e-8
        assert r["nonsingle_crossings"] == 0
        assert -1e-8 <= r["phase_range"][0] and r["phase_range"][1] <= 1 + 1e-8
