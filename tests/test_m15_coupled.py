"""M15 production reproducibility on the coarse alignment-shifted grid against the forward reference."""
import pytest

from scripts.heatflux_audit import m15_reference as R
from scripts.heatflux_audit.m15 import run


@pytest.fixture(scope="module")
def reference():
    ref = R.reference()
    turns = ref.turns()
    return ref, [t["time"] for t in turns], [t["position"] for t in turns]


@pytest.mark.parametrize("coupled,golden", [
    (False, [9.093665624065883e-05, 0.0001015123663371531]),
    (True, [3.022777076977512e-05, 0.00010617376852584126]),
])
def test_grid_33_reproduces_emerging_reversals(reference, coupled, golden):
    case = run(*reference, 33, coupled)
    assert all(case["checks"].values())
    assert [(t["sign_before"], t["sign_after"]) for t in case["turns"]] == [(1, -1), (-1, 1)]
    assert case["reversal_error_s"] == pytest.approx(golden, rel=1e-6)
    if coupled:
        assert case["front_diagnostics"]["actual_mass_motion_signs"] == [1, -1, 1]
        assert case["front_diagnostics"]["max_absolute_errors"][2] == pytest.approx(6.070552085435388e-05, rel=1e-6)
