"""M18a: cylindrical two-sided cut-cell operator (isolated, prescribed motion)."""
import numpy as np
import pytest

from scripts.heatflux_audit import m18
from scripts.heatflux_audit.radial_reference import CONFIGS, R_IN, R_OUT, K, C
from src.radial_stefan import RadialTwoSidedStefan


def test_line_source_references_are_exact_solutions():
    for cfg in CONFIGS.values():
        assert cfg.audit()["passed"]


def test_steady_ln_r_state_is_exact_and_saturated_field_invariant():
    out = m18.steady_and_invariance()
    assert out["passed"]
    assert out["saturated_invariance_max"] == 0.0


def test_interface_flow_truncation_identity():
    out = m18.static_identity()
    assert out["passed"]
    assert out["max_relative_steady_error"] <= 1e-12


def test_planar_limit_matches_two_sided_planar_operator():
    assert m18.planar_limit()["max_relative_difference"] <= 1e-4


def test_rejects_step_beyond_positivity_limit():
    op = RadialTwoSidedStefan(R_IN, R_OUT, 32, K, C, 4.0)
    with pytest.raises(ValueError):
        op.advance(np.zeros((2, 32)), 0.5, 0.5, 10 * op.step_limit(0.5), (0.0, 0.0))


def test_solidification_case_reproduces_golden_errors():
    row = m18.run(CONFIGS["RS"], 32)
    assert all(row["checks"].values())
    assert row["raw_face_moves"] == [3, 0]
    assert row["peak_relative_errors"] == pytest.approx([0.00483, 0.00678, 0.01246], rel=2e-3)
    assert max(row["max_energy_residual"], row["max_phase_residual"]) <= 1e-13
