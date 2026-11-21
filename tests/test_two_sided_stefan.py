"""Isolated two-sided flux and moving inventory regressions."""
import numpy as np
import pytest

from scripts.heatflux_audit.m10 import reference, run
from src.two_sided_stefan import TwoSidedStefan1D


@pytest.mark.parametrize("flux, velocity", [((1, 1), 0), ((1.4, 0.6), 0.2),
                                            ((0.6, 1.4), -0.2), ((1, 0), 0.25)])
def test_signed_flux_at_nearly_empty_cut_cell(flux, velocity):
    n = 32
    s = 0.5 + 2**-20 / n
    state, boundary = reference(n, s, 0, flux)
    op = TwoSidedStefan1D(n, 1 / n, (1, 2), (2, 3), 4)
    step = op.advance(state, s, s, 1e-4, boundary)
    np.testing.assert_allclose(step.interface_flux, flux, atol=1e-11, rtol=0)
    assert step.stefan_velocity == pytest.approx(velocity, abs=1e-11)
    assert step.local_residual < 1e-10
    if velocity == 0:
        np.testing.assert_allclose(step.sensible, state, atol=1e-11, rtol=0)


def test_repeated_bidirectional_crossings_count_latent_once():
    row = run(16, 0, 0.2, (1, 1), reverse=True)
    assert row["crossings"] == [2, 2]
    assert row["position"] == 0.5
    assert row["conservative"] and row["bounded"]
    q1, q2 = row["cumulative_heat"][2:]
    assert row["cumulative_motion_mismatch"] == pytest.approx(q2 - q1, abs=1e-10)


def test_rejects_explicit_step_above_merged_stability_limit():
    op = TwoSidedStefan1D(16, 1 / 16, (1, 2), (2, 3), 4)
    with pytest.raises(ValueError, match="positivity"):
        op.advance(np.zeros((2, 16)), 0.5, 0.5, 2 * op.step_limit, (0, 0))
