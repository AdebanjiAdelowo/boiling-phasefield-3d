"""M18d: regrouping-threshold distance and post-transient flux helper."""
import pytest

from scripts.heatflux_audit import m18d
from scripts.heatflux_audit import m18b_reference as R


@pytest.mark.parametrize("cfg,s,grid,expected", [
    (R.PRINCIPAL, 0.6316294654518677, 117, 0.0006),
    (R.SECONDARY, 0.3054930075317552, 90, 0.0056),
    (R.SECONDARY, 0.3367768629785964, 57, 0.0037),
])
def test_threshold_distance_matches_preregistered_grids(cfg, s, grid, expected):
    assert m18d.threshold_distance(s, cfg, grid) == pytest.approx(expected, abs=1e-4)


def test_post_transient_error_is_below_initial_transient_on_coarse_grid():
    ref = R.solve(R.PRINCIPAL, nodes=24, rtol=1e-10)
    row = m18d.prescribed_post_transient(R.PRINCIPAL, ref, 16)
    assert row["cutoff"] == pytest.approx(10 * (1 / 16) ** 2 / min(R.ALPHA))
    assert all(p < e for p, e in zip(row["post_max"], row["early_max"]))
