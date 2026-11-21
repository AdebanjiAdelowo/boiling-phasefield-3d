"""Regression for heat-driven motion on the isolated M11 planar path."""
from scripts.heatflux_audit.m11 import run
from scripts.heatflux_audit.m11_coupled import PlanarCoupling


def test_planar_neumann_coupling_advances_conservatively():
    row = run(32, 0.25, coupling=PlanarCoupling)
    assert all(row["checks"].values())
    assert all(row["phase_checks"].values())
    assert row["minimum_speed"] > 0
    assert abs(row["motion_mismatch"]) < 1e-11
