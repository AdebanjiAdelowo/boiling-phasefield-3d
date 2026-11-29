"""M16: long-duration reference, material invariance, interface-flux truncation and coupled reproducibility."""
import numpy as np
import pytest

from scripts.heatflux_audit import m16
from scripts.heatflux_audit import m16_reference as R
from src.two_sided_stefan import TwoSidedStefan1D

B0L_TURNS = [(0.3752951768863922, 0.5648989505718517), (0.833625675326721, 0.5033691942231654),
             (1.3657677555916499, 0.5756877165804449), (1.841703484601351, 0.5092740568193319),
             (2.3636023629807044, 0.5780300986233339), (2.8434336063117325, 0.5105317712023734)]


def test_long_horizon_reference_has_six_emerging_alternating_reversals():
    f = R.solve(m16.B0L, nodes=24, rtol=1e-11)
    turns = f.turns()
    assert [(t["sign_before"], t["sign_after"]) for t in turns] == [(1, -1), (-1, 1)] * 3
    assert [x for t in turns for x in (t["time"], t["position"])] == pytest.approx(
        [x for pair in B0L_TURNS for x in pair], abs=1e-9)
    assert max(abs(f.energy_residual(t)) for t in np.linspace(0, 3.1, 32)) <= 1e-10


def test_solid_conductivity_at_fixed_diffusivity_does_not_change_the_trajectory():
    base = R.solve(R.Config("b", **R.BASE, horizon=1.1), nodes=20, rtol=1e-10)
    scaled = R.solve(R.Config("s", k=(1.0, 4.0), c=(2.0, 6.0), latent=4.0, horizon=1.1), nodes=20, rtol=1e-10)
    t = np.linspace(0, 1.1, 111)
    # Equal up to the adaptive solver tolerance (different step sequences), here about 3e-12 m.
    assert np.max(abs(base.position(t) - scaled.position(t))) <= 1e-10


def test_production_reconstruction_error_matches_derived_truncation():
    identity = m16.static_identity()
    assert identity["passed"]
    assert identity["max_linear_error"] <= 1e-12


@pytest.mark.parametrize("grid,expected", [(33, [0.007575757575910114, -0.003787878787697263]), (32, [0.015625, -0.0078125])])
def test_initial_flux_error_is_k_u2_V_over_3(grid, expected):
    cfg = m16.CQ
    dx = 1 / grid
    faces = np.arange(grid + 1) * dx
    op = TwoSidedStefan1D(grid, dx, cfg.K, cfg.C, cfg.latent)
    step = op.advance(cfg.inventories(faces), 0.5, 0.5, 1e-6, cfg.wall_temperature(0.0))
    error = np.asarray(step.interface_flux) - np.asarray(cfg.flux0)
    V = m16.control_widths(0.5, dx)
    u2 = np.array([2 * cfg.curve[0], -2 * cfg.curve[1]])
    assert error == pytest.approx(cfg.K * u2 * V / 3, abs=1e-12)
    assert error == pytest.approx(expected, abs=1e-9)


def test_high_stefan_coupled_case_reproduces_reversals():
    cfg = m16.SH
    ref = R.solve(cfg)
    row = m16.run(cfg, ref, ref.turns(), 32, coupled=True)
    assert all(row["checks"].values())
    assert row["reversal_error_s"] == pytest.approx([-4.47308838140148e-05, 5.15612117162334e-05], rel=1e-6)
    assert row["front_diagnostics"]["actual_mass_motion_signs"] == [1, -1, 1]
    assert row["front_diagnostics"]["max_absolute_errors"][2] == pytest.approx(8.592924781702926e-05, rel=1e-6)
