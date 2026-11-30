"""Self-contained operator tests for the planar cut-cell route.

Copied verbatim from tests/test_cutcell_stefan.py and tests/test_two_sided_stefan.py on
research/heat-flux-closure. Tests that need the audit harness (scripts/heatflux_audit) or the
mirrored Stefan path, neither of which is on this branch, are not included.
"""
import numpy as np
import pytest

from src.cutcell_stefan import CutCellStefan1D, similarity_cell_averages
from src.two_sided_stefan import TwoSidedStefan1D
from src.params import SimParams
from src.stefan1d import StefanReference

K, RHO_CP, RHO_H, THETA_W = 0.005, 200.0, 1e4, 10.0


def params(nx=200, dt=5e-4, **kw):
    base = dict(Nx=2 * nx, Ny=2, Lx=0.4, Ly=0.4 / nx, dt=dt, rho_l=1.0, rho_v=1.0,
                mu_l=0.01, mu_v=0.01, sigma=0.0, k_l=K, k_v=K, Cp_l=200.0, Cp_v=200.0,
                h_lv=1e4, T_sat=0.0, T_wall=10.0, mode="heat_flux", eps=1.5 * 0.2 / nx)
    base.update(kw)
    return SimParams(**base)


REF = StefanReference(params())


def operator(dx=5e-4, alpha_min=0.5):
    return CutCellStefan1D(dx, K, RHO_CP, RHO_H, THETA_W, alpha_min)


def linear(dx, n, delta):
    lo = dx * np.arange(n)
    hi = np.maximum(np.minimum(lo + dx, delta), lo)
    return THETA_W * ((hi - lo) - (hi**2 - lo**2) / (2 * delta)) / dx


@pytest.mark.parametrize("alpha", [0.3, 0.567, 0.817, 0.999])
def test_linear_profile_is_a_discrete_steady_state(alpha):
    dx = 5e-4
    delta = (34 + alpha) * dx
    theta = linear(dx, 400, delta)
    new, _, f, _ = operator(dx).advance(theta, delta, 1.25e-4, delta_new=delta)
    assert np.max(np.abs(new - theta)) < 1e-13
    assert f.q_interface == pytest.approx(K * THETA_W / delta, rel=1e-12)


def test_one_step_energy_identity_and_positivity_on_random_data():
    rng = np.random.default_rng(4)
    dx, dt = 5e-4, 1.25e-4
    op = operator(dx)
    assert dt <= op.local_step_limit()
    for _ in range(200):
        delta = (30 + rng.uniform(0.0, 1.0)) * dx
        theta = np.zeros(400)
        cells = int(np.ceil(delta / dx))
        theta[:cells] = rng.uniform(0.0, THETA_W, cells)
        new, delta_new, f, _ = op.advance(theta, delta, dt)
        change = op.total_energy(new, delta_new) - op.total_energy(theta, delta)
        assert change == pytest.approx(dt * f.q_wall, abs=1e-13)
        assert new.min() >= 0.0 and new[int(np.ceil(delta_new / dx)):].max() == 0.0


def test_split_preserves_interface_flux_for_linear_profile():
    dx = 5e-4
    op = operator(dx)
    delta = 36.4999999 * dx   # ICV volume just below 1.5 dx
    theta = linear(dx, 400, delta)
    before = op.fluxes(theta, delta)
    after_delta = 36.5000001 * dx
    shared = op.redistribute(op.rho_cp * dx * theta[before.j:].sum(), before.j, after_delta, 400)
    assert shared.sum() == pytest.approx(op.rho_cp * dx * theta[before.j:].sum(), rel=1e-15)
    moved = theta.copy()
    moved[before.j:] = shared[before.j:] / (op.rho_cp * dx)
    after = op.fluxes(moved, after_delta)
    assert after.j == before.j + 1
    assert after.q_interface == pytest.approx(before.q_interface, rel=1e-6)


def test_stefan_repeated_crossings_conserve_energy_and_converge():
    t0, t1 = 2.0, 6.0
    errors = []
    for dx, dt in ((1e-3, 5e-4), (5e-4, 1.25e-4)):
        op = operator(dx)
        theta = similarity_cell_averages(REF, dx, int(0.2 / dx), t0)
        delta = float(REF.delta(t0))
        start, wall, cells = op.total_energy(theta, delta), 0.0, int(delta // dx)
        for _ in range(int(round((t1 - t0) / dt))):
            theta, delta, f, _ = op.advance(theta, delta, dt)
            wall += dt * f.q_wall
            assert theta.min() >= 0.0 and theta.max() <= THETA_W
        assert op.total_energy(theta, delta) - start - wall == pytest.approx(0.0, abs=1e-10)
        assert int(delta // dx) - cells >= 2
        exact = REF.delta(t1)
        errors.append(abs((delta - REF.delta(t0)) / (exact - REF.delta(t0)) - 1))
    assert errors[0] < 1e-3 and errors[1] < errors[0] / 3


def test_rejects_explicit_step_above_merged_stability_limit():
    op = TwoSidedStefan1D(16, 1 / 16, (1, 2), (2, 3), 4)
    with pytest.raises(ValueError, match="positivity"):
        op.advance(np.zeros((2, 16)), 0.5, 0.5, 2 * op.step_limit, (0, 0))
