"""M21: opt-in face normal of the 1-D phase operator (KD-3). Short, deterministic, CPU only."""
import numpy as np
import pytest

from src.params import SimParams
from src.planar_heatflux import PlanarCutCellOptions, stefan_initial_state
from src.solver import run_2d
from src.stefan1d import PHASE_NORMALS, phase_rhs_1d


def _params(nx=100):
    return SimParams(Nx=nx, Ny=4, Lx=0.2, Ly=0.2 * 4 / nx, dt=2e-3, t_end=0.02, save_every=10 ** 9,
                     rho_l=1.0, rho_v=1.0, mu_l=0.01, mu_v=0.01, sigma=0.0, k_l=0.005, k_v=0.005,
                     Cp_l=200.0, Cp_v=200.0, h_lv=1e4, T_sat=0.0, T_wall=10.0, mode="heat_flux")


def _shipped(phi, mdot_vol, gamma, p):
    """The phase_rhs_1d body as shipped before M21, copied verbatim."""
    dx, eps = p.dx, p.eps
    dphi_f = (phi[1:] - phi[:-1]) / dx
    phi_f = 0.5 * (phi[1:] + phi[:-1])
    mag_f = np.sqrt(dphi_f ** 2 + 1e-14)
    J_f = gamma * (eps * dphi_f - phi_f * (1.0 - phi_f) / mag_f * dphi_f)
    rhs = np.zeros_like(phi)
    rhs[:-1] += J_f / dx
    rhs[1:] -= J_f / dx
    return rhs + mdot_vol / p.rho_v


def _states(p):
    phi0, _ = stefan_initial_state(p, 24.7)
    rng = np.random.default_rng(21)
    yield phi0[0]
    for _ in range(100):
        yield rng.random(p.Nx) * rng.choice([1.0, 1e-9, 1e-20])


def test_legacy_normal_is_bitwise_the_shipped_operator():
    p = _params()
    rng = np.random.default_rng(0)
    for phi in _states(p):
        mdot = rng.random(p.Nx) * 1e-3
        ref = _shipped(phi, mdot, 0.1, p)
        assert np.array_equal(phase_rhs_1d(phi, mdot, 0.1, p), ref)
        assert np.array_equal(phase_rhs_1d(phi, mdot, 0.1, p, normal="legacy"), ref)


@pytest.mark.parametrize("normal", PHASE_NORMALS)
def test_each_normal_conserves_phase_sum_without_source(normal):
    p = _params()
    phi = stefan_initial_state(p, 24.7)[0][0].copy()
    phi[60:63] += 1e-12                      # a low-level bump, as in M21 G5
    m0 = phi.sum()
    zero = np.zeros_like(phi)
    for _ in range(100):
        phi = phi + p.dt * phase_rhs_1d(phi, zero, 0.1, p, normal=normal)
    assert abs(phi.sum() - m0) <= 100 * p.Nx * np.finfo(float).eps * m0


@pytest.mark.parametrize("normal", PHASE_NORMALS)
def test_sharpening_normal_is_bounded_by_one(normal):
    """One face at a time (two cells), so rhs[0] * dx is the face flux up to one rounding."""
    p = _params()
    gamma = 0.1
    rng = np.random.default_rng(1)
    for _ in range(2000):
        pair = rng.random(2) * 10.0 ** rng.integers(-40, 1)
        if rng.random() < 0.1:
            pair[1] = pair[0]
        dphi = (pair[1] - pair[0]) / p.dx
        phi_f = 0.5 * pair.sum()
        J = phase_rhs_1d(pair, np.zeros(2), gamma, p, normal=normal)[0] * p.dx
        sharp = abs(p.eps * dphi - J / gamma)
        assert sharp <= phi_f * (1 - phi_f) * (1 + 1e-12) + 1e-12 * abs(p.eps * dphi)


def test_unknown_normal_is_refused():
    p = _params()
    phi = np.linspace(1, 0, p.Nx)
    with pytest.raises(ValueError):
        phase_rhs_1d(phi, np.zeros_like(phi), 0.1, p, normal="other")
    phi0, T0 = stefan_initial_state(p, 24.7)
    with pytest.raises(ValueError):
        run_2d(p, phi0, T0=T0, planar_cutcell=PlanarCutCellOptions(phase_normal="other"))


def test_route_default_options_equal_explicit_legacy():
    p = _params()
    phi0, T0 = stefan_initial_state(p, 24.7)
    a = run_2d(p, phi0, T0=T0, planar_cutcell=PlanarCutCellOptions())
    b = run_2d(p, phi0, T0=T0, planar_cutcell=PlanarCutCellOptions(phase_normal="legacy"))
    assert np.array_equal(a["phi"], b["phi"]) and np.array_equal(a["T"], b["T"])
