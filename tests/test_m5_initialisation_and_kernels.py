"""M5: cell-average initialisation, source kernels and the batched phase update (CPU, offline)."""
import numpy as np
import pytest
from scipy.special import expit

from scripts.heatflux_audit._common import stefan_params
from scripts.heatflux_audit.m5 import phase_rhs_batch
from src import run_2d
from src.cutcell_stefan import CutCellStefan1D, mirrored_initial_temperature, source_kernel
from src.mirrored_stefan import MirroredStefanOptions
from src.stefan1d import StefanReference, phase_rhs_1d


def grid(nx, dt=1.25e-4):
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=dt, eps=1.5 * 0.2 / nx, sigma=0.0)
    return p, (np.arange(p.Nx) - nx + 0.5) * p.dx


@pytest.mark.parametrize("nx,t0", [(400, 30.0), (400, 30.448531), (800, 30.0), (800, 30.448531)])
def test_cell_average_initialisation_is_energy_consistent(nx, t0):
    p, x = grid(nx)
    ref = StefanReference(p)
    T = mirrored_initial_temperature(p, ref, x, t0)
    theta = T[nx:] - p.T_sat
    assert np.array_equal(T, T[::-1])
    assert p.rho_v * p.Cp_v * p.dx * theta.sum() == pytest.approx(ref.stored_energy(t0), rel=1e-12)
    assert np.all(theta[p.dx * np.arange(nx) >= ref.delta(t0)] == 0)
    assert theta.min() >= 0 and theta.max() <= p.T_wall - p.T_sat
    phi = expit((ref.delta(t0) - np.abs(x)) / p.eps)
    delta_v = p.dx * phi[nx:].sum()
    assert delta_v == pytest.approx(ref.delta(t0), rel=1e-6)
    op = CutCellStefan1D(p.dx, p.k_v, p.rho_v * p.Cp_v, p.rho_v * p.h_lv, p.T_wall - p.T_sat)
    assert op.fluxes(theta, delta_v).q_interface == pytest.approx(ref.interface_flux(t0), rel=0.01)


def test_cell_centre_option_reproduces_m3_arrays():
    p, x = grid(400)
    ref = StefanReference(p)
    assert np.array_equal(mirrored_initial_temperature(p, ref, x, 30.0, "cell_centre"),
                          ref.temperature(np.abs(x), 30.0))
    with pytest.raises(ValueError):
        mirrored_initial_temperature(p, ref, x, 30.0, "nodal")


def test_central_kernel_matches_m4_inline_kernel():
    a = expit((0.017 - (np.arange(400) + 0.5) * 5e-4) / 7.5e-4)
    inline = np.zeros_like(a)
    inline[1:-1] = np.abs(a[2:] - a[:-2])
    assert np.array_equal(source_kernel(a, "central"), inline)
    assert np.array_equal(source_kernel(a, "logistic"), a * (1 - a))


def test_batched_phase_update_is_bitwise_phase_rhs_1d():
    rng = np.random.default_rng(5)
    p, _ = grid(200)
    phi = np.sort(rng.uniform(0, 1, (3, 200)), axis=1)[:, ::-1].copy()
    source = rng.uniform(0, 1e-2, (3, 200))
    gamma = np.array([1e-4, 3e-4, 2e-3])
    eps = np.array([1.0, 1.5, 3.0]) * p.dx
    batch = phase_rhs_batch(phi, source, gamma, eps, p.dx)
    for i in range(3):
        p.gamma, p.eps = gamma[i], eps[i]
        assert np.array_equal(batch[i], phase_rhs_1d(phi[i], source[i], gamma[i], p))


def test_logistic_source_kernel_coupled_run_conserves():
    p, x = grid(200, dt=5e-4)
    ref = StefanReference(p)
    p.t_end, p.save_every, p.gamma = 0.5, 100, 2.8e-4
    phi = np.broadcast_to(expit((ref.delta(30.0) - np.abs(x)) / p.eps), (2, p.Nx)).copy()
    T = np.broadcast_to(mirrored_initial_temperature(p, ref, x, 30.0), (2, p.Nx)).copy()
    seen = []
    result = run_2d(p, phi, T0=T, heat_flux_closure="probe",
                    callback=lambda s, t, st: seen.append(st["budgets"]),
                    mirrored_stefan=MirroredStefanOptions(thermal_operator="cutcell",
                                                          cut_source_kernel="logistic"))
    final = seen[-1]
    assert final["status"] == "complete"
    assert np.max(np.abs(final["physical_energy_residual"])) < 1e-11
    assert final["max_volume_flux_mismatch"] < 1e-15
    assert final["vapour_temperature_min_seen"] > 0
    assert np.array_equal(result["T"], result["T"][:, ::-1])
    with pytest.raises(ValueError, match="source kernel"):
        run_2d(p, phi, T0=T, heat_flux_closure="probe",
               mirrored_stefan=MirroredStefanOptions(thermal_operator="cutcell", cut_source_kernel="box"))
