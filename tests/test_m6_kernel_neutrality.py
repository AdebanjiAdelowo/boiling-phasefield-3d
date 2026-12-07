"""M6: the normalised source kernel changes the phase profile, not the thermal budget (CPU, offline)."""
import numpy as np
from scipy.special import expit

from scripts.heatflux_audit._common import stefan_params
from src import run_2d
from src.cutcell_stefan import mirrored_initial_temperature
from src.mirrored_stefan import MirroredStefanOptions
from src.stefan1d import StefanReference


def short_run(kernel):
    nx = 200
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=5e-4, eps=1.5 * 0.2 / nx, sigma=0.0)
    ref = StefanReference(p)
    x = (np.arange(p.Nx) - nx + 0.5) * p.dx
    p.t_end, p.save_every, p.gamma = 2.0, 4000, 2.8e-4
    phi = np.broadcast_to(expit((ref.delta(30.0) - np.abs(x)) / p.eps), (2, p.Nx)).copy()
    T = np.broadcast_to(mirrored_initial_temperature(p, ref, x, 30.0), (2, p.Nx)).copy()
    seen = []
    result = run_2d(p, phi, T0=T, heat_flux_closure="probe",
                    callback=lambda s, t, st: seen.append(st["budgets"]),
                    mirrored_stefan=MirroredStefanOptions(thermal_operator="cutcell", cut_source_kernel=kernel))
    a = result["phi"][0, nx:]
    m = np.flatnonzero(a < 0.5)[0]
    front = (m - 0.5 + (a[m - 1] - 0.5) / (a[m - 1] - a[m])) * p.dx
    return seen[-1], front, ref.delta(32.0)


def test_logistic_kernel_is_thermally_neutral_and_reduces_front_lag():
    central, front_c, exact = short_run("central")
    logistic, front_l, _ = short_run("logistic")
    np.testing.assert_allclose(logistic["vapour_volume"], central["vapour_volume"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(logistic["sensible_change"], central["sensible_change"], rtol=0, atol=1e-11)
    np.testing.assert_allclose(logistic["wall_heat"], central["wall_heat"], rtol=0, atol=1e-11)
    assert np.max(np.abs(logistic["physical_energy_residual"])) < 1e-11
    assert abs(front_l - logistic["vapour_volume"][1]) < 0.5 * abs(front_c - central["vapour_volume"][1])
    assert logistic["vapour_temperature_min_seen"] > 0
