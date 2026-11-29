"""M19: opt-in planar cut-cell route of run_2d(mode='heat_flux')."""
import numpy as np
import pytest

from src.cutcell_stefan import similarity_cell_averages
from src.params import SimParams
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d
from src.stefan1d import StefanReference

T0 = 24.7


def benchmark(nx=50, t_end=1.0, **kw):
    lx = 0.2
    dx = lx / nx
    base = dict(Nx=nx, Ny=4, Lx=lx, Ly=lx * 4 / nx, dt=5e-4 * (dx / 1e-3) ** 2, t_end=t_end, save_every=10 ** 9,
                rho_l=1.0, rho_v=1.0, mu_l=0.01, mu_v=0.01, sigma=0.0, k_l=0.005, k_v=0.005, Cp_l=200.0,
                Cp_v=200.0, h_lv=1e4, T_sat=0.0, T_wall=10.0, mode="heat_flux")
    base.update(kw)
    p = SimParams(**base)
    ref = StefanReference(p)
    d0 = float(ref.delta(T0))
    faces = dx * np.arange(nx + 1)

    def averages(c):
        return np.diff(-p.eps * np.logaddexp(0, (c - faces) / p.eps)) / dx
    lo, hi = d0 - 5 * dx, d0 + 5 * dx
    for _ in range(200):
        c = (lo + hi) / 2
        lo, hi = (c, hi) if dx * averages(c).sum() < d0 else (lo, c)
    phi = np.repeat(averages((lo + hi) / 2)[None, :], p.Ny, axis=0)
    T = np.repeat((p.T_sat + similarity_cell_averages(ref, dx, nx, T0))[None, :], p.Ny, axis=0)
    return p, ref, phi, T


def test_route_conserves_bounds_and_tracks_front():
    p, ref, phi, T = benchmark()
    res = run_2d(p, phi, T0=T, planar_cutcell=PlanarCutCellOptions(record_times=(1.0,)))
    d = res["planar_cutcell"]
    assert d["rows_identical"] and not d["reversals"]
    assert d["temperature_min_superheat"] >= 0.0
    assert d["max_energy_residual"] <= 1e-11 and d["max_impulse"] <= 1e-11
    front = d["records"][-1]["front"]
    assert front == pytest.approx(float(ref.delta(T0 + 1.0)), abs=1e-5)
    assert np.all(res["ux"] == 0) and res["T"].shape == phi.shape


@pytest.mark.parametrize("change,message", [
    (dict(rho_l=2.0), "matched densities"),
    (dict(sigma=0.07), "surface tension"),
])
def test_route_refuses_out_of_scope_physics(change, message):
    import dataclasses
    p, _, phi, T = benchmark()                  # arrays from the matched benchmark
    q = dataclasses.replace(p, **change)        # only the parameters passed to run_2d change
    with pytest.raises(ValueError, match=message):
        run_2d(q, phi, T0=T, planar_cutcell=PlanarCutCellOptions())


def test_route_refuses_nonuniform_rows_and_velocity_and_combinations():
    p, _, phi, T = benchmark()
    bad = phi.copy()
    bad[1, 3] += 1e-3
    with pytest.raises(ValueError, match="transversely uniform"):
        run_2d(p, bad, T0=T, planar_cutcell=PlanarCutCellOptions())
    with pytest.raises(ValueError, match="zero initial velocity"):
        run_2d(p, phi, ux0=np.full_like(phi, 1e-6), T0=T, planar_cutcell=PlanarCutCellOptions())
    with pytest.raises(ValueError, match="cannot be combined"):
        run_2d(p, phi, T0=T, heat_flux_closure="probe", planar_cutcell=PlanarCutCellOptions())


def test_default_path_signature_unchanged():
    import inspect
    sig = inspect.signature(run_2d)
    assert sig.parameters["planar_cutcell"].default is None
    assert sig.parameters["heat_flux_closure"].default == "legacy"
    assert sig.parameters["mirrored_stefan"].default is None
