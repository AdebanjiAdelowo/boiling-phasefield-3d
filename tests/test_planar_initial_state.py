"""The exact cell-averaged initial-state helper reproduces the M19 Case A result through the route."""
import numpy as np
import pytest

from src.params import SimParams
from src.planar_heatflux import PlanarCutCellOptions, stefan_initial_state
from src.solver import run_2d
from src.stefan1d import StefanReference

T0 = 24.7


def case_a(t_end):
    # Case A parameters (the README failing case): Nx = 200, Lx = 0.2 m, Ny = 4, dt = 5e-4 s,
    # Roccon Sec. 3.2 properties, SimParams default mobility (0.1 m/s) and eps = 1.5 dx.
    return SimParams(Nx=200, Ny=4, Lx=0.2, Ly=0.2 * 4 / 200, dt=5e-4, t_end=t_end, save_every=10 ** 9,
                     rho_l=1.0, rho_v=1.0, mu_l=0.01, mu_v=0.01, sigma=0.0, k_l=0.005, k_v=0.005,
                     Cp_l=200.0, Cp_v=200.0, h_lv=1e4, T_sat=0.0, T_wall=10.0, mode="heat_flux")


def test_helper_returns_cell_averages_with_exact_front_and_energy():
    p = case_a(1.0)
    ref = StefanReference(p)
    phi, T = stefan_initial_state(p, T0)
    assert phi.shape == T.shape == (4, 200) and np.all(phi == phi[:1]) and np.all(T == T[:1])
    assert p.dx * phi[0].sum() == pytest.approx(float(ref.delta(T0)), abs=1e-15)
    sensible = p.rho_v * p.Cp_v * p.dx * (T[0] - p.T_sat).sum()
    assert sensible == pytest.approx(float(ref.stored_energy(T0)), rel=1e-12)


def test_helper_reproduces_case_a_front_at_28_s():
    p = case_a(28.0 - T0)
    ref = StefanReference(p)
    phi, T = stefan_initial_state(p, T0)
    res = run_2d(p, phi, T0=T, planar_cutcell=PlanarCutCellOptions(record_times=(28.0 - T0,)))
    rec = res["planar_cutcell"]["records"][-1]
    delta = float(ref.delta(T0 + rec["time"]))
    # M19 Case A recorded (front - delta)/delta = 1.1742151990037383e-05 and a phi = 1/2 crossing
    # error of -1.8205679606496066e-04 at 28 s (milestone_19.json on research/heat-flux-closure).
    assert (rec["front"] - delta) / delta == pytest.approx(1.1742151990037383e-05, abs=1e-9)
    assert (rec["half_height"] - delta) / delta == pytest.approx(-1.8205679606496066e-04, abs=1e-8)
    assert res["planar_cutcell"]["temperature_min_superheat"] >= 0.0
    assert not res["planar_cutcell"]["reversals"]
