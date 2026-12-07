"""M20 Stage 1: unequal-density planar Stefan with prescribed liquid velocity (audit harness).

Short, deterministic CPU checks of the harness properties that the gated runs rely on:
ratio 1 reproduces the M19 route bit for bit; for rho_v/rho_l < 1 the front and temperatures
are unchanged to round-off, the liquid stays saturated, phase mass closes including the outlet
outflow, and the prescribed face velocity has the kernel-profile divergence (Amendment A1).
"""
import numpy as np
import pytest

from scripts.heatflux_audit import m19, m20
from src.cutcell_stefan import source_kernel
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d

U = 2.0 ** -53


def _case(ratio, steps=40, nx=100):
    p = m20.params(nx, ratio, t_end=steps * m19.dt_for(nx))
    ref = m20.reference(p)
    phi0, T0 = m19.initial_state(p, ref)
    return p, ref, phi0, T0, m20.run(p, phi0, T0, ref, (steps * p.dt,))


def test_ratio_one_is_the_m19_route_bit_for_bit():
    p, _, phi0, T0, res = _case(1.0)
    r2 = run_2d(p, phi0, T0=T0, planar_cutcell=PlanarCutCellOptions(record_times=(40 * p.dt,)))
    assert np.array_equal(r2["phi"], res["phi"]) and np.array_equal(r2["T"], res["T"])
    for k in ("trace_front", "trace_interface_flux"):
        assert np.array_equal(r2["planar_cutcell"][k], res["planar_cutcell"][k])
    assert res["planar_cutcell"]["u_max"] == 0.0


@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_front_and_temperature_do_not_depend_on_density_ratio(ratio):
    p, ref, _, _, base = _case(1.0)
    _, _, _, _, res = _case(ratio)
    d, b = res["planar_cutcell"], base["planar_cutcell"]
    n = d["steps"]
    assert np.max(np.abs(d["trace_front"] - b["trace_front"])) <= 4 * n * p.Nx * U * float(ref.delta(m20.T0))
    assert np.max(np.abs(res["T"] - base["T"])) <= 4 * n * U * (p.T_wall - p.T_sat)
    assert [g["step"] for g in d["regroupings"]] == [g["step"] for g in b["regroupings"]]
    assert d["liquid_nonzero"] is None
    assert d["max_mass_closure"] <= 4 * n * p.Nx * U * float(ref.delta(m20.T0))
    assert d["u_max"] == pytest.approx((1 - ratio) * float(ref.speed(m20.T0)), rel=1e-15)
    assert not np.array_equal(res["phi"], base["phi"])          # the velocity does act on phi


def test_kernel_profile_velocity_has_the_volume_source_divergence():
    p, ref, phi0, _, _ = _case(1.0, steps=1)
    phi = phi0[0]
    w = source_kernel(phi, "logistic")
    Uv = 0.9 * float(ref.speed(m20.T0))
    uf = Uv * (np.concatenate(([0.0], np.cumsum(w))) / w.sum())
    assert uf[0] == 0.0 and uf[-1] == pytest.approx(Uv, rel=1e-15)
    S = Uv * w / (p.dx * w.sum())
    # Differences of a cumulative sum: exact to round-off relative to the source maximum (absolute).
    assert np.max(np.abs(np.diff(uf) / p.dx - S)) <= 4 * p.Nx * U * S.max()


def test_reference_root_and_mass_identity():
    """R1 and R4 only; the full qualification (with the forward solve) runs in the harness."""
    from math import erf, exp, pi, sqrt
    p = m20.params(100, 0.1)
    ref = m20.reference(p)
    lam = sqrt(ref.St / 2)
    for _ in range(60):
        f = lam * exp(lam * lam) * erf(lam) - ref.St / sqrt(pi)
        lam -= f / (exp(lam * lam) * erf(lam) * (1 + 2 * lam * lam) + 2 * lam / sqrt(pi))
    assert abs(lam - ref.xi) <= 1e-14 * ref.xi
    sd = float(ref.speed(30.0))
    assert abs((ref.rho - p.rho_l) * sd + p.rho_l * (1 - ref.rho / p.rho_l) * sd) <= 1e-13 * p.rho_l * sd
