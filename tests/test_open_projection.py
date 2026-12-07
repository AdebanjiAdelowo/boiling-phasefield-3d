"""M20 Stage 2: the opt-in open-outlet MAC projection (`src.open_projection`) and the Stage 2 loops (Amendments C and D).

Offline, deterministic, CPU only. Projection gates P1-P5 on reduced sets, ratio-1 bitwise recovery
(P10) on a short run, and the recorded Amendment C finding: the lagged C1 scheme diverges at unequal
density (strict xfail, so a change that makes it bounded is noticed), and short Amendment D checks.
"""
import numpy as np
import pytest

from scripts.heatflux_audit import m19, m20, m20_stage2 as s2
from src import open_projection as opj

U = 2.0 ** -53


@pytest.mark.parametrize("shape", [(32, 32, 1 / 32, 1 / 32), (4, 400, 5e-4, 5e-4)])
def test_inversion_is_exact_to_conditioned_round_off(shape):
    ny, nx, dx, dy = shape
    psi = np.random.default_rng(7).standard_normal((ny, nx))
    kappa = opj.condition_number(nx, ny, dx, dy)
    err = np.max(np.abs(opj.solve(opj.apply_laplacian(psi, dx, dy), dx, dy) - psi))
    assert err <= 4 * U * kappa * np.max(np.abs(psi))


def test_condition_number_matches_the_protocol_estimate():
    assert opj.condition_number(400, 4, 5e-4, 5e-4) == pytest.approx(5.2e5, rel=0.01)


def test_manufactured_solution_converges_at_second_order():
    g = s2.p2()
    assert g["pass_"], g


@pytest.mark.parametrize("lateral", [False, True])
def test_divergence_equals_source_wall_is_shut_and_outflow_balances(lateral):
    p = m20.params(100, 1e-3)
    S = s2._kernel_source(p, 1e-3, lateral)
    wx, wy, _ = opj.project(np.zeros((p.Ny, p.Nx + 1)), np.zeros((p.Ny, p.Nx)), S, p.dx, p.dy)
    tau = 4 * U * opj.condition_number(p.Nx, p.Ny, p.dx, p.dy) * np.max(np.abs(S))
    assert np.max(np.abs(opj.divergence(wx, wy, p.dx, p.dy) - S)) <= tau
    assert np.all(wx[:, 0] == 0.0)
    assert abs(np.sum(wx[:, -1]) * p.dy - np.sum(S) * p.dx * p.dy) <= tau * p.Lx * p.Ly


def test_ratio_one_is_bitwise_the_stage1_run():
    p, ref, phi0, T0f = s2.setup(100, 1.0, t_end=40 * m19.dt_for(100))
    a = s2.run_c(p, phi0, T0f, ref, (40 * p.dt,), "legacy")
    b = m20.run(p, phi0, T0f, ref, (40 * p.dt,))
    assert a["planar_cutcell"]["w_final_zero"]
    assert np.array_equal(a["phi"], b["phi"]) and np.array_equal(a["T"], b["T"])
    assert np.array_equal(a["planar_cutcell"]["trace_front"], b["planar_cutcell"]["trace_front"])


@pytest.mark.xfail(strict=True, raises=(s2.Diverged, ValueError),
                   reason="Amendment C finding: the one-step-lagged C1 scheme diverges at unequal density "
                          "(the source blows up, or the front leaves the domain first)")
@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_amendment_c_lagged_scheme_stays_bounded(ratio):
    p, ref, phi0, T0f = s2.setup(100, ratio, t_end=30 * m19.dt_for(100))
    with np.errstate(all="ignore"):
        s2.run_c(p, phi0, T0f, ref, (), "legacy", gated=False)


# ------------------------------------------------------------------ Amendment D (same-step scheme)
def test_amendment_d_ratio_one_is_bitwise_the_stage1_run():
    p, ref, phi0, T0f = s2.setup(100, 1.0, t_end=40 * m19.dt_for(100))
    a = s2.run_c(p, phi0, T0f, ref, (40 * p.dt,), "legacy", scheme="D")
    b = m20.run(p, phi0, T0f, ref, (40 * p.dt,))
    assert np.array_equal(a["phi"], b["phi"]) and np.array_equal(a["T"], b["T"])
    assert np.array_equal(a["planar_cutcell"]["trace_front"], b["planar_cutcell"]["trace_front"])
    assert a["planar_cutcell"]["trace_V"][-1] == 0.0


@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_amendment_d_conserves_mass_and_matches_the_outflow_speed(ratio):
    p, ref, phi0, T0f = s2.setup(100, ratio, t_end=40 * m19.dt_for(100))
    d = s2.run_c(p, phi0, T0f, ref, (40 * p.dt,), "legacy", scheme="D")["planar_cutcell"]
    assert d["P7"]["max_ratio"] <= 1 and d["P8"]["step_max_ratio"] <= 1 and d["P8"]["ledger_max_ratio"] <= 1
    exact = (1 - ratio) * float(ref.speed(m20.T0 + 39 * p.dt))
    assert d["trace_u_out"][-1] == pytest.approx(exact, rel=1e-2)


@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_amendment_d_static_interface_stays_bounded(ratio):
    p, ref, phi0, T0f = s2.setup(100, ratio, t_end=200 * m19.dt_for(100))
    d = s2.run_c(p, phi0, T0f, ref, (), "legacy", static=True, gated=False, scheme="D")["planar_cutcell"]
    pk = d["static_peak"]
    assert np.isfinite(pk["u_vapour"]) and max(pk["u_vapour"], pk["u_liquid"]) < 1e-3


# ------------------------------------------------------------------ Amendment E (source-only, same-step)
def test_amendment_e_ratio_one_is_bitwise_the_stage1_run():
    p, ref, phi0, T0f = s2.setup(100, 1.0, t_end=40 * m19.dt_for(100))
    a = s2.run_c(p, phi0, T0f, ref, (40 * p.dt,), "legacy", scheme="E")
    b = m20.run(p, phi0, T0f, ref, (40 * p.dt,))
    assert np.array_equal(a["phi"], b["phi"]) and np.array_equal(a["T"], b["T"])
    assert np.array_equal(a["planar_cutcell"]["trace_front"], b["planar_cutcell"]["trace_front"])


@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_amendment_e_static_velocity_is_identically_zero(ratio):
    p, ref, phi0, T0f = s2.setup(100, ratio, t_end=40 * m19.dt_for(100))
    d = s2.run_c(p, phi0, T0f, ref, (), "legacy", static=True, gated=False, scheme="E")["planar_cutcell"]
    assert d["static_peak"]["u_vapour"] == 0.0 and d["static_peak"]["u_liquid"] == 0.0


@pytest.mark.parametrize("ratio", [0.1, 1e-3])
def test_amendment_e_velocity_is_the_kernel_profile_with_the_computed_speed(ratio):
    """E1 consequence: on uniform rows, u_f = (1 - r) sdot C_f; global mass closes (P8)."""
    p, ref, phi0, T0f = s2.setup(100, ratio, t_end=40 * m19.dt_for(100))
    d = s2.run_c(p, phi0, T0f, ref, (40 * p.dt,), "legacy", scheme="E")["planar_cutcell"]
    assert d["P7"]["max_ratio"] <= 1 and d["P8"]["step_max_ratio"] <= 1 and d["P8"]["ledger_max_ratio"] <= 1
    sdot = (d["trace_front"][-1] - d["trace_front"][-2] + (d["trace_outflow"][-1] - d["trace_outflow"][-2])) / p.dt
    assert d["trace_u_out"][-1] == pytest.approx((1 - ratio) * sdot, rel=1e-6)
