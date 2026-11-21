"""Coupled regressions for the opt-in mirrored Stefan and periodic rate paths."""
import numpy as np
import pytest
from scipy.special import expit

from scripts.heatflux_audit._common import stefan_params
from scripts.heatflux_audit.m2 import benchmark
from src import run_2d
from src.energy import mdot_from_heatflux_2d, mdot_from_probes_2d
from src.phase_field import ac_rhs_2d


def periodic_initial_fields(p):
    x = (np.arange(p.Nx) + 0.5) * p.dx - p.Lx / 2
    distance = 0.05 - np.abs(x)
    phi = expit(distance / p.eps)
    temperature = p.T_sat + 100.0 * np.maximum(distance, 0)
    shape = (p.Ny, p.Nx)
    return np.broadcast_to(phi, shape), np.broadcast_to(temperature, shape)


@pytest.mark.parametrize(("selection", "closure"), [
    ("legacy", mdot_from_heatflux_2d),
    ("probe", mdot_from_probes_2d),
])
def test_one_step_uses_requested_periodic_rate(selection, closure):
    p = stefan_params(96, ny=2, t_end=0.0005, gamma=0.0)
    phi, T = periodic_initial_fields(p)
    zero = np.zeros_like(phi)
    rate = closure(T, phi, p)
    expected = np.clip(phi + p.dt * ac_rhs_2d(phi, zero, zero, rate, p), 0, 1)
    state = run_2d(p, phi, T0=T, heat_flux_closure=selection)
    np.testing.assert_array_equal(state["phi"], expected)


def test_rate_option_does_not_change_prescribed_path():
    p = stefan_params(40, ny=2, t_end=0.001, mode="prescribed")
    phi, T = periodic_initial_fields(p)
    legacy = run_2d(p, phi, T0=T)
    probe = run_2d(p, phi, T0=T, heat_flux_closure="probe")
    for field in ("T", "phi", "ux", "uy", "pres"):
        np.testing.assert_array_equal(legacy[field], probe[field])


def test_coupled_mirrored_stepping_and_conservation():
    run = benchmark()
    first, *steps = run["records"]
    assert run["completed_duration"] == pytest.approx(0.5)
    for record in steps:
        assert record["crossings"] == 2
        assert record["phase_symmetry"] < 1e-12
        assert record["temperature_symmetry"] < 1e-12
        assert record["wrap_phase_jump"] < 1e-14
        assert record["temperature_min_seen"] >= 0.0
        assert record["legacy_heat"] == [0.0, 0.0]
        assert record["saturation_remap_heat"] == [0.0, 0.0]
        assert record["phase_clipping"] == record["velocity_rescaling"] == 0.0
        np.testing.assert_allclose(record["mass_residual"], 0, atol=1e-14)
        np.testing.assert_allclose(record["physical_energy_residual"], 0, atol=1e-11)
        np.testing.assert_allclose(record["energy_update_residual"], 0, atol=1e-11)
        np.testing.assert_allclose(record["interface_heat"],
                                   run["properties"]["h_lv"] * np.array(record["mass_input"]),
                                   rtol=1e-12)
    assert np.all(np.array(steps[-1]["front"]) > first["front"])
    assert max(abs(e) for e in steps[-1]["displacement_relative_error"]) < 0.06


def test_crossing_a_thermal_cell_does_not_cool_below_saturation():
    run = benchmark(nx=800, dt=0.00003125, duration=0.4)
    first, *steps = run["records"]
    assert run["completed_duration"] == pytest.approx(0.4)
    assert steps[-1]["vapour_cells"] == [n + 1 for n in first["vapour_cells"]]
    assert steps[-1]["temperature_min_seen"] >= 0.0
    assert steps[-1]["crossings"] == 2
    np.testing.assert_allclose(steps[-1]["physical_energy_residual"], 0, atol=1e-11)


@pytest.fixture(scope="module")
def repeated_crossing_run():
    from src.mirrored_stefan import MirroredStefanOptions

    return benchmark(nx=800, dt=0.00003125, duration=1.24,
                     wall_options=MirroredStefanOptions(track_cell_crossings=True))


def test_repeated_crossings_are_recorded_on_both_halves(repeated_crossing_run):
    records = repeated_crossing_run["records"]
    crossings = [record for record in records if record.get("cell_crossings")]
    assert len(crossings) == 2
    for i, record in enumerate(crossings, start=1):
        left, right = record["cell_crossings"]
        assert (left["side"], right["side"]) == (0, 1)
        assert left["cell"] == right["cell"] == records[0]["vapour_cells"][0] + i - 1
        assert left["direction"] == right["direction"] == 1
        assert record["crossings"] == 2
        assert record["phase_symmetry"] < 1e-11
        assert record["temperature_symmetry"] < 1e-9
        np.testing.assert_allclose(record["mass_residual"], 0, atol=1e-12)
        np.testing.assert_allclose(record["physical_energy_residual"], 0, atol=1e-8)


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="The M2 thermal stencil cools newly activated vapour below saturation")
def test_repeated_crossings_preserve_temperature_bounds(repeated_crossing_run):
    assert repeated_crossing_run["records"][-1]["temperature_min_seen"] >= -1e-8


@pytest.fixture(scope="module")
def cutcell_repeated_crossing_run():
    from src.mirrored_stefan import MirroredStefanOptions

    # The correct-rate front reaches its second centre at 1.2616 s, after the
    # 1.24 s legacy window, so this run extends to 1.3 s.
    return benchmark(nx=800, dt=0.00003125, duration=1.3,
                     wall_options=MirroredStefanOptions(track_cell_crossings=True,
                                                        thermal_operator="cutcell",
                                                        cut_source_kernel="central"))


def test_cutcell_repeated_crossings_preserve_temperature_bounds(cutcell_repeated_crossing_run):
    """M4 counterpart of the strict legacy failure above, on the same configuration."""
    records = cutcell_repeated_crossing_run["records"]
    crossings = [record for record in records if record.get("cell_crossings")]
    assert len(crossings) == 2
    for record in crossings:
        assert [e["direction"] for e in record["cell_crossings"]] == [1, 1]
        np.testing.assert_allclose(record["physical_energy_residual"], 0, atol=1e-8)
    final = records[-1]
    assert final["status"] == "complete"
    assert final["temperature_min_seen"] >= -1e-8
    assert final["vapour_temperature_min_seen"] > 0
    assert final["saturation_remap_heat"] == [0.0, 0.0]
    assert final["max_volume_flux_mismatch"] < 1e-15
