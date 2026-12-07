"""Isolated heat-flux regressions for the M1 verification cases."""
import numpy as np
import pytest

from scripts.heatflux_audit.m1 import latent_source_audit, manufactured, mirrored_stefan
from scripts.heatflux_audit._common import stefan_params
from src.energy import mdot_from_probes_2d


@pytest.mark.parametrize("geometry", [0, 30, 45, "circle"])
@pytest.mark.parametrize("width", [1.0, 1.5, 3.0])
def test_probe_integrates_flux_jump(geometry, width):
    result = manufactured(200, width, geometry)
    assert result["probe_ratio"] == pytest.approx(1.0, abs=5e-4)


def test_probe_preserves_flux_sign_and_zero_bulk():
    p = stefan_params(32, ny=4)
    x = (np.arange(p.Nx) + 0.5) * p.dx - p.Lx / 2
    distance = 0.05 - np.abs(x)
    phi = np.broadcast_to(1 / (1 + np.exp(-distance / p.eps)), (p.Ny, p.Nx))
    temperature = np.broadcast_to(np.maximum(0, distance), phi.shape)
    evaporation = mdot_from_probes_2d(temperature, phi, p)
    assert np.sum(evaporation) > 0
    np.testing.assert_array_equal(mdot_from_probes_2d(-temperature, phi, p), -evaporation)
    np.testing.assert_array_equal(mdot_from_probes_2d(temperature, np.ones_like(phi), p), 0)


def test_mirrored_stefan_geometry_and_energy():
    result = mirrored_stefan(200)
    assert result["normal_signs"] == [1, -1]
    assert all(i < 399 for i in result["crossings"])
    assert result["temperature_symmetry"] < 1e-13
    assert result["phase_symmetry"] < 1e-13
    assert result["source_symmetry"] < 1e-13
    assert result["wrap_phase_jump"] < 1e-13
    assert result["wrap_temperature_jump"] < 1e-13
    assert result["wall_face_temperature"] == 10
    assert result["wall_fluxes_x"][0] < 0 < result["wall_fluxes_x"][1]
    assert result["interface_fluxes_x"][0] < 0 < result["interface_fluxes_x"][1]
    assert result["wall_flux"] == pytest.approx(result["exact_wall_flux"], rel=3e-5)
    assert result["frozen_step_energy_residual"] == pytest.approx(0, abs=1e-13)
    assert result["exact_energy_residual"] == pytest.approx(0, abs=1e-12)
    assert 0 <= min(result["frozen_step_temperature_range"])
    assert max(result["frozen_step_temperature_range"]) <= 10


def test_probe_stefan_rate_under_refinement():
    ratios = [mirrored_stefan(n)["probe_ratio"] for n in (200, 400, 800)]
    errors = np.abs(np.asarray(ratios) - 1)
    assert np.all(errors < [0.02, 0.01, 0.005])
    assert np.all(np.diff(errors) < 0)


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="Legacy closure still localizes the jump twice")
def test_legacy_stefan_rate_matches_analytical_rate():
    assert mirrored_stefan(400)["legacy_ratio"] == pytest.approx(1, abs=0.01)


def test_eq11_full_source_closes_constant_property_energy_budget():
    result = latent_source_audit()
    assert result["eq11_energy_residual"] == pytest.approx(0, abs=1e-14)
    assert result["legacy_energy_residual"] == pytest.approx(result["exact_legacy_deficit"])


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="Legacy energy input drops the phase-change term from Eq. (11)")
def test_legacy_source_closes_constant_property_energy_budget():
    assert latent_source_audit()["legacy_energy_residual"] == pytest.approx(0, abs=1e-14)
