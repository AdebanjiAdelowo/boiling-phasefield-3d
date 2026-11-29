"""M18c: radial conservative Allen-Cahn transport, offset law, source normalisation and coupling."""
import numpy as np
import pytest

from scripts.heatflux_audit import m18c
from scripts.heatflux_audit import m18b_reference as R
from scripts.heatflux_audit.radial_phasefield import RadialPhase, offset_exact, offset_quadrature


def test_mass_equivalent_offset_law():
    out = m18c.offset_law()
    assert out["passed"]
    assert out["residual_slope"] == pytest.approx(2.0, abs=0.1)


@pytest.mark.parametrize("ke", [0.01, 0.05])
def test_offset_matches_closed_form(ke):
    c = 0.6
    eps = ke * c
    assert offset_quadrature(c, eps) == pytest.approx(offset_exact(c, eps), rel=1e-6)


def test_area_normalisation_conserves_and_planar_does_not():
    faces = np.linspace(0.2, 1.2, 33)
    dr = faces[1] - faces[0]
    errors = {}
    for norm in ("area", "planar"):
        ph = RadialPhase(faces, 1.5 * dr, 0.25)
        phi, _ = ph.initial(0.6)
        m0 = ph.mass(phi)
        dt = 1e-4
        for i in range(300):
            phi = phi + dt * (ph.transport(phi) + ph.source(phi, 0.1, ph.s_v(phi), norm))
        errors[norm] = abs(ph.mass(phi) - m0 - 300 * dt * 0.1)
    assert errors["area"] <= 1e-14
    assert errors["planar"] >= 1e-6


def test_no_source_transport_conserves_mass_exactly():
    faces = np.linspace(0.1, 1.1, 33)
    ph = RadialPhase(faces, 1.5 * (faces[1] - faces[0]), 0.25)
    phi, _ = ph.initial(0.3)
    m0 = ph.mass(phi)
    for _ in range(500):
        phi = phi + 1e-4 * ph.transport(phi)
    assert abs(ph.mass(phi) - m0) <= 1e-14
    assert ph.fronts(phi)[3] == 1


def test_coupled_w1_coarse_reproduces_reversals_and_conservation():
    ref = R.solve(R.PRINCIPAL)
    row = m18c.run_coupled(R.PRINCIPAL, ref, ref.turns(), 32)
    assert all(row["exact_checks"].values())
    assert row["motion_signs"] == [1, -1, 1]
    assert row["reversal_error_s"] == pytest.approx([6.08e-05, 1.428e-04], rel=2e-3)
    assert abs(row["motion_impulse"]) <= 1e-13
