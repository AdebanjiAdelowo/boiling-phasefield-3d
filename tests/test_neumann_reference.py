"""Verify M11 reference independently of either thermal discretization."""
import numpy as np
import pytest
from scipy.integrate import quad

from scripts.heatflux_audit.neumann import C, FAR, K, LENGTH, WALL, NeumannReference


def test_neumann_jump_boundary_and_analytical_energy():
    ref = NeumannReference()
    audit = ref.audit(0.6, 0.975)
    assert abs(audit["root_residual"]) < 1e-11
    assert abs(audit["jump_residual"]) < 1e-11
    assert max(abs(x) for x in audit["phase_balance_residual"]) < 1e-11
    assert 0.2 < audit["right_to_left_interface_flux_ratio"] < 0.8
    assert ref.boundary(0.6)[0] == WALL
    assert FAR < ref.boundary(0.6)[1] < 0
    assert ref.temperature(1, 100, 0.6) == FAR


@pytest.mark.parametrize("phase", [0, 1])
def test_neumann_cell_integrals_and_one_sided_derivatives(phase):
    ref = NeumannReference()
    time = 0.625
    s = ref.position(time)
    h = 1e-5 * (-1 if phase == 0 else 1)
    ts, t1, t2 = [ref.temperature(phase, s + i * h, time) for i in range(3)]
    assert abs(ts) < 1e-13
    assert -K[phase] * (-3 * ts + 4 * t1 - t2) / (2 * h) == pytest.approx(
        ref.interface_flux(time)[phase], rel=1e-8
    )
    faces = np.linspace(0, LENGTH, 25)
    intervals = np.minimum(faces, s) if phase == 0 else np.maximum(faces, s)
    expected = [C[phase] * quad(lambda x: ref.temperature(phase, x, time), a, b)[0]
                for a, b in zip(intervals[:-1], intervals[1:])]
    np.testing.assert_allclose(ref.inventories(faces, time)[phase], expected, rtol=0, atol=1e-12)
