"""Independent analytical checks for both directions of planar Stefan motion."""
import pytest

from scripts.heatflux_audit.m12_references import Advancing, Receding, audit


@pytest.mark.parametrize("reference, sign", [(Advancing, 1), (Receding, -1)])
def test_independent_reference_resolves_flux_sign_and_energy(reference, sign):
    ref = reference(0.5)
    check = audit(ref, 0.1875)
    assert check["passed"]
    assert sign * (ref.front(0.1875) - ref.front(0)) > 0
    assert sign * (check["interface_flux"][0] - check["interface_flux"][1]) > 0
