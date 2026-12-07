"""Independent PDE, jump, quadrature and reversal checks."""
import pytest

from scripts.heatflux_audit.reversal_reference import ReversalReference


@pytest.mark.parametrize("start", [0.5, 0.515625])
def test_reversal_reference_satisfies_transient_physics(start):
    ref = ReversalReference(start)
    audit = ref.audit()
    assert audit["passed"]
    assert audit["turn_time"] == pytest.approx(0.25, abs=1e-11)
    assert ref.position(0.25) == pytest.approx(start+0.05)
    assert ref.position(0.5) == pytest.approx(start)
    assert min(audit["initial_flux"]+audit["final_flux"])>0
