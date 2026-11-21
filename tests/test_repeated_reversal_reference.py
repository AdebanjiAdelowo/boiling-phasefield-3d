"""Independent validity and sign-changing root checks for both extreme alignments."""
import pytest

from scripts.heatflux_audit.repeated_reference import RepeatedReference


@pytest.mark.parametrize("start",[0.5,0.515625])
def test_repeated_reference_is_unforced_and_has_two_genuine_turns(start):
    audit = RepeatedReference(start).audit()
    assert audit["passed"]
    assert audit["turns"] == pytest.approx([0.25,0.75],abs=1e-11)
    assert audit["turn_positions"] == pytest.approx([start+0.0625,start],abs=1e-11)
    assert audit["jump_signs"] == [1,-1,1]
    assert audit["jump_slope_signs"] == [-1,1]
