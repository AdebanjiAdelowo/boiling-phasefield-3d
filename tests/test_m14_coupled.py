"""A numerical phase-mass trajectory must make both physical turns."""
from scripts.heatflux_audit.m14 import run
from scripts.heatflux_audit.m14_coupled import RepeatedCoupling


def test_coupled_case_with_reference_turns_exactly_on_faces():
    case = run(32,0,coupling_type=RepeatedCoupling)
    assert all(case["checks"].values())
    assert case["reference_face_distances"] == [0,0]
    assert case["front_diagnostics"]["actual_mass_motion_signs"] == [1,-1,1]
    assert [(t["sign_before"],t["sign_after"]) for t in case["turns"]] == [(1,-1),(-1,1)]
