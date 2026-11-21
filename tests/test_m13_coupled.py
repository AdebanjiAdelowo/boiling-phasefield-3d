"""Regression for independently verified thermally driven reversal."""
from scripts.heatflux_audit.m13 import run
from scripts.heatflux_audit.m13_coupled import ReversalCoupling


def test_coupled_stefan_front_advances_then_recedes_conservatively():
    row = run(32,0.5,coupling_type=ReversalCoupling)
    assert all(row["checks"].values())
    assert row["phase_diagnostics"]["actual_mass_motion_signs"]==[1,-1]
    assert min(row["crossings"])>=1
