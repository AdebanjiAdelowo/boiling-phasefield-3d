"""Independent forward free-boundary reference (M15): validity, independence and emerging turns."""
import ast
import inspect
from pathlib import Path

import pytest

from scripts.heatflux_audit import m15_reference as R
from scripts.heatflux_audit.m15 import FreeCoupling

SOURCE = Path(__file__).resolve().parents[1] / "scripts" / "heatflux_audit" / "forward_reference.py"


def test_reference_solver_imports_no_production_code():
    modules = set()
    for node in ast.walk(ast.parse(SOURCE.read_text())):
        if isinstance(node, ast.Import):
            modules.update(a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            modules.add("." * node.level + (node.module or ""))
    assert modules <= {"dataclasses", "numpy", "numpy.polynomial", "scipy.integrate", "scipy.optimize"}


def test_reference_recovers_advancing_neumann_and_receding_wave():
    bench = R.benchmark_checks()
    assert all(b["passed"] for b in bench.values())
    assert bench["neumann_advancing"]["displacement"] > 0
    assert bench["receding_solidification"]["displacement"] < 0


def test_wall_forcing_produces_two_genuine_reversals():
    coarse = R.reference(nodes=24, rtol=1e-11)
    checks = R.physical_checks(coarse)
    assert checks["passed"]
    turns = checks["turns"]
    assert [(t["sign_before"], t["sign_after"]) for t in turns] == R.EXPECTED_SIGNS
    # Golden values of the frozen M15 reference configuration (N=40, rtol=1e-12).
    assert [t["time"] for t in turns] == pytest.approx([0.3752951768863922, 0.833625675326721], abs=1e-9)
    assert [t["position"] for t in turns] == pytest.approx([0.5648989505718517, 0.5033691942231654], abs=1e-9)


def test_initial_data_are_compatible_and_signed():
    assert R.initial_temperature(0, R.START) == 0 == R.initial_temperature(1, R.START)
    for phase, flux in enumerate(R.INITIAL_FLUX):
        # Interface compatibility alpha T_xx + s'(0) T_x = 0 and the prescribed initial flux.
        assert R.ALPHA[phase] * 2 * R.CURVE[phase] + R.INITIAL_SPEED * R.SLOPE[phase] == pytest.approx(0, abs=1e-15)
        assert -R.K[phase] * R.SLOPE[phase] == flux
    walls = R.wall_temperature([0.0, 0.25, 0.5, 1.1])
    assert walls[:, 0] == pytest.approx(R.WALL0)
    assert (walls[0] > 0).all() and (walls[1] < 0).all()


def test_coupled_driver_receives_no_reference_rate():
    params = list(inspect.signature(FreeCoupling.advance).parameters)
    assert params == ["self", "operator", "energy", "position", "dt", "boundary"]
