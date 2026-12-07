"""M18b: independent forward cylindrical reference, geometric conservation and wall-driven reversals."""
import ast
import warnings
from pathlib import Path

import numpy as np
import pytest

from scripts.heatflux_audit import m18b, m18b_quadrature
from scripts.heatflux_audit import m18b_reference as R
from scripts.heatflux_audit import radial_reference as exact
from scripts.heatflux_audit.radial_forward_reference import RadialForwardStefan

SRC = Path(__file__).resolve().parents[1] / "scripts" / "heatflux_audit" / "radial_forward_reference.py"


def test_reference_imports_no_production_code():
    mods = set()
    for node in ast.walk(ast.parse(SRC.read_text())):
        if isinstance(node, ast.ImportFrom):
            mods.add("." * node.level + (node.module or ""))
        elif isinstance(node, ast.Import):
            mods.update(a.name for a in node.names)
    assert not any(m.startswith("src") for m in mods)


@pytest.mark.parametrize("name", ["RA", "RS"])
def test_recovers_line_source_solution(name):
    c = exact.CONFIGS[name]
    f = RadialForwardStefan(R.line_source_problem(c), 32).solve(c.horizon, rtol=1e-12, atol=1e-13)
    t = np.linspace(0, c.horizon, 21)
    h = f.history(t)
    assert np.max(abs(h["position"] - c.position(t))) <= 1e-12
    assert np.max(abs(np.array([h["f0"], h["f1"]]).T - c.flows)) <= 1e-11
    assert np.sign(h["position"][-1] - h["position"][0]) == np.sign(c.s_end - c.s_start)


def test_steady_log_front_is_stationary():
    assert R.steady_log()["passed"]


def test_wall_driven_reference_has_two_genuine_reversals():
    f = R.solve(R.PRINCIPAL, nodes=32, rtol=1e-11)
    turns = f.turns()
    assert [(t["sign_before"], t["sign_after"]) for t in turns] == [(1, -1), (-1, 1)]
    assert [t["time"] for t in turns] == pytest.approx([0.37737, 0.75952], abs=2e-5)


def test_geometric_conservation_under_hard_motions():
    out = m18b.geometric_conservation()
    assert out["passed"]
    assert out["thin_cut_cells"]["saturated_max"] == 0.0


def test_identity_is_not_quadrature_limited():
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # the Gauss-Legendre route must be warning-free
        g = m18b_quadrature.identity("g")
    assert g["warnings"] == 0
    assert g["max_relative_identity_residual"] <= 1e-11
