"""Shared set-up for the Phase 0 heat-flux audit diagnostics.

Nothing in this package modifies `src/`.  Ablations are applied by temporarily
replacing names inside the `src.solver` module namespace (see `patched`), so the
library code under test is exactly the committed code.
"""
import contextlib
import json
import os
import platform
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

from src.params import SimParams  # noqa: E402

RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def stefan_params(nx, lx=0.2, ny=4, dt=5e-4, **kw):
    """Roccon (2025) Sec. 3.2 properties (St = 0.2, matched densities), extruded in y.

    Same properties as tests/test_stefan_1d.py and examples/stefan_1d.py.  `gamma`
    is left to the SimParams default unless passed, which in heat_flux mode is
    max(mdot_surf / rho_v, 1e-3 dx / dt) = 0.1 m/s (inherited from mdot_surf)."""
    base = dict(Nx=nx, Ny=ny, Lx=lx, Ly=lx * ny / nx, dt=dt,
                rho_l=1.0, rho_v=1.0, mu_l=0.01, mu_v=0.01, sigma=0.0,
                k_l=0.005, k_v=0.005, Cp_l=200.0, Cp_v=200.0, h_lv=1e4,
                T_sat=0.0, T_wall=10.0, mode="heat_flux")
    base.update(kw)
    return SimParams(**base)


def provenance():
    def git(*a):
        try:
            return subprocess.check_output(["git", *a], cwd=ROOT, text=True,
                                           stderr=subprocess.DEVNULL).strip()
        except Exception:
            return None
    import scipy
    return dict(commit=git("rev-parse", "HEAD"), branch=git("rev-parse", "--abbrev-ref", "HEAD"),
                dirty=bool(git("status", "--porcelain", "--", "src")),
                python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                platform=platform.platform(), machine=platform.machine())


def save(name, payload):
    os.makedirs(RESULTS, exist_ok=True)
    payload = dict(provenance=provenance(), **payload)
    path = os.path.join(RESULTS, name)
    with open(path, "w") as f:
        json.dump(payload, f, indent=1, default=float)
    print(f"wrote {os.path.relpath(path, ROOT)}")


@contextlib.contextmanager
def patched(module, **names):
    """Temporarily replace attributes of `module` (restored on exit)."""
    old = {k: getattr(module, k) for k in names}
    try:
        for k, v in names.items():
            setattr(module, k, v)
        yield
    finally:
        for k, v in old.items():
            setattr(module, k, v)
