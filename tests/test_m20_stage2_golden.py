"""M20 Stage 2, gate P6: the existing periodic projection path is unchanged.

Recorded before any Stage 2 code was written (Amendment C, step C7.1). The digests are SHA-256
of the float64 output bytes on seeded inputs, so any change in arithmetic, however small, fails.
They were recorded with numpy 2.5.5 and scipy 1.18.1 on this machine; a different FFT backend
may change the last bits, in which case these tests must be re-recorded and the change reported.
"""
import hashlib
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from src.flow import ns_step_2d
from src.params import SimParams
from src.pressure import solve_poisson_2d, solve_poisson_3d

ROOT = Path(__file__).resolve().parents[1]
BASE = "d649306"
BLOBS = {
    "src/pressure.py": "ed3368ae3d37179e5e5cbe66161710c282e56093",
    "src/flow.py": "93e7d03d9bac58f9b4d82e4b63f2b098e6f084d8",
    "src/operators.py": "cc32bfeadcb7c8e512c3f8ccf864485191293563",
    # Re-pinned 2026-12-07 after M20: removed the undefined-`wall` branch that 590e477 copied into
    # run_3d (CI lint F821). run_3d heat_flux again raises NotImplementedError, as on main; run_2d
    # and every gated M20 path are unchanged. The blob at d649306 was 39dadf1365e2...
    "src/solver.py": "f6af825fa8c7a012c420dc454fda343985accb68",
}
GOLDEN = {
    "poisson_2d": "d95c0ae45f478ff52c82bb6d1fc88aff6f2872300ec127e2dd3e7eacfcb16a81",
    "poisson_3d": "92d76b88d73cb4d0f988cd1556ca143be96d239193364c02c4e22468118d86ae",
    "ns_step_2d": "c1e90edcca65ad0119767cffa6c08ac4c376f576fca6f220f24af78a1fa9c89c",
}


def _digest(*arrays):
    m = hashlib.sha256()
    for a in arrays:
        m.update(np.ascontiguousarray(a, dtype=np.float64).tobytes())
    return m.hexdigest()


def _outputs():
    rng = np.random.default_rng(20201)
    r2 = rng.standard_normal((24, 32))
    r3 = rng.standard_normal((8, 12, 16))
    out = dict(poisson_2d=_digest(solve_poisson_2d(r2, 0.01, 0.02)),
               poisson_3d=_digest(solve_poisson_3d(r3, 0.01, 0.02, 0.03)))
    p = SimParams(Nx=32, Ny=24, Lx=0.032, Ly=0.024, dt=1e-5, rho_l=1000.0, rho_v=1.0, sigma=0.05)
    x = (np.arange(32) + 0.5) * p.dx
    y = (np.arange(24) + 0.5) * p.dy
    X, Y = np.meshgrid(x, y)
    R = np.hypot(X - 0.016, Y - 0.012)
    phi0 = 0.5 * (1 - np.tanh((R - 0.006) / (2 * p.eps)))
    phi1 = 0.5 * (1 - np.tanh((R - 0.00601) / (2 * p.eps)))
    ux = 1e-3 * rng.standard_normal((24, 32))
    uy = 1e-3 * rng.standard_normal((24, 32))
    md = 0.1 * phi1 * (1 - phi1) / p.eps
    out["ns_step_2d"] = _digest(*ns_step_2d(phi1, phi0, ux, uy, md, p))
    return out


@pytest.mark.parametrize("name", sorted(GOLDEN))
def test_existing_projection_outputs_are_bitwise_unchanged(name):
    assert _outputs()[name] == GOLDEN[name]


@pytest.mark.skipif(shutil.which("git") is None or not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize("path", sorted(BLOBS))
def test_shared_solver_files_equal_their_blobs_at_the_m20_base(path):
    blob = subprocess.check_output(["git", "hash-object", path], cwd=ROOT, text=True).strip()
    assert blob == BLOBS[path], f"{path} changed since {BASE}"
