"""M7: logistic default on the cut-cell pathway; explicit central reproduces history (CPU, offline)."""
import hashlib

import numpy as np
import pytest
from scipy.special import expit

from scripts.heatflux_audit._common import stefan_params
from src import run_2d
from src.cutcell_stefan import mirrored_initial_temperature
from src.mirrored_stefan import MirroredStefanOptions
from src.stefan1d import StefanReference

# Fingerprints recorded at 1204011, before the default switch (central default).
PRE_SWITCH_CENTRAL = ("70537af069791c89811cfed98af8ec5120b7ad83fc60575a3873e1eb5d5ca7ff",
                      "a347b29b65b5b1f5a2090eabf8fa59a523eaa3c71e94680aac048cdd26c4ef52")
PRE_SWITCH_LOGISTIC = ("3dd5452a6fa8bdeb798b592ce12b98096cdeb0a01e299d831eb1a476cf997267",
                       "fd177a8e5817e76e7daef2cd50156d8e6c07f93043cd6de9df74a5d5dbff9771")


def fingerprint(**kw):
    nx = 200
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=5e-4, eps=1.5 * 0.2 / nx, sigma=0.0)
    ref = StefanReference(p)
    x = (np.arange(p.Nx) - nx + 0.5) * p.dx
    p.t_end, p.save_every, p.gamma = 1.0, 2000, 2.8e-4
    phi = np.broadcast_to(expit((ref.delta(30.0) - np.abs(x)) / p.eps), (2, p.Nx)).copy()
    T = np.broadcast_to(mirrored_initial_temperature(p, ref, x, 30.0), (2, p.Nx)).copy()
    seen = []
    r = run_2d(p, phi, T0=T, heat_flux_closure="probe", callback=lambda s, t, st: seen.append(st["budgets"]),
               mirrored_stefan=MirroredStefanOptions(thermal_operator="cutcell", **kw))
    digest = tuple(hashlib.sha256(r[k].tobytes()).hexdigest() for k in ("phi", "T"))
    return digest, seen[-1], p.dx * r["phi"][0, nx:].sum()


def test_default_cutcell_kernel_is_logistic():
    assert MirroredStefanOptions().cut_source_kernel == "logistic"
    digest, _, _ = fingerprint()
    assert digest == PRE_SWITCH_LOGISTIC


def test_explicit_central_reproduces_pre_switch_default_bitwise():
    digest, _, _ = fingerprint(cut_source_kernel="central")
    assert digest == PRE_SWITCH_CENTRAL


@pytest.mark.parametrize("kernel", ["central", "logistic"])
def test_phase_mass_tracks_shared_interface_flux(kernel):
    _, budgets, volume = fingerprint(cut_source_kernel=kernel)
    np.testing.assert_allclose(budgets["mass_residual"], 0, atol=1e-15)
    assert budgets["max_volume_flux_mismatch"] < 1e-15
    np.testing.assert_allclose(budgets["vapour_volume"][1], volume, rtol=0, atol=0)


def test_legacy_pathway_ignores_kernel_option():
    from scripts.heatflux_audit.m2 import benchmark
    a = benchmark(nx=200, duration=0.05, wall_options=MirroredStefanOptions())
    b = benchmark(nx=200, duration=0.05, wall_options=MirroredStefanOptions(cut_source_kernel="central"))
    assert a["records"][-1]["front"] == b["records"][-1]["front"]
    assert a["records"][-1]["sensible_change"] == b["records"][-1]["sensible_change"]
