"""Post-hoc M16 diagnostic: are first-order flux peaks after the early window tied to grouping switches?

Runs one prescribed-motion case (CQ by default) with the unchanged production
operator and records the per-step net-flux error and both ICV group indices.
Writes `analysis.spikes` into milestone_16.json.

    .venv/bin/python -m scripts.heatflux_audit.m16_spikes
"""
import json
import sys

import numpy as np

from . import m16_reference as R
from .m11 import components
from .m16 import OUT, finite, step_count
from src.cutcell_stefan import CutCellStefan1D
from src.two_sided_stefan import TwoSidedStefan1D


def spikes(name="CQ", grid=64, after=5):
    cfg = R.CONFIGS[name]
    ref = R.solve(cfg)
    dx = 1 / grid
    faces = np.arange(grid + 1) * dx
    n = step_count(cfg, grid)
    dt = cfg.horizon / n
    time = np.arange(n + 1) * dt
    h = ref.history(time)
    s_ref = h["position"]
    q = np.vstack((h["q1"], h["q2"]))
    op = TwoSidedStefan1D(grid, dx, cfg.K, cfg.C, cfg.latent)
    probe = CutCellStefan1D(dx, 1.0, 1.0, 1.0, 0.0)
    state = cfg.inventories(faces)
    err = np.empty((n, 2))
    groups = np.empty((n, 2), int)
    for i in range(n):
        up = op.advance(state, s_ref[i], s_ref[i + 1], dt, cfg.wall_temperature(time[i]))
        state = up.sensible
        err[i] = np.asarray(up.interface_flux) - q[:, i]
        groups[i] = [probe.control_volume(s_ref[i])[0], probe.control_volume(1 - s_ref[i])[0]]
    t_e = 10 * dx * dx / min(cfg.alpha)
    late = time[:n] > t_e
    switch = np.flatnonzero(np.any(np.diff(groups, axis=0) != 0, axis=1)) + 1
    near = np.zeros(n, bool)
    for k in switch:
        near[k:k + after] = True
    net = abs(err[:, 0] - err[:, 1])
    worst = int(np.argmax(np.where(late, net, -1)))
    decay = []
    for k in switch:
        if late[k] and k + 200 < n:
            seg = net[k:k + 200]
            target = net[k] / np.e
            below = np.flatnonzero(seg < target)
            decay.append(float(below[0] * dt) if below.size else None)
    return dict(config=name, grid=grid, steps=n, early_window=t_e, switch_steps=len(switch),
                max_late_net_error=float(net[late].max()), max_late_net_error_time=float(time[worst]),
                max_late_within_switch_window=float(net[late & near].max(initial=0.0)),
                max_late_outside_switch_window=float(net[late & ~near].max(initial=0.0)),
                steps_since_last_switch_at_worst=int(worst - switch[switch <= worst].max())
                if (switch <= worst).any() else None,
                switch_window_steps=after, e_fold_times_after_switch=decay,
                icv_diffusion_time=dx * dx / min(cfg.alpha))


if __name__ == "__main__":
    data = json.loads(OUT.read_text())
    res = [spikes("CQ", 64), spikes("CQ", 128)] if len(sys.argv) < 2 else [spikes(sys.argv[1], int(sys.argv[2]))]
    data.setdefault("analysis", {})["spikes"] = res
    OUT.write_text(json.dumps(finite(data), indent=1, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))
