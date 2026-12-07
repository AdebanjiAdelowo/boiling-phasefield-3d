"""M16 long-duration robustness, material sensitivity and initial-flux diagnosis.

Run from the repository root (each stage refuses to start if its gate is closed):

    .venv/bin/python -m scripts.heatflux_audit.m16 A --cpu-cap 120   # references + static flux identity
    .venv/bin/python -m scripts.heatflux_audit.m16 C --cpu-cap <cap> # initial-flux diagnostics
    .venv/bin/python -m scripts.heatflux_audit.m16 D --cpu-cap <cap> # prescribed motion
    .venv/bin/python -m scripts.heatflux_audit.m16 E --cpu-cap <cap> # coupled
    .venv/bin/python -m scripts.heatflux_audit.m16 F --cpu-cap <cap> # priority-5 fine alignments
"""
import argparse
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq

from ._common import RESULTS, provenance
from . import m16_reference as R
from .m11 import components, widths
from .m14 import Topology, ZeroEvents, face_distance
from .m15 import FreeCoupling
from src.cutcell_stefan import CutCellStefan1D
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS) / "milestone_16.json"
WINDOW = R.TURN_WINDOW

C = R.register
B0L = C(R.Config("B0L", **R.BASE, horizon=3.1, required_reversals=6, role="principal long-duration baseline"))
KC4 = C(R.Config("KC4", k=(0.5, 2.0), c=(1.0, 3.0), latent=4.0, horizon=1.1, required_reversals=2,
                 role="conductivity contrast k2/k1=4 at fixed diffusivities and Stefan numbers"))
AD = C(R.Config("AD", k=(1.0, 2.0), c=(2.0, 1.5), latent=4.0, horizon=1.1, required_reversals=2,
                role="diffusivity contrast alpha2/alpha1=8/3 at fixed conductivities and H"))
SL = C(R.Config("SL", **{**R.BASE, "latent": 8.0}, horizon=1.1, required_reversals=2, role="low Stefan number"))
SH = C(R.Config("SH", **{**R.BASE, "latent": 2.0}, horizon=1.1, required_reversals=2, role="high Stefan number"))
CQ = C(R.Config("CQ", **R.BASE, horizon=0.25, role="initial-flux diagnostic, interface-curved profile"))
CL = C(R.Config("CL", **R.BASE, horizon=0.25, profile="linear", role="initial-flux diagnostic, linear profile"))

PRINCIPAL = (32, 33, 35, 64, 66, 70, 128)
FINE_ALIGN = (132, 140)
SECONDARY = (32, 33, 64)
DIAGNOSTIC = PRINCIPAL
SECONDARY_CONFIGS = (KC4, AD, SL, SH)


def finite(x):
    """JSON-safe copy: non-finite floats become the strings "inf", "-inf" or "nan"."""
    if isinstance(x, dict):
        return {k: finite(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [finite(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else str(float(x))
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def save(data):
    temp = OUT.with_suffix(".tmp")
    temp.write_text(json.dumps(finite(data), indent=1, default=float, allow_nan=False) + "\n")
    os.replace(temp, OUT)


def step_count(cfg, grid):
    return math.ceil(cfg.horizon * max(cfg.alpha) * grid**2 / 0.075)


def control_widths(s, dx, length=R.LENGTH):
    """Interface control-volume widths V_j of the production grouping rule (alpha_min = 1/2)."""
    out = []
    for delta in (s, length - s):
        j = int(np.floor(delta / dx - 0.5))
        out.append(delta - j * dx)
    return np.array(out)


def interface_curvature(ref, t):
    """u_j''(0): second derivative of |T_j| with respect to distance from the front."""
    c1, c2, s = ref.profile_coefficients(t)
    w = np.array([s, R.LENGTH - s])
    d1 = cheb.chebval(1.0, cheb.chebder(c1, 2)) * (2 / w[0])**2
    d2 = cheb.chebval(-1.0, cheb.chebder(c2, 2)) * (2 / w[1])**2
    return np.array([d1, -d2])          # |T1| = T1 (liquid), |T2| = -T2 (solid)


# ---------------------------------------------------------------------------
# Stage C1: static reconstruction identity on the production flux routine.
def static_identity():
    rows, worst, worst_lin = [], 0.0, 0.0
    for grid in (32, 64, 128):
        dx = 1 / grid
        for frac in np.linspace(0.0, 1.0, 33)[:-1]:
            delta = 0.5 + frac * dx
            faces = np.arange(grid // 2 + 2) * dx
            for (u1, u2, u3) in ((3.0, 0.0, 0.0), (3.0, 1.5, 0.0), (2.0, -0.8, 5.0)):
                # u(r) = u1 r + u2 r²/2 + u3 r³/6, r = delta - x; temperature theta = u (one-sided operator).
                r_lo = np.clip(delta - faces[1:], 0, None)
                r_hi = np.clip(delta - faces[:-1], 0, None)
                prim = lambda r: u1 * r**2 / 2 + u2 * r**3 / 6 + u3 * r**4 / 24  # noqa: E731
                theta = (prim(r_hi) - prim(r_lo)) / dx
                op = CutCellStefan1D(dx, 1.0, 1.0, 1.0, 0.0)
                f = op.fluxes(theta, delta)
                predicted = u2 * f.volume / 3 + u3 * f.volume**2 / 12
                err = f.q_interface - u1
                if u2 == 0 and u3 == 0:
                    worst_lin = max(worst_lin, abs(err))
                else:
                    worst = max(worst, abs(err - predicted) / max(abs(predicted), 1e-300))
                rows.append(dict(grid=grid, offset=float(frac), volume_cells=f.volume / dx, u=[u1, u2, u3],
                                 error=float(err), predicted=float(predicted)))
    return dict(cases=len(rows), max_relative_identity_residual=worst, max_linear_error=worst_lin,
                sample=rows[::17], passed=bool(worst <= 1e-9 and worst_lin <= 1e-12))


# ---------------------------------------------------------------------------
class Transitions(Topology):
    """M14 topology monitor plus velocity, position and errors on both sides of each switch."""

    def advance(self, time, old, new, dt):
        n = len(self.events)
        super().advance(time, old, new)
        if len(self.events) > n:
            e = self.events[-1]
            e["velocity"] = float((new - old) / dt)
            e["cell_fraction_after"] = float(new / self.dx - math.floor(new / self.dx))

    def attributes(self, before, after, predicted):
        if self.pending_event is not None:
            self.pending_event["error_before"] = before.tolist()
            self.pending_event["error_after"] = after.tolist()
            self.pending_event["predicted_jump"] = predicted.tolist()
        super().attributes(after - before)


def fit_deformation(phi, faces, eps, mass):
    dx = faces[1] - faces[0]

    def averages(c):
        return np.diff(-eps * np.logaddexp(0, (c - faces) / eps)) / dx

    c = brentq(lambda c: dx * averages(c).sum() - mass, faces[0], faces[-1], xtol=1e-15)
    return float(np.max(abs(phi - averages(c))))


def run(cfg, ref, turns, grid, coupled=False, limit=None, point=False, decomposition=False):
    ref_turns = [e["time"] for e in turns]
    ref_positions = [e["position"] for e in turns]
    dx = 1 / grid
    faces = np.arange(grid + 1) * dx
    n = step_count(cfg, grid)
    dt = cfg.horizon / n
    count = n if limit is None else limit
    time = np.arange(count + 1) * (cfg.horizon / n)
    hist = ref.history(time)
    s_ref = hist["position"]
    q_ref = np.vstack((hist["q1"], hist["q2"]))
    heat_ref = hist["interface_heat"]
    boundary = cfg.wall_temperature(time)
    state = initial = cfg.inventories(faces, point=point)
    exact_initial = cfg.inventories(faces)
    op = TwoSidedStefan1D(grid, dx, cfg.K, cfg.C, cfg.latent)
    coupling = FreeCoupling(faces, R.START, abs(cfg.speed0)) if coupled else None
    s = s0 = R.START
    topo = Transitions(grid, s0)
    zeros = ZeroEvents()
    wall_heat, heat = np.zeros(2), np.zeros(2)
    peak, ipeak, near = np.zeros(3), np.zeros(3), np.zeros(len(ref_turns))
    low, high = np.zeros(2), np.zeros(2)
    sign_ok = True
    eres = pres = lres = impulse = latent_err = 0.
    prev = None
    err_series = np.empty((count, 3))
    heat_series = np.empty((count, 3))
    energy_series = np.empty(count)
    front_series = np.empty((count, 3)) if coupled else None
    mass_series = np.empty(count) if coupled else None
    pos_series = np.empty(count)
    profile_at_turns = []
    turn_steps = {round(t / dt): t for t in ref_turns}
    cycle_marks = sorted({min(count, round(k / dt)) for k in range(1, int(cfg.horizon) + 1)})
    deformation = []
    for i in range(count):
        if coupling is None:
            target = s_ref[i + 1]
        else:
            target = coupling.advance(op, state, s, dt, boundary[:, i])
        update = op.advance(state, s, target, dt, boundary[:, i])
        state = update.sensible
        flux = components(update.interface_flux)
        exact = components(q_ref[:, i])
        error = flux - exact
        err_series[i] = error
        if prev is not None and topo.pending_event is not None:
            v = (q_ref[0, i] - q_ref[1, i]) / cfg.latent
            topo.attributes(prev, error, abs(v) * q_ref[:, i] * dx / (3 * cfg.alpha))
        prev = error
        peak = np.maximum(peak, [abs(error[0] / exact[0]), abs(error[1] / exact[1]), abs(error[2])])
        if ref_turns:
            dist = [abs(time[i] - t) for t in ref_turns]
            k = int(np.argmin(dist))
            if dist[k] <= WINDOW:
                near[k] = max(near[k], abs(error[2]))
            else:
                sign_ok &= bool(flux[2] * exact[2] > 0)
        else:
            sign_ok &= bool(flux[2] * exact[2] > 0)
        zeros.observe(time[i], flux[2], s)
        topo.advance(time[i + 1], s, target, dt)
        s = target
        pos_series[i] = s
        if coupling is not None:
            coupling.observe(s_ref[i + 1])
            front_series[i] = coupling.errors
            phi = coupling.phi[0]
            mass_series[i] = dx * phi.sum() - coupling.initial_mass[0] - coupling.injected[0]
        heat += dt * flux[:2]
        wall_heat += dt * np.asarray(update.boundary_flux)
        herr = components(heat - heat_ref[:, i + 1])
        heat_series[i] = herr
        ipeak = np.maximum(ipeak, abs(herr))
        impulse += update.motion_mismatch
        sensible = (state - initial).sum(axis=1)
        latent = cfg.latent * (s - s0)
        latent_err = max(latent_err, abs(latent - cfg.latent * (s_ref[i + 1] - s0)))
        e_now = abs(sensible.sum() + latent - wall_heat[0] + wall_heat[1] - (impulse if coupling is None else 0))
        energy_series[i] = e_now
        eres = max(eres, e_now)
        pres = max(pres, *abs(sensible - [wall_heat[0] - heat[0], heat[1] - wall_heat[1]]))
        lres = max(lres, update.local_residual)
        width = widths(faces, s)
        temp = np.divide(state, cfg.C[:, None] * width, out=np.zeros_like(state), where=width > 0)
        low = np.minimum(low, temp.min(axis=1))
        high = np.maximum(high, temp.max(axis=1))
        if i + 1 in turn_steps or (i + 1) in cycle_marks:
            t_here = time[i + 1]
            expected = ref.inventories(faces, t_here)
            denom = abs(expected).sum(axis=1)
            entry = dict(time=float(t_here), profile_error=(abs(state - expected).sum(axis=1) / denom).tolist())
            if i + 1 in turn_steps:
                profile_at_turns.append(entry)
            if coupling is not None and (i + 1) in cycle_marks:
                deformation.append(dict(time=float(t_here),
                                        max_shape_deviation=fit_deformation(coupling.phi[0], faces, coupling.eps[0],
                                                                            dx * coupling.phi[0].sum())))
        if not np.isfinite(temp).all() or max(eres, pres, lres) > 1e-6:
            raise RuntimeError("Nonfinite state or gross imbalance")
    if limit is not None:
        return None
    if topo.pending_event is not None:
        terminal = op.advance(state, s, s, dt, boundary[:, -1])
        after = components(terminal.interface_flux) - components(q_ref[:, -1])
        topo.attributes(prev, after, np.zeros(2))
    expected = ref.inventories(faces, cfg.horizon)
    denom = abs(expected).sum(axis=1)
    profile = abs(state - expected).sum(axis=1) / denom
    sensible_error = (state - expected).sum(axis=1) / denom
    t_all = np.linspace(0, cfg.horizon, 20001)
    walls = cfg.wall_temperature(t_all)
    x1, x2 = np.linspace(0, R.START, 2001), np.linspace(R.START, R.LENGTH, 2001)
    upper = float(max(walls[0].max(), cfg.initial_temperature(0, x1).max()))
    lower = float(min(walls[1].min(), cfg.initial_temperature(1, x2).min()))
    traj = ref.history(np.linspace(0, cfg.horizon, int(4000 * cfg.horizon) + 1))["position"]
    excursion = float(np.max(abs(traj - s0)))
    signs = [(e["sign_before"], e["sign_after"]) for e in zeros.turns]
    expected_signs = [(e["sign_before"], e["sign_after"]) for e in turns]
    turns_ok = signs == expected_signs
    errors = [e["time"] - t for e, t in zip(zeros.turns, ref_turns)] if turns_ok else []
    for e in zeros.turns:
        e["normalized_face_distance"] = face_distance(e["position"], dx)
    topo_peak = max((max(map(abs, e["flux_error_jump"])) for e in topo.events if "flux_error_jump" in e), default=0.)
    # Does the reference itself strictly traverse a face each way on this grid?
    ref_cells = np.floor(traj / dx)
    interior = face_distance_array(traj, dx) > 0
    moves = np.diff(ref_cells[interior])
    need_crossing = bool((moves > 0).any() and (moves < 0).any())
    prof_turns = max((max(p["profile_error"]) for p in profile_at_turns), default=0.0)
    checks = dict(flux=bool(np.all(peak <= [0.1, 0.1, 0.25]) and max(near, default=0) <= 0.15),
                  integrated=bool(max(ipeak) <= 0.03), signs=bool(turns_ok and sign_ok),
                  reversal=bool(turns_ok and max(map(abs, errors), default=0) <= 0.025),
                  crossing=bool(min(topo.strict_crossings) >= 1 or not need_crossing),
                  topology=topo_peak <= 0.15, energy=bool(max(eres, pres, lres) <= 1e-9),
                  latent=bool(latent_err <= (1e-11 if coupling is None else 0.05 * cfg.latent * excursion)),
                  profile=bool(max(profile) <= 0.03 and prof_turns <= 0.03),
                  sensible=bool(max(abs(sensible_error)) <= 0.02),
                  bounded=bool(low[0] >= -1e-9 and high[1] <= 1e-9 and high[0] <= upper + 1e-9
                               and low[1] >= lower - 1e-9))
    if point:
        checks = {}
    # Initial-flux diagnostics ------------------------------------------------
    t_e = 10 * dx * dx / min(cfg.alpha)
    early = time[:count] <= t_e
    V0 = control_widths(s0, dx)
    u2 = interface_curvature(ref, 0.0)
    diag = dict(early_window=t_e, initial_error=err_series[0].tolist(),
                predicted_initial_error=[float(cfg.K[0] * u2[0] * V0[0] / 3), float(cfg.K[1] * u2[1] * V0[1] / 3)],
                control_widths_cells=(V0 / dx).tolist(),
                max_early_error=np.max(abs(err_series[early]), axis=0).tolist(),
                max_post_error=np.max(abs(err_series[~early]), axis=0).tolist() if (~early).any() else None,
                integrated_early_net=float(dt * err_series[early, 2].sum()),
                terminal_heat_error=heat_series[-1].tolist(),
                max_heat_error=ipeak.tolist())
    if decomposition:
        diag["decomposition"] = decompose(cfg, ref, grid, time, err_series, pos_series, dt)
    row = dict(config=cfg.name, grid=grid, dx=dx, steps=n, dt=dt, coupled=coupled, point_initialisation=point,
               checks=checks, reference_turns=ref_turns,
               reference_face_distances=[face_distance(x, dx) for x in ref_positions],
               reference_traverses_both_ways=need_crossing, turns=zeros.turns, reversal_error_s=errors,
               zero_contacts=zeros.contacts + [float(t) for t, _ in zeros.zeros],
               strict_crossings=topo.strict_crossings, raw_index_switches=topo.raw_crossings,
               merged_switches=topo.merged_switches, peak_topology_flux_error_jump=topo_peak,
               topology_near_turns=[topo.near_turn(t) for t in ref_turns],
               peak_flux_errors=peak.tolist(), near_turn_net_error=near.tolist(),
               peak_integrated_errors=ipeak.tolist(), sensible_error=sensible_error.tolist(),
               profile_error=profile.tolist(), profile_error_at_turns=profile_at_turns,
               initial_energy_offset=(initial - exact_initial).sum(axis=1).tolist(),
               max_latent_error=latent_err, excursion=excursion, motion_impulse=impulse,
               max_energy_residual=eres, max_phase_residual=pres, max_local_residual=lres,
               temperature_minimum=low.tolist(), temperature_maximum=high.tolist(), temperature_envelope=[upper, lower],
               initial_flux=diag,
               transitions=summarize_transitions(topo.events, ref_turns),
               cycles=cycles(cfg, time[1:count + 1], err_series, heat_series, energy_series, front_series,
                             mass_series, ref_turns, zeros.turns, dt, deformation))
    if coupling is not None:
        expected_motion = [1]
        for _ in turns:
            expected_motion.append(-expected_motion[-1])
        row["front_diagnostics"], phase_checks = coupling.results(dx, excursion, expected_motion)
        row["front_diagnostics"]["shape_deviation"] = deformation
        checks.update(phase_checks)
        if cfg.horizon >= 3 and not point:
            checks["growth"] = not row["cycles"]["superlinear_flag"]
    return row


def face_distance_array(x, dx):
    return abs(x / dx - np.round(x / dx))


def decompose(cfg, ref, grid, time, err_series, pos_series, dt):
    """Split the production flux error into reconstruction (exact averages) and state parts."""
    dx = 1 / grid
    faces = np.arange(grid + 1) * dx
    op = TwoSidedStefan1D(grid, dx, cfg.K, cfg.C, cfg.latent)
    count = len(err_series)
    picks = np.unique(np.concatenate(([0, 1, 2, 3, 5, 8], np.geomspace(1, count - 1, 40).astype(int))))
    rows = []
    for i in picks:
        t = time[i]
        s = float(ref.position(t)[0])
        exact_state = ref.inventories(faces, t)
        recon = op.advance(exact_state, s, s, dt, cfg.wall_temperature(t)).interface_flux
        h = ref.history(np.array([t]))
        q = np.array([h["q1"][0], h["q2"][0]])
        V = control_widths(s, dx)
        u2 = interface_curvature(ref, t)
        rows.append(dict(time=float(t), total=err_series[i, :2].tolist(),
                         reconstruction=(np.array(recon) - q).tolist(),
                         predicted=(cfg.K * u2 * V / 3 * np.array([1, 1])).tolist(),
                         control_widths_cells=(V / dx).tolist(), curvature=u2.tolist()))
    return rows


def summarize_transitions(events, ref_turns):
    merged = [e for e in events if any(e["merged_changes"])]
    jumps = [max(map(abs, e["flux_error_jump"])) for e in merged if "flux_error_jump" in e]
    ratio = []
    for e in merged:
        if "flux_error_jump" in e and "predicted_jump" in e and max(e["predicted_jump"]) > 1e-9:
            # Compare the jump of each phase whose group changed with |v| q dx / (3 alpha).
            for j in (0, 1):
                if e["merged_changes"][j] and e["predicted_jump"][j] > 1e-9:
                    ratio.append(abs(e["flux_error_jump"][j]) / e["predicted_jump"][j])
    near = [e for e in merged if ref_turns and min(abs(e["time"] - t) for t in ref_turns) <= WINDOW]
    return dict(events=len(events), merged_events=len(merged), max_merged_jump=max(jumps, default=0.0),
                jump_to_prediction_ratio=[float(np.min(ratio)), float(np.median(ratio)), float(np.max(ratio))]
                if ratio else None,
                near_turn_merged_events=len(near),
                near_turn=[dict(time=e["time"], velocity=e.get("velocity"), cell_fraction=e.get("cell_fraction_after"),
                                merged_changes=e["merged_changes"], error_before=e.get("error_before"),
                                error_after=e.get("error_after")) for e in near][:12],
                sample=[{k: e.get(k) for k in ("time", "velocity", "cell_fraction_after", "merged_changes",
                                               "error_before", "error_after", "predicted_jump")}
                        for e in merged[:: max(1, len(merged) // 12)]])


def cycles(cfg, times, err, heat, energy, front, mass, ref_turns, num_turns, dt, deformation):
    """Per forcing period [k-1, k) and per half-cycle between reference turns."""
    def segment(lo, hi):
        m = (times > lo) & (times <= hi + 1e-12)
        if not m.any():
            return None
        idx = np.flatnonzero(m)
        out = dict(start=float(lo), end=float(hi),
                   max_abs_net_flux_error=float(np.max(abs(err[m, 2]))),
                   signed_heat_increment=(heat[idx[-1]] - (heat[idx[0] - 1] if idx[0] > 0 else 0 * heat[0])).tolist(),
                   abs_heat_increment=float(dt * np.sum(abs(err[m, 2]))),
                   max_energy_residual=float(np.max(energy[m])))
        if front is not None:
            out.update(max_front_errors=np.max(abs(front[m]), axis=0).tolist(),
                       endpoint_front_errors=front[idx[-1]].tolist(),
                       max_mass_closure=float(np.max(abs(mass[m]))))
        return out
    periods = [segment(k - 1, min(k, cfg.horizon)) for k in range(1, math.ceil(cfg.horizon - 1e-9) + 1)]
    bounds = [0.0, *ref_turns, cfg.horizon]
    halves = [segment(a, b) for a, b in zip(bounds[:-1], bounds[1:])]
    complete = [p for p in periods if p and p["end"] - p["start"] > 0.999]
    flag = False
    if front is not None and len(complete) >= 3:
        e = [p["max_front_errors"][2] for p in complete]
        inc = np.diff(e)
        flag = bool(e[-1] > 1e-6 and np.all(inc > 0) and inc[-1] > 2 * inc[0])
    return dict(periods=periods, half_cycles=halves, superlinear_flag=flag,
                reversal_errors=[n["time"] - t for n, t in zip(num_turns, ref_turns)])


# ---------------------------------------------------------------------------
def references(data, names):
    out = {}
    for name in names:
        cfg = R.CONFIGS[name]
        grids = grids_for(cfg)
        ref, q = R.qualify(cfg, grids)
        out[name] = (cfg, ref, q)
    return out


def grids_for(cfg):
    if cfg is B0L:
        return PRINCIPAL + FINE_ALIGN
    if cfg in SECONDARY_CONFIGS:
        return SECONDARY
    return DIAGNOSTIC


def plan(stage):
    """Ordered (config, grid, coupled, point, decomposition) cases by preregistered priority."""
    if stage == "C":
        cases = [(c, g, coupled, False, True) for c in (CQ, CL) for g in DIAGNOSTIC for coupled in (False, True)]
        cases += [(CQ, g, False, True, False) for g in DIAGNOSTIC]
        return cases
    coupled = stage in ("E", "F")
    if stage == "F":
        return [(B0L, g, c, False, False) for g in FINE_ALIGN for c in (False, True)]
    cases = [(B0L, g, coupled, False, False) for g in PRINCIPAL]
    cases += [(c, g, coupled, False, False) for c in SECONDARY_CONFIGS for g in SECONDARY]
    return cases


def campaign(stage, cap):
    data = dict(provenance=provenance()) if stage == "A" else json.loads(OUT.read_text())
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage CPU cap reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        gate = dict(C="stage_A_pass", D="gate_pass", E="stage_D_principal_pass", F="stage_E_principal_pass")[stage] \
            if stage != "A" else None
        if gate and not data.get(gate):
            raise RuntimeError(f"Gate {gate} closed")
        data[f"stage_{stage}_provenance"] = provenance()
        if stage == "A":
            refs = references(data, R.CONFIGS)
            data["benchmarks"] = R.benchmarks()
            data["static_identity"] = static_identity()
            data["stage_A"] = {n: q for n, (_, _, q) in refs.items()}
            for n, (cfg, ref, q) in refs.items():
                q["trajectory"] = {k: v.tolist() for k, v in ref.history(
                    np.linspace(0, cfg.horizon, int(50 * cfg.horizon) + 1)).items()
                    if k in ("position", "q1", "q2", "wall0", "wallL")}
                q["turn_face_distances"] = {str(g): [face_distance(e["position"], 1 / g) for e in q["physical"]["turns"]]
                                            for g in grids_for(cfg)}
            data["stage_A_pass"] = bool(all(q["passed"] for _, _, q in refs.values())
                                        and all(b["passed"] for b in data["benchmarks"].values())
                                        and data["static_identity"]["passed"])
            return
        cases = plan(stage)
        names = sorted({c.name for c, *_ in cases})
        refs = {}
        for n in names:
            # Re-solve the frozen reference configuration; it must reproduce its Stage A turns.
            cfg = R.CONFIGS[n]
            ref = R.solve(cfg)
            q = data["stage_A"][n]
            turns = ref.turns()
            same = ([[e["sign_before"], e["sign_after"]] for e in turns] == [list(x) for x in q["physical"]["signs"]]
                    and len(turns) == len(q["physical"]["turns"]) and all(
                abs(a["time"] - b["time"]) <= 1e-12 and abs(a["position"] - b["position"]) <= 1e-12
                for a, b in zip(turns, q["physical"]["turns"])))
            if not (q["passed"] and same):
                raise RuntimeError(f"Reference {n} did not reproduce its Stage A qualification")
            refs[n] = (cfg, ref, dict(q, physical=dict(q["physical"], turns=turns)))
        # 400-step pilot per mode on the most expensive case of this stage.
        rate, pilots = {}, []
        for mode in sorted({c[2] for c in cases}):
            cfg, grid = max(((c[0], c[1]) for c in cases if c[2] == mode), key=lambda c: step_count(*c))
            tick = process_time()
            run(cfg, refs[cfg.name][1], refs[cfg.name][2]["physical"]["turns"], grid, mode, limit=400)
            rate[mode] = (process_time() - tick) / 400
            pilots.append(dict(case=[cfg.name, grid, mode], cpu_per_step=rate[mode]))
        projection = 1.5 * sum(rate[c[2]] * step_count(c[0], c[1]) for c in cases)
        data[f"pilot_{stage}"] = dict(pilots=pilots, projection_cpu_seconds=projection, cap_cpu_seconds=cap)
        rows = data[f"stage_{stage}"] = []
        executed, unexecuted, failed_configs = [], [], set()
        prior = {r["config"]: True for r in data.get("stage_D", [])}
        for r in data.get("stage_D", []):
            prior[r["config"]] &= all(r["checks"].values())
        for case in cases:
            cfg, grid, coupled, point, dec = case
            if stage in ("E", "F") and not prior.get(cfg.name, False):
                unexecuted.append([cfg.name, grid, coupled, point, "prescribed-motion gate not passed"])
                continue
            if cfg.name in failed_configs:
                unexecuted.append([cfg.name, grid, coupled, point, "earlier case of this configuration failed"])
                continue
            remaining = cap - (process_time() - start)
            need = 1.5 * rate[coupled] * step_count(cfg, grid)
            if need > remaining:
                unexecuted.append([cfg.name, grid, coupled, point, "budget"])
                continue
            ref, q = refs[cfg.name][1], refs[cfg.name][2]
            row = run(cfg, ref, q["physical"]["turns"], grid, coupled, point=point, decomposition=dec)
            rows.append(row)
            executed.append([cfg.name, grid, coupled, point])
            save(data)
            ok = all(row["checks"].values())
            print(stage, cfg.name, grid, "coupled" if coupled else "prescribed", "point" if point else "", ok,
                  flush=True)
            if not ok and stage != "C":
                failed_configs.add(cfg.name)
                data.setdefault(f"failures_{stage}", []).append(
                    f"{cfg.name} N={grid} failed {[k for k, v in row['checks'].items() if not v]}")
        data[f"unexecuted_{stage}"] = unexecuted
        passed = [r for r in rows if all(r["checks"].values())]
        principal = [r for r in rows if r["config"] == "B0L" and r["grid"] in PRINCIPAL]
        data[f"stage_{stage}_principal_pass"] = bool(len(principal) == len(PRINCIPAL)
                                                     and all(all(r["checks"].values()) for r in principal))
        data[f"stage_{stage}_pass"] = bool(not unexecuted and len(passed) == len(rows) == len(cases))
        if stage == "C":
            data["gate_pass"] = bool(data["stage_A_pass"] and gate_C(rows))
    except (RuntimeError, TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data[f"stage_{stage}_cpu"] = process_time() - start
        save(data)


def gate_C(rows):
    """Initial-flux procedure gate: t=0 errors match the derived reconstruction error on every grid."""
    worst = 0.0
    for r in rows:
        if r["point_initialisation"]:
            continue
        e0 = np.array(r["initial_flux"]["initial_error"][:2])
        p = np.array(r["initial_flux"]["predicted_initial_error"])
        worst = max(worst, float(np.max(abs(e0 - p))))
    return worst <= 1e-9


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("A", "C", "D", "E", "F"))
    parser.add_argument("--cpu-cap", type=float, required=True)
    args = parser.parse_args()
    campaign(args.stage, args.cpu_cap)
