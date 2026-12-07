"""M15 forward free-boundary verification: reference qualification and production comparisons.

Run from the repository root:

    .venv/bin/python -m scripts.heatflux_audit.m15 A --cpu-cap 60
    .venv/bin/python -m scripts.heatflux_audit.m15 B --cpu-cap <remaining>
    .venv/bin/python -m scripts.heatflux_audit.m15 C --cpu-cap <remaining>
"""
import argparse
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np

from ._common import RESULTS, provenance
from . import m15_reference as R
from . import repeated_reference
from .m11 import components, widths
from .m13_coupled import ReversalCoupling
from .m14 import TURN_WINDOW, Topology, ZeroEvents, face_distance
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS) / "milestone_15.json"
LEVELS = ((32, 33, 35), (64, 66, 70), (128, 132, 140))
GRIDS = tuple(n for level in LEVELS for n in level)
PILOT_GRID, PILOT_STEPS = 140, 400

# The M14 topology monitor builds its cut-cell operators from the M14 constants.
assert (np.array_equal(repeated_reference.K, R.K) and np.array_equal(repeated_reference.C, R.C)
        and repeated_reference.LATENT == R.LATENT and R.LENGTH == 1.0)


def save(data):
    temp = OUT.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=1, default=float, allow_nan=False) + "\n")
    os.replace(temp, OUT)


def step_count(grid):
    return math.ceil(R.HORIZON * max(R.ALPHA) * grid**2 / 0.075)


class FreeCoupling(ReversalCoupling):
    """Existing opt-in logistic coupling driven only by the computed jump.

    The second (comparator) phase row receives a zero rate, so no reference
    flux, trajectory or reversal schedule enters the coupled computation.
    """

    def advance(self, operator, energy, position, dt, boundary):
        return super().advance(operator, energy, position, dt, boundary, (0.0, 0.0))

    def results(self, dx, excursion, expected_motion):
        report, checks = super().results(dx)
        allowance = 0.05 * excursion
        checks.update(mass_reversal=self.motion_directions == expected_motion,
                      E1=bool(self.peak_errors[0] <= 0.5 * dx + allowance),
                      E2=bool(self.peak_errors[2] <= allowance))
        return report, checks


def envelope():
    """Physical temperature envelope from walls and initial data (maximum principle)."""
    t = np.linspace(0, R.HORIZON, 20001)
    walls = R.wall_temperature(t)
    x1, x2 = np.linspace(0, R.START, 2001), np.linspace(R.START, R.LENGTH, 2001)
    upper = max(walls[0].max(), R.initial_temperature(0, x1).max())
    lower = min(walls[1].min(), R.initial_temperature(1, x2).min())
    return float(upper), float(lower)


def run(ref, ref_turns, ref_positions, grid, coupled=False, limit=None):
    dx = 1 / grid
    faces = np.arange(grid + 1) * dx
    n = step_count(grid)
    dt = R.HORIZON / n
    count = n if limit is None else limit
    time = np.arange(count + 1) * (R.HORIZON / n)
    hist = ref.history(time)
    s_ref = hist["position"]
    q_ref = np.vstack((hist["q1"], hist["q2"]))
    heat_ref = hist["interface_heat"]
    boundary = R.wall_temperature(time)          # physical data, identical in B and C
    state = initial = R.initial_inventories(faces)
    op = TwoSidedStefan1D(grid, dx, R.K, R.C, R.LATENT)
    coupling = FreeCoupling(faces, R.START, R.INITIAL_SPEED) if coupled else None
    s = s0 = R.START
    topology = Topology(grid, s0)
    zeros = ZeroEvents()
    wall_heat, heat = np.zeros(2), np.zeros(2)
    peak, integrated_peak, near_peak = np.zeros(3), np.zeros(3), np.zeros(len(ref_turns))
    low, high = np.zeros(2), np.zeros(2)
    sign_ok = True
    energy_residual = local_residual = phase_residual = impulse = latent_error = position_error = 0.
    previous_error = None
    snapshots = []
    marks = {round(t / dt) for t in (0, *ref_turns, R.HORIZON / 2, R.HORIZON)}
    for i in range(count):
        target = s_ref[i + 1] if coupling is None else coupling.advance(op, state, s, dt, boundary[:, i])
        update = op.advance(state, s, target, dt, boundary[:, i])
        state = update.sensible
        flux = components(update.interface_flux)
        exact = components(q_ref[:, i])
        error = flux - exact
        if previous_error is not None:
            topology.attributes(error - previous_error)
        previous_error = error
        peak = np.maximum(peak, [abs(error[0] / exact[0]), abs(error[1] / exact[1]), abs(error[2])])
        distance = [abs(time[i] - t) for t in ref_turns]
        nearest = int(np.argmin(distance))
        if distance[nearest] <= TURN_WINDOW:
            near_peak[nearest] = max(near_peak[nearest], abs(error[2]))
        else:
            sign_ok &= bool(flux[2] * exact[2] > 0)
        zeros.observe(time[i], flux[2], s)
        topology.advance(time[i + 1], s, target)
        if i in marks:
            snapshots.append(dict(time=time[i], position=s, reference_position=s_ref[i],
                                  speed=update.stefan_velocity, flux=flux.tolist(), reference_flux=exact.tolist()))
        s = target
        if coupling is not None:
            coupling.observe(s_ref[i + 1])
        position_error = max(position_error, abs(s - s_ref[i + 1]))
        heat += dt * flux[:2]
        wall_heat += dt * np.asarray(update.boundary_flux)
        integrated_peak = np.maximum(integrated_peak, abs(components(heat - heat_ref[:, i + 1])))
        impulse += update.motion_mismatch
        sensible = (state - initial).sum(axis=1)
        latent = R.LATENT * (s - s0)
        latent_error = max(latent_error, abs(latent - R.LATENT * (s_ref[i + 1] - s0)))
        energy_residual = max(energy_residual, abs(sensible.sum() + latent - wall_heat[0] + wall_heat[1]
                                                   - (impulse if coupling is None else 0)))
        phase_residual = max(phase_residual, *abs(sensible - [wall_heat[0] - heat[0], heat[1] - wall_heat[1]]))
        local_residual = max(local_residual, update.local_residual)
        width = widths(faces, s)
        temp = np.divide(state, R.C[:, None] * width, out=np.zeros_like(state), where=width > 0)
        low = np.minimum(low, temp.min(axis=1))
        high = np.maximum(high, temp.max(axis=1))
        if not np.isfinite(temp).all() or max(energy_residual, phase_residual, local_residual) > 1e-6:
            raise RuntimeError("Nonfinite state or gross imbalance")
    if limit is not None:
        return None
    if topology.pending_event is not None:
        terminal = op.advance(state, s, s, dt, boundary[:, -1])
        topology.attributes(components(terminal.interface_flux) - components(q_ref[:, -1]) - previous_error)
    expected = ref.inventories(faces, R.HORIZON)
    denom = abs(expected).sum(axis=1)
    profile = abs(state - expected).sum(axis=1) / denom
    sensible_error = (state - expected).sum(axis=1) / denom
    upper, lower = envelope()
    signs = [(e["sign_before"], e["sign_after"]) for e in zeros.turns]
    turns_ok = signs == R.EXPECTED_SIGNS
    errors = [e["time"] - t for e, t in zip(zeros.turns, ref_turns)] if turns_ok else []
    for event in zeros.turns:
        event["normalized_face_distance"] = face_distance(event["position"], dx)
    topology_peak = max((max(map(abs, e["flux_error_jump"])) for e in topology.events if "flux_error_jump" in e),
                        default=0.0)
    excursion = float(ref.history(np.linspace(0, R.HORIZON, 4401))["position"].max() - s0)
    checks = dict(flux=bool(np.all(peak <= [0.1, 0.1, 0.25]) and max(near_peak) <= 0.15),
                  integrated=bool(max(integrated_peak) <= 0.03),
                  signs=bool(turns_ok and sign_ok),
                  reversal=bool(turns_ok and max(map(abs, errors)) <= 0.025),
                  crossing=min(topology.strict_crossings) >= 1, topology=topology_peak <= 0.15,
                  energy=bool(max(energy_residual, phase_residual, local_residual) <= 1e-9),
                  latent=bool(latent_error <= (1e-11 if coupling is None else 0.05 * R.LATENT * excursion)),
                  profile=bool(max(profile) <= 0.03), sensible=bool(max(abs(sensible_error)) <= 0.02),
                  bounded=bool(low[0] >= -1e-9 and high[1] <= 1e-9
                               and high[0] <= upper + 1e-9 and low[1] >= lower - 1e-9))
    row = dict(grid=grid, dx=dx, steps=n, dt=dt, coupled=coupled, checks=checks,
               reference_turns=list(ref_turns),
               reference_face_distances=[face_distance(x, dx) for x in ref_positions],
               turns=zeros.turns, reversal_error_s=errors,
               zero_contacts=zeros.contacts + [float(t) for t, _ in zeros.zeros],
               strict_crossings=topology.strict_crossings, raw_index_switches=topology.raw_crossings,
               merged_switches=topology.merged_switches, topology_events=topology.events,
               topology_near_turns=[topology.near_turn(t) for t in ref_turns],
               peak_topology_flux_error_jump=topology_peak,
               peak_flux_errors=peak.tolist(), near_turn_net_error=near_peak.tolist(),
               peak_integrated_errors=integrated_peak.tolist(),
               terminal_heat_error=components(heat - heat_ref[:, -1]).tolist(),
               wall_heat=wall_heat.tolist(), interface_heat=heat.tolist(),
               sensible_error=sensible_error.tolist(), profile_error=profile.tolist(),
               terminal_sensible=state.sum(axis=1).tolist(), reference_terminal_sensible=expected.sum(axis=1).tolist(),
               max_latent_error=latent_error, max_position_error=position_error, latent_excursion=R.LATENT * excursion,
               motion_impulse=impulse, max_energy_residual=energy_residual, max_phase_residual=phase_residual,
               max_local_residual=local_residual, temperature_minimum=low.tolist(), temperature_maximum=high.tolist(),
               temperature_envelope=[upper, lower], snapshots=snapshots)
    if coupling is not None:
        expected_motion = [1, -1, 1]
        row["front_diagnostics"], phase_checks = coupling.results(dx, excursion, expected_motion)
        checks.update(phase_checks)
    return row



def refinement(rows):
    out = []
    for level in LEVELS:
        group = [r for r in rows if r["grid"] in level]
        if len(group) != len(level):
            continue
        entry = dict(grids=list(level),
                     max_abs_reversal_error=[max(abs(r["reversal_error_s"][k]) for r in group) for k in (0, 1)],
                     reversal_error_spread=[float(np.ptp([r["reversal_error_s"][k] for r in group])) for k in (0, 1)],
                     peak_flux_errors=np.max([r["peak_flux_errors"] for r in group], axis=0).tolist(),
                     peak_integrated_errors=np.max([r["peak_integrated_errors"] for r in group], axis=0).tolist(),
                     max_profile_error=float(max(max(r["profile_error"]) for r in group)),
                     max_energy_residual=float(max(r["max_energy_residual"] for r in group)))
        if group[0]["coupled"]:
            fd = [r["front_diagnostics"] for r in group]
            entry.update(max_front_errors=np.max([f["max_absolute_errors"] for f in fd], axis=0).tolist(),
                         terminal_front_spread=np.ptp([f["terminal_errors"] for f in fd], axis=0).tolist())
        out.append(entry)
    return out


def campaign(stage, cap):
    data = dict(provenance=provenance()) if stage == "A" else json.loads(OUT.read_text())
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage CPU cap reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        if stage == "B" and not data.get("stage_A_pass"):
            raise RuntimeError("Stage A gate closed")
        if stage == "C" and not data.get("stage_B_pass"):
            raise RuntimeError("Stage B gate closed")
        data[f"stage_{stage}_provenance"] = provenance()
        faces = {g: np.arange(g + 1) / g for g in GRIDS}
        ref, qualification = R.qualify(faces)
        turns = qualification["physical"]["turns"]
        ref_turns = [e["time"] for e in turns]
        ref_positions = [e["position"] for e in turns]
        if stage == "A":
            qualification["turn_face_distances"] = {
                str(g): [face_distance(x, 1 / g) for x in ref_positions] for g in GRIDS}
            qualification["trajectory"] = {k: v.tolist() for k, v in ref.history(np.linspace(0, R.HORIZON, 111)).items()
                                           if k in ("position", "q1", "q2", "wall0", "wallL")}
            qualification["trajectory"]["sensible"] = [ref.sensible(t).tolist() for t in np.linspace(0, R.HORIZON, 111)]
            qualification["profiles"] = {f"{t:g}": ref.temperature(np.linspace(0, 1, 41), t).tolist()
                                         for t in (0, *ref_turns, R.HORIZON)}
            data["stage_A"] = qualification
            data["stage_A_pass"] = qualification["passed"]
            return
        if not qualification["passed"]:
            raise RuntimeError("Reference requalification failed")
        coupled = stage == "C"
        tick = process_time()
        run(ref, ref_turns, ref_positions, PILOT_GRID, coupled, limit=PILOT_STEPS)
        pilot = process_time() - tick
        projection = 1.5 * pilot / PILOT_STEPS * sum(map(step_count, GRIDS))
        data[f"pilot_{stage}"] = dict(grid=PILOT_GRID, steps=PILOT_STEPS, cpu_seconds=pilot,
                                      projection_cpu_seconds=projection, cap_cpu_seconds=cap)
        if projection + process_time() - start > cap:
            raise TimeoutError("Pilot projection exceeds the stage CPU allowance")
        rows = data[f"stage_{stage}"] = []
        for grid in GRIDS:
            rows.append(run(ref, ref_turns, ref_positions, grid, coupled))
            save(data)
            print(stage, grid, all(rows[-1]["checks"].values()), flush=True)
            if not all(rows[-1]["checks"].values()):
                break
        data[f"refinement_{stage}"] = refinement(rows)
        data[f"stage_{stage}_pass"] = len(rows) == len(GRIDS) and all(all(r["checks"].values()) for r in rows)
    except (RuntimeError, TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data[f"stage_{stage}_cpu"] = process_time() - start
        save(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("A", "B", "C"))
    parser.add_argument("--cpu-cap", type=float, required=True)
    args = parser.parse_args()
    campaign(args.stage, args.cpu_cap)
