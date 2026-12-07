"""M11 prescribed-motion audit. Run with python -m scripts.heatflux_audit.m11."""
import argparse
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np

from ._common import RESULTS, provenance
from .neumann import ALPHA, C, FAR, K, LATENT, LENGTH, WALL, NeumannReference
from src.two_sided_stefan import TwoSidedStefan1D

GRIDS = (32, 64, 128)
OFFSETS = (0, 0.25, 0.5)
HORIZON = 0.375
OUT = Path(RESULTS) / "milestone_11.json"


def save(data):
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1, default=float, allow_nan=False) + "\n")
    os.replace(tmp, OUT)


def step_count(resolution):
    return math.ceil(HORIZON * max(ALPHA) * resolution**2 / 0.08)


def components(pair):
    return np.array([pair[0], pair[1], pair[0] - pair[1]])


def widths(faces, position):
    return np.diff(np.vstack((np.minimum(faces, position), np.maximum(faces, position))), axis=1)


def run(resolution, offset, limit=None, coupling=None):
    ref = NeumannReference()
    n = 2 * resolution
    dx = 1 / resolution
    faces = dx * np.arange(n + 1)
    op = TwoSidedStefan1D(n, dx, K, C, LATENT)
    start_position = 0.5 + offset * dx
    start_time = (start_position / ref.front_coefficient)**2
    initial = ref.inventories(faces, start_time)
    energy = initial.copy()
    s = start_position
    steps = step_count(resolution)
    dt = HORIZON / steps
    state = coupling(faces, s, ref.speed(start_time)) if coupling else None
    interface_heat = np.zeros(2)
    boundary_heat = np.zeros(2)
    peak_error = np.zeros(3)
    minimum = np.array([0.0, 0.0])
    maximum = np.array([0.0, 0.0])
    mismatch = max_global = max_phase = max_local = latent_error = 0.0
    lowest_speed = np.inf
    crossings = [0, 0]
    for index in range(steps if limit is None else limit):
        t = start_time + index * dt
        t_next = start_time + (index + 1) * dt
        boundary = ref.boundary(t)
        target = ref.position(t_next)
        exact_flux = ref.interface_flux(t)
        if state is not None:
            target = state.advance(op, energy, s, dt, boundary, exact_flux)
        step = op.advance(energy, s, target, dt, boundary)
        energy = step.sensible
        interface_heat += dt * np.asarray(step.interface_flux)
        boundary_heat += dt * np.asarray(step.boundary_flux)
        mismatch += step.motion_mismatch
        peak_error = np.maximum(peak_error, abs(components(step.interface_flux) / components(exact_flux) - 1))
        lowest_speed = min(lowest_speed, step.stefan_velocity)
        phase_heat = np.array([boundary_heat[0] - interface_heat[0], interface_heat[1] - boundary_heat[1]])
        sensible = np.sum(energy - initial, axis=1)
        latent = LATENT * (target - start_position)
        max_global = max(max_global, abs(sensible.sum() + latent - (boundary_heat[0] - boundary_heat[1])
                                         - (mismatch if state is None else 0)))
        max_phase = max(max_phase, *abs(sensible - phase_heat))
        max_local = max(max_local, step.local_residual)
        latent_error = max(latent_error, abs(latent - LATENT * (ref.position(t_next) - start_position)))
        width = widths(faces, target)
        temperatures = np.divide(energy, C[:, None] * width, out=np.zeros_like(energy), where=width > 0)
        minimum = np.minimum(minimum, temperatures.min(axis=1))
        maximum = np.maximum(maximum, temperatures.max(axis=1))
        frames = math.floor(target / dx) - math.floor(s / dx)
        crossings[0] += max(0, frames)
        crossings[1] += max(0, -frames)
        s = target
        if max(max_global, max_phase, max_local) > 1e-6 or not np.isfinite(temperatures).all():
            raise RuntimeError("Gross energy defect or nonfinite temperature")

    if limit is not None:
        return

    end_time = start_time + HORIZON
    expected = ref.inventories(faces, end_time)
    exact_interface = ref.interface_heat(start_time, end_time)
    integrated = components(interface_heat - exact_interface) / components(exact_interface)
    profile = np.sum(abs(energy - expected), axis=1) / np.sum(abs(expected), axis=1)
    sensible_error = np.sum(energy - expected, axis=1) / abs(np.sum(expected - initial, axis=1))
    exact_displacement = ref.position(end_time) - start_position
    checks = dict(positive_speed=lowest_speed > 0,
                  peak=bool(np.all(peak_error <= [0.15, 0.15, 0.20])),
                  integrated=bool(np.all(abs(integrated) <= [0.04, 0.04, 0.05])),
                  profile=bool(max(profile) <= 0.02), sensible=bool(max(abs(sensible_error)) <= 0.08),
                  bounds=bool(np.all(minimum >= np.array([0, FAR]) - 1e-9)
                              and np.all(maximum <= np.array([WALL, 0]) + 1e-9)),
                  crossings=crossings[0] >= 1 and crossings[1] == 0,
                  conservation=max(max_global, max_phase, max_local) <= 1e-9)
    row = dict(resolution=resolution, offset=offset, start_time=start_time, steps=steps, dt=dt,
               temperature_minimum=minimum.tolist(), temperature_maximum=maximum.tolist(), crossings=crossings,
               peak_relative_flux_error=peak_error.tolist(), integrated_relative_flux_error=integrated.tolist(),
               integrated_flux_error=components(interface_heat - exact_interface).tolist(),
               relative_profile_error=profile.tolist(), relative_sensible_change_error=sensible_error.tolist(),
               initial_sensible=initial.sum(axis=1).tolist(), terminal_sensible=energy.sum(axis=1).tolist(),
               exact_terminal_sensible=expected.sum(axis=1).tolist(), boundary_heat=boundary_heat.tolist(),
               exact_boundary_heat=ref.boundary_heat(start_time, end_time).tolist(),
               interface_heat=interface_heat.tolist(), exact_interface_heat=exact_interface.tolist(),
               motion_mismatch=mismatch, latent_energy=LATENT * (s - start_position),
               latent_energy_max_error=latent_error, max_global_residual=max_global,
               max_phase_residual=max_phase, max_local_residual=max_local, minimum_speed=lowest_speed,
               exact_displacement=exact_displacement, checks=checks,
               last_step_flux=list(step.interface_flux), last_step_reference_flux=exact_flux.tolist(),
               last_step_stefan_speed=step.stefan_velocity,
               last_step_reference_speed=ref.speed(start_time + (steps - 1) * dt))
    if state is None:
        checks["latent"] = latent_error <= 1e-11
    else:
        row.update(state.summary(s, ref.position(end_time), exact_displacement, dx))
    return row


def refinement(rows, grids):
    fields = ("peak_relative_flux_error", "integrated_relative_flux_error",
              "relative_profile_error", "relative_sensible_change_error")
    result = {}
    for grid in grids:
        cases = [case for case in rows if case["resolution"] == grid]
        result[grid] = {key: float(np.max(np.abs([case[key] for case in cases]))) for key in fields}
        result[grid]["alignment_spread"] = np.ptp([case[fields[1]] for case in cases], axis=0).tolist()
    finest, coarsest = result[grids[-1]], result[grids[0]]
    checks = {key: finest[key] < coarsest[key] for key in fields}
    checks["alignment"] = max(finest["alignment_spread"]) <= max(max(coarsest["alignment_spread"]), 0.005)
    return result, checks


def stage_a(cap):
    data = dict(provenance=provenance(), stage_A=[])
    start = process_time()
    def timeout(*_):
        raise TimeoutError("Stage A budget exhausted")
    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        ref = NeumannReference()
        t0 = (0.5 / ref.front_coefficient)**2
        audit = ref.audit(t0, t0 + HORIZON)
        data["reference"] = audit
        data["reference_pass"] = (max(abs(audit["root_residual"]), abs(audit["jump_residual"]),
                                      *map(abs, audit["phase_balance_residual"])) <= 1e-11
                                  and 0.2 <= audit["right_to_left_interface_flux_ratio"] <= 0.8)
        if not data["reference_pass"]:
            return
        pilot_start = process_time()
        run(128, 0.5, limit=200)
        time = process_time() - pilot_start
        projection = 1.5 * time / 200 * len(OFFSETS) * sum(map(step_count, GRIDS))
        data["pilot"] = dict(cpu_seconds=time, projected_stage_A_cpu=projection)
        if process_time() - start + projection > cap:
            raise TimeoutError("Stage A projection exceeds allocated budget")
        campaign_start = process_time()
        for grid in GRIDS:
            for offset in OFFSETS:
                data["stage_A"].append(run(grid, offset))
                save(data)
            print("Stage A", grid, flush=True)
        data["stage_A_cpu"] = process_time() - campaign_start
        data["refinement_A"], data["refinement_A_checks"] = refinement(data["stage_A"], GRIDS)
        data["stage_A_numerical_pass"] = (all(all(row["checks"].values()) for row in data["stage_A"])
                                          and all(data["refinement_A_checks"].values()))
    except (TimeoutError, RuntimeError) as exc:
        data["stopped_A"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["stage_A_total_cpu"] = process_time() - start
        save(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-cap", type=float, required=True)
    stage_a(parser.parse_args().cpu_cap)
