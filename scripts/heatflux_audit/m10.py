"""Preregistered isolated two-sided verification. Run with python -m scripts.heatflux_audit.m10."""
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np

from ._common import RESULTS, provenance
from src.cutcell_stefan import CutCellStefan1D
from src.two_sided_stefan import TwoSidedStefan1D


K = np.array([1.0, 2.0])
C = np.array([2.0, 3.0])
LATENT = 4.0
GRIDS = (16, 32, 64)
OFFSETS = (0, 0.125, 0.5, 0.875)
DIRECTIONS = ((0.2, (1.4, 0.6)), (-0.2, (0.6, 1.4)))
ENERGY_TOL = 1e-10


def operator(n):
    return TwoSidedStefan1D(n, 1 / n, K, C, LATENT)


def geometry(n, s):
    faces = np.arange(n + 1) / n - s
    left = np.minimum(faces, 0)
    right = np.maximum(faces, 0)
    return np.vstack((left[:-1], right[:-1])), np.vstack((left[1:], right[1:]))


def reference(n, s, speed, flux):
    """Exact phase inventories by integration, and exact endpoint traces."""
    a, b = geometry(n, s)
    g = -np.asarray(flux) / K
    wall = np.array([-s, 1 - s])
    if speed == 0:
        return C[:, None] * g[:, None] * (b**2 - a**2) / 2, g * wall
    decay = speed * C / K
    d = decay[:, None]
    integral = (b - a + np.exp(-d * a) * np.expm1(-d * (b - a)) / d) / d
    return (C * g)[:, None] * integral, -g * np.expm1(-decay * wall) / decay


def phase_balance(before, after, dt):
    q0, qd = after.boundary_flux
    q1, q2 = after.interface_flux
    return np.sum(after.sensible - before, axis=1) - dt * np.array([q0 - q1, q2 - qd])


def linear_cases():
    rows = []
    for n in GRIDS:
        op = operator(n)
        dt = 0.08 / n**2 / max(K / C)
        for offset in (0, 2**-20, 0.125, 0.5, 0.875, 1 - 2**-20):
            s = 0.5 + offset / n
            for flux in ((1, 1), (1, 0), (1.4, 0.6), (0.6, 1.4), (0, 1)):
                E, boundary = reference(n, s, 0, flux)
                expected_speed = (flux[0] - flux[1]) / LATENT
                new_s = s + dt * expected_speed
                step = op.advance(E, s, new_s, dt, boundary)
                limit_difference = None
                if flux == (1, 0):
                    m4 = CutCellStefan1D(1 / n, K[0], C[0], LATENT, boundary[0])
                    theta, m4_s, m4_flux, _ = m4.advance(E[0] / (C[0] / n), s, dt)
                    limit_difference = max(abs(m4_s - new_s), abs(m4_flux.q_interface - step.interface_flux[0]),
                                           np.max(np.abs(theta * (C[0] / n) - step.sensible[0])),
                                           np.max(np.abs(step.sensible[1])))
                flux_error = float(np.max(np.abs(np.array(step.interface_flux) - flux)))
                velocity_error = abs(step.stefan_velocity - expected_speed)
                balance = phase_balance(E, step, dt)
                physical = abs(np.sum(step.sensible - E) + LATENT * (new_s - s)
                               - dt * (step.boundary_flux[0] - step.boundary_flux[1]))
                stationary = float(np.max(np.abs(step.sensible - E))) if flux == (1, 1) else None
                rows.append(dict(cells=n, offset=offset, expected_flux=flux, flux=step.interface_flux,
                                 expected_velocity=expected_speed, velocity=step.stefan_velocity,
                                 flux_error=flux_error, velocity_error=velocity_error, m4_difference=limit_difference,
                                 stationary_error=stationary, local_residual=step.local_residual,
                                 max_phase_residual=float(np.max(np.abs(balance))), energy_residual=float(physical),
                                 passed=bool(max(flux_error, velocity_error, stationary or 0, limit_difference or 0)
                                             <= 1e-11 and max(step.local_residual, *abs(balance), physical)
                                             <= ENERGY_TOL)))
    return rows


def step_count(n, duration):
    return math.ceil(duration * max(K / C) * n**2 / 0.08)


def run(n, offset, speed, flux, *, reverse=False, pilot=None):
    op = operator(n)
    duration = 0.3125 if reverse else 0.625
    per_leg = step_count(n, duration)
    dt = duration / per_leg
    start = 0.5 + offset / n
    E, fixed_boundary = reference(n, start, 0 if reverse else speed, flux)
    initial = E.sum(axis=1)
    position = start
    max_local = max_step = max_budget = peak = boundary_bound = min_signed = 0.0
    heat = np.zeros(4)
    mismatch = 0.0
    crossings = [0, 0]
    visited_min = visited_max = start
    cap = np.abs(fixed_boundary)
    steps = pilot if pilot is not None else per_leg * (4 if reverse else 1)
    for index in range(steps):
        leg, within = divmod(index, per_leg)
        if reverse:
            fraction = (within + 1) / per_leg
            next_position = start + speed * duration * (1 - fraction if leg % 2 else fraction)
            boundary = fixed_boundary
        else:
            next_position = start + speed * ((index + 1) * dt)
            decay = speed * C / K
            boundary = np.asarray(flux) / K * np.expm1(-decay * np.array([-position, 1 - position])) / decay
        step = op.advance(E, position, next_position, dt, boundary)
        q = np.array((*step.boundary_flux, *step.interface_flux))
        heat += dt * q
        mismatch += step.motion_mismatch
        delta_cell = math.floor(n * next_position) - math.floor(n * position)
        crossings[0] += max(0, delta_cell)
        crossings[1] += max(0, -delta_cell)
        visited_min, visited_max = min(visited_min, next_position), max(visited_max, next_position)
        phase_error = phase_balance(E, step, dt)
        budget = step.sensible.sum(axis=1) - initial - np.array([heat[0]-heat[2], heat[3]-heat[1]])
        total = np.sum(step.sensible) - sum(initial) + LATENT * (next_position - start)
        global_error = abs(total - (heat[0] - heat[1]) - mismatch)
        max_local = max(max_local, step.local_residual)
        max_step = max(max_step, *abs(phase_error))
        max_budget = max(max_budget, *abs(budget), global_error)
        lo, hi = geometry(n, next_position)
        width = hi - lo
        temperature = np.divide(step.sensible, C[:, None] * width, out=np.zeros_like(E), where=width > 0)
        cap = np.maximum(cap, np.abs(boundary))
        cap = np.maximum(cap, np.abs(reference(n, next_position, speed, flux)[1])) if not reverse else cap
        boundary_bound = max(boundary_bound, float(np.max(abs(temperature) / cap[:, None])))
        min_signed = min(min_signed, float(np.min(temperature * np.array([[1], [-1]]))))
        peak = max(peak, float(np.max(abs(q[2:] / flux - 1))))
        if not np.isfinite(temperature).all() or max_budget > 1e-7 or max_local > 1e-7:
            raise RuntimeError("Nonfinite state or gross energy defect")
        E, position = step.sensible, next_position

    result = dict(cells=n, offset=offset, speed=speed, steps=steps, dt=dt, crossings=crossings,
                  position=position, position_range=[visited_min, visited_max], cumulative_heat=heat.tolist(),
                  cumulative_motion_mismatch=float(mismatch), max_local_residual=float(max_local),
                  max_phase_step_residual=float(max_step), max_cumulative_residual=float(max_budget),
                  max_temperature_to_boundary_ratio=boundary_bound, min_signed_temperature=min_signed,
                  peak_relative_interface_flux_error=peak)
    result["conservative"] = bool(max(max_local, max_step, max_budget) <= ENERGY_TOL)
    result["bounded"] = bool(boundary_bound <= 2 and min_signed >= -1e-11)
    if reverse:
        result["crossing_pass"] = min(crossings) >= 4 and abs(position - start) <= 1e-13
    elif pilot is None:
        exact, _ = reference(n, position, speed, flux)
        exact_flux = np.asarray(flux) * duration
        relative = (heat[2:] - exact_flux) / exact_flux
        terminal = float(np.sum(abs(E - exact)) / np.sum(abs(exact)))
        decay = speed * C / K
        analytical_boundary_heat = np.asarray(flux) * np.exp(-decay * [-start, 1 - start])
        analytical_boundary_heat *= np.expm1(decay * speed * duration) / (decay * speed)
        reference_energy_error = (sum(exact.sum(axis=1) - initial) + LATENT * (position - start)
                                  - (analytical_boundary_heat[0] - analytical_boundary_heat[1]))
        result.update(interface_flux_error=(heat[2:]/duration - flux).tolist(),
                      relative_integrated_flux_error=relative.tolist(), terminal_relative_inventory_error=terminal,
                      terminal_absolute_inventory_error=float(np.sum(abs(E - exact))),
                      analytical_boundary_heat=analytical_boundary_heat.tolist(),
                      boundary_heat_error=(heat[:2] - analytical_boundary_heat).tolist(),
                      analytical_energy_residual=float(reference_energy_error),
                      accuracy_pass=bool(max(abs(relative)) <= 0.08 and peak <= 0.20 and terminal <= 0.08
                                         and abs(mismatch) <= 0.08 * LATENT * abs(speed) * duration
                                         and abs(reference_energy_error) <= ENERGY_TOL))
    return result


def summarize(rows):
    groups = []
    for speed, _ in DIRECTIONS:
        for n in GRIDS:
            entries = [r for r in rows if r["cells"] == n and r["speed"] == speed]
            errors = np.array([r["relative_integrated_flux_error"] for r in entries])
            groups.append(dict(speed=speed, cells=n, flux_error=float(np.max(abs(errors))),
                               alignment_spread=float(np.max(np.ptp(errors, axis=0))),
                               inventory_error=max(r["terminal_relative_inventory_error"] for r in entries)))
    metrics = ("flux_error", "alignment_spread", "inventory_error")
    passed = all(groups[i+2][key] < groups[i][key] for i in (0, 3) for key in metrics)
    return groups, passed


def main():
    start = process_time()
    out = Path(RESULTS) / "milestone_10.json"
    temp = out.with_suffix(".tmp")
    data = dict(provenance=provenance(), moving_cases=[])

    def save():
        temp.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
        os.replace(temp, out)

    def timeout(*_):
        raise TimeoutError("M10 CPU ceiling reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, 299)
    try:
        data["linear_cases"] = linear_cases()
        if not all(r["passed"] for r in data["linear_cases"]):
            raise RuntimeError("Linear or one-sided gate failed")
        pilot_start = process_time()
        run(64, 0.5, *DIRECTIONS[0], pilot=200)
        pilot_cpu = process_time() - pilot_start
        total_steps = 8 * sum(step_count(n, 0.625) for n in GRIDS) + 4 * step_count(32, 0.3125)
        projected = 1.5 * pilot_cpu / 200 * total_steps
        data["pilot"] = dict(cpu_seconds=pilot_cpu, projected_cpu_seconds=projected, planned_steps=total_steps)
        print(data["pilot"], flush=True)
        if process_time() - start + projected >= 300:
            raise TimeoutError("Projected M10 cost exceeds authorization")
        save()
        for speed, flux in DIRECTIONS:
            for n in GRIDS:
                for offset in OFFSETS:
                    row = run(n, offset, speed, flux)
                    data["moving_cases"].append(row)
                    save()
                print(speed, n, flush=True)
        data["repeated_crossings"] = run(32, 0, 0.2, (1, 1), reverse=True)
        data["refinement"], data["refinement_pass"] = summarize(data["moving_cases"])
    except (TimeoutError, RuntimeError) as exc:
        data["stopped"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["campaign_cpu_seconds"] = process_time() - start
        save()


if __name__ == "__main__":
    main()
