"""M12 alignment attribution. Run as a module with the CPU cap for Stage A."""
import argparse
import json
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logit

from ._common import RESULTS, provenance
from .m5 import estimators, phase_rhs_batch
from .m11 import HORIZON, run, step_count
from .m11_coupled import PlanarCoupling
from .neumann import LENGTH, NeumannReference
from src.cutcell_stefan import source_kernel

OUT = Path(RESULTS) / "milestone_12.json"
OFFSETS = np.arange(8) / 8
NEW = (0.125, 0.375, 0.625)


def save(data):
    temp = OUT.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=1, default=float, allow_nan=False) + "\n")
    os.replace(temp, OUT)


def rigid(x, dx, widths, masses):
    profiles = []
    for eps, mass in zip(widths, masses):
        centre = brentq(lambda c: dx * expit((c-x)/eps).sum() - mass, mass-dx, mass+dx, xtol=5e-16)
        profiles.append(expit((centre-x)/eps))
    return np.array(profiles)


def measure(phi, x, dx, eps):
    e1, e2, e3, _, _, crossings = estimators(phi, x, dx, eps)
    if np.any(crossings != 1):
        raise RuntimeError("Half-height diagnostic requires a single crossing")
    m = np.argmax(phi < 0.5, axis=1)
    r = np.arange(phi.shape[0])
    low, high = logit(phi[r, m-1]), logit(phi[r, m])
    local = x[m-1] + dx * low / (low-high)
    return np.column_stack((e1, e2, e3, local))


def controls(grid, steps=None):
    ref = NeumannReference()
    dx = 1 / grid
    x = (np.arange(round(LENGTH / dx)) + 0.5) * dx
    positions = 0.5 + dx * OFFSETS
    ages = (positions / ref.front_coefficient)**2
    eps = np.full(16, 1.5 * dx)
    phi = np.tile(rigid(x, dx, eps[:8], positions), (2, 1))
    initial = measure(phi, x, dx, eps)[:8]
    gamma = np.concatenate((ref.speed(ages), np.zeros(8)))
    nsteps = step_count(grid)
    dt = HORIZON / nsteps
    injected = np.zeros(8)
    bounds = np.array([phi.min(), phi.max()])
    geometry_ok = True
    for i in range(nsteps if steps is None else steps):
        velocity = ref.speed(ages+i*dt)
        weights = source_kernel(phi, "logistic")
        source = np.tile(velocity, 2)[:, None] * weights / (dx * weights.sum(axis=1)[:, None])
        phi += dt * phase_rhs_batch(phi, source, gamma, eps, dx)
        injected += dt * velocity
        bounds = np.minimum(bounds, [phi.min(), np.inf])
        bounds[1] = max(bounds[1], phi.max())
        geometry_ok &= bool(np.all(np.count_nonzero(np.diff(phi >= 0.5, axis=1), axis=1) == 1))
    if steps is not None:
        return
    full, source = np.split(measure(phi, x, dx, eps), 2)
    final_mass = positions + injected
    translated = measure(rigid(x, dx, eps[:8], final_mass), x, dx, eps[:8])
    exact = ref.position(ages + HORIZON)
    rows = []
    for i, offset in enumerate(OFFSETS):
        shape = lambda array: array[i] - array[i, 1]
        contributions = dict(initial=initial[i]-positions[i], quadrature=full[i, 1]-exact[i],
                             rigid_change=shape(translated)-shape(initial),
                             source_shape=shape(source)-shape(translated),
                             transport_shape=shape(full)-shape(source))
        closure = full[i]-exact[i]-sum(contributions.values())
        rows.append(dict(grid=grid, offset=offset, analytic_start=positions[i], analytic_end=exact[i],
                         initial=initial[i].tolist(), final_full=full[i].tolist(),
                         final_source_only=source[i].tolist(), final_rigid=translated[i].tolist(),
                         position_error=(full[i]-exact[i]).tolist(),
                         displacement_error=(full[i]-initial[i]-(exact[i]-positions[i])).tolist(),
                         contributions={k: np.asarray(v).tolist() for k,v in contributions.items()},
                         max_decomposition_residual=float(max(abs(closure))),
                         mass_quadrature_residual=[float(full[i, 1]-final_mass[i]), float(source[i, 1]-final_mass[i])],
                         phase_bounds=bounds.tolist(), single_crossing=geometry_ok))
    return rows


class AlignmentCoupling(PlanarCoupling):
    def __init__(self, faces, position, initial_speed):
        super().__init__(faces, position, initial_speed)
        self.start = measure(self.phi, self.x, self.dx, self.eps)[0]

    def summary(self, numerical_position, exact_position, exact_displacement, dx):
        summary = super().summary(numerical_position, exact_position, abs(exact_displacement), dx)
        final = measure(self.phi, self.x, self.dx, self.eps)[0]
        exact_start = exact_position - exact_displacement
        summary.update(estimators_initial=self.start.tolist(), estimators_final=final.tolist(),
                       position_error=(final-exact_position).tolist(),
                       displacement_error=(final-self.start-exact_displacement).tolist(),
                       analytic_start=exact_start, analytic_end=exact_position)
        return summary


def compare(phase, new):
    old = json.loads((OUT.parent / "milestone_11.json").read_text())["stage_B"]
    results = []
    for r in old + new:
        control = next(p for p in phase if (p["grid"],p["offset"]) == (r["resolution"],r["offset"]))
        initial = control["initial"]
        archive = r in old
        end = control["analytic_end"]
        final = r.get("estimators_final", [r["coupled_half_height"], r["coupled_mass_front"]])
        terms = control["contributions"]
        mass = final[1]-control["final_full"][1]
        shape = [(e-final[1])-(p-control["final_full"][1]) for e,p in zip(final,control["final_full"])]
        position_error = [e-end for e in final]
        closure = [e - (sum(np.broadcast_to(v, (4,))[i] for v in terms.values()) + mass + shape[i])
                   for i,e in enumerate(position_error)]
        results.append(dict(grid=r["resolution"], offset=r["offset"], archived=archive,
                            coupled_position_error=position_error, coupled_initial=initial[:len(final)],
                            coupled_displacement_error=[e-x-(end-control["analytic_start"])
                                                        for e,x in zip(final,initial)],
                            thermal_mass_offset=mass, thermal_shape_offset=shape,
                            control_position_error=control["position_error"][:len(final)],
                            max_decomposition_residual=max(map(abs,closure))))
    groups = {}
    for grid in (32,64):
        r = [row for row in results if row["grid"] == grid]
        groups[grid] = dict(coupled_spread_m=float(np.ptp([x["coupled_position_error"][0] for x in r])),
                            control_spread_m=float(np.ptp([x["control_position_error"][0] for x in r])),
                            thermal_mass_spread_m=float(np.ptp([x["thermal_mass_offset"] for x in r])),
                            max_thermal_shape_m=max(abs(x["thermal_shape_offset"][0]) for x in r))
    return results, groups


def stage_a(cap):
    data = dict(provenance=provenance(), stage_A_controls=[], stage_A_new_coupled=[])
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage A CPU cap reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        tick = process_time()
        controls(64, steps=200)
        phase_pilot = process_time()-tick
        tick = process_time()
        run(64, NEW[0], limit=200, coupling=AlignmentCoupling)
        coupled_pilot = process_time()-tick
        projection = 1.5*(phase_pilot*sum(map(step_count,(32,64))) +
                          coupled_pilot*3*step_count(64))/200
        data["pilot_A"] = dict(phase_cpu=phase_pilot, coupled_cpu=coupled_pilot, projected_cpu=projection)
        if projection + process_time()-start > cap:
            raise TimeoutError("Stage A projection exceeds allocated budget")
        for grid in (32,64):
            data["stage_A_controls"].extend(controls(grid))
            save(data)
        for offset in NEW:
            data["stage_A_new_coupled"].append(run(64,offset,coupling=AlignmentCoupling))
            save(data)
        controls_rows = data["stage_A_controls"]
        coupled = data["stage_A_new_coupled"]
        attribution, groups = compare(controls_rows,coupled)
        data.update(stage_A_attribution=attribution, stage_A_groups=groups)
        checks = dict(control=all(r["single_crossing"] and r["phase_bounds"][0]>=-1e-8
                                  and r["phase_bounds"][1]<=1+1e-8
                                  and max(map(abs,r["mass_quadrature_residual"]))<=1e-11
                                  and r["max_decomposition_residual"]<=1e-12 for r in controls_rows),
                      coupling=all(all(r["checks"].values()) and all(r["phase_checks"].values()) for r in coupled),
                      closure=all(r["max_decomposition_residual"]<=1e-12 for r in attribution),
                      thermal=all(g["thermal_mass_spread_m"]<=1e-5 and g["max_thermal_shape_m"]<=5e-6
                                  and abs(g["coupled_spread_m"]-g["control_spread_m"])<=15e-6 for g in groups.values()))
        data.update(stage_A_checks=checks,stage_A_pass=all(checks.values()))
    except (RuntimeError, TimeoutError) as exc:
        data["stopped_A"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF,0)
        data["stage_A_cpu"] = process_time()-start
        save(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-cap", type=float, required=True)
    stage_a(parser.parse_args().cpu_cap)
