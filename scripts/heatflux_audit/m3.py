"""Pre-registered five-second mirrored Stefan study and frozen-field diagnostics."""
import numpy as np
from scipy.special import expit

from ._common import save, stefan_params
from .m2 import benchmark
from src.energy import mdot_from_probes_2d
from src.mirrored_stefan import MirroredStefanOptions
from src.operators import grad_x_2d
from src.stefan1d import StefanReference


def observe(p, ref, x, phase, temperature, sample):
    """Isolate the effects of probe offset, thermal shape and phase deformation."""
    t = sample["time"]
    distance = np.abs(x)
    split = p.Nx // 2
    halves = (slice(None, split), slice(split, None))
    exact_rate = ref.rho * ref.speed(t)
    t0 = t - sample["elapsed"]
    exact0 = ref.temperature(distance, t0)
    exact_now = ref.temperature(distance, t)
    exact_midpoint = p.Cp_v * p.rho_v * p.dx * (exact_now - exact0)[split:].sum()
    reference_wall_flux = ref.wall_flux(t)
    wall_flux = [(p.T_wall - temperature[0, i]) * p.k_v / (0.5 * p.dx)
                 for i in (split - 1, split)]
    result = dict(
        exact_rate=exact_rate, exact_midpoint_sensible_change=exact_midpoint,
        exact_wall_flux=reference_wall_flux, sampled_wall_flux=wall_flux,
    )
    if any(front is None for front in sample["front"]) or not np.isfinite(temperature).all():
        return result

    front_field = np.repeat(sample["front"], split)
    signed_distance = front_field - distance
    logistic = np.broadcast_to(expit(signed_distance / p.eps), phase.shape)
    aligned_temperature = np.broadcast_to(
        ref.temperature(ref.delta(t) - signed_distance, t), phase.shape
    )

    def integrate(T, phi):
        rate = mdot_from_probes_2d(T, phi, p, probe_cells=2.0)
        return [p.dx * rate[0, section].sum() for section in halves]

    offsets = ref.delta(t) - np.array([3, 2]) * p.dx
    secant = -p.k_v * np.diff(ref.temperature(offsets, t))[0] / (p.h_lv * p.dx)
    kernel = abs(grad_x_2d(phase, p.dx)[0])
    kernel[(phase[0] < expit(-16)) | (phase[0] > expit(16))] = 0
    error_T = abs(temperature[0] - aligned_temperature[0])
    near = (signed_distance >= 0) & (signed_distance <= 3 * p.dx)
    result.update(
        aligned_ideal_secant_rate=secant,
        aligned_logistic_exact_temperature_rate=integrate(aligned_temperature, logistic),
        aligned_logistic_numerical_temperature_rate=integrate(temperature, logistic),
        numerical_probe_rate=integrate(temperature, phase),
        kernel_integral=[p.dx * kernel[section].sum() for section in halves],
        near_front_temperature_error=[error_T[section][near[section]].max()
                                      if near[section].any() else None for section in halves],
    )
    return result


def accuracy(record, h):
    """Signed per-half deviations with independent exact component denominators."""
    return {
        "front_position": record["front_relative_error"],
        "front_displacement": record["displacement_relative_error"],
        "latent": [h * m / record["exact_latent_heat"] - 1 for m in record["mass_change"]],
        "sensible": [e / record["exact_sensible_change"] - 1 for e in record["sensible_change"]],
        "wall": [q / record["exact_wall_heat"] - 1 for q in record["wall_heat"]],
    }


ACCURACY_LIMITS = {
    "front_position": 0.0025, "front_displacement": 0.05,
    "latent": 0.05, "sensible": 0.20, "wall": 0.01,
}


def summarize(run):
    p = run["properties"]
    start, *records = run["records"]
    final = records[-1]
    accuracy_final = accuracy(final, p["h_lv"]) if final["elapsed"] > 0 else {}
    checks = {name: len(accuracy_final) > 0 and all(
        value is not None and abs(value) <= threshold for value in accuracy_final[name])
        for name, threshold in ACCURACY_LIMITS.items()}
    first_breach = {}
    for record in records:
        if record["elapsed"] >= 0.5:
            for name, values in accuracy(record, p["h_lv"]).items():
                if name not in first_breach and any(
                        v is None or abs(v) > ACCURACY_LIMITS[name] for v in values):
                    first_breach[name] = dict(elapsed=record["elapsed"], front=record["front"], error=values)

    def max_abs(key):
        return max(float(np.max(np.abs(r[key]))) for r in records)

    crossing_rows = [r for r in records if r["cell_crossings"]]
    events = [event for r in crossing_rows for event in r["cell_crossings"]]
    outward = [sum(e["side"] == i and e["direction"] == 1 for e in events) for i in range(2)]
    inward = [sum(e["side"] == i and e["direction"] == -1 for e in events) for i in range(2)]
    paired = all(len(r["cell_crossings"]) == 2 and
                 all(r["cell_crossings"][0][k] == r["cell_crossings"][1][k]
                     for k in ("cell", "direction")) for r in crossing_rows)
    ref = StefanReference(stefan_params(p["Nx"], lx=p["Lx"]))
    # Stored input rates come from the state one step before the sample.
    rate_deviation = [max(abs(np.asarray(r["rate"]) / (ref.rho * ref.speed(r["time"] - p["dt"])) - 1))
                      for r in records]
    front_symmetry = max((abs(r["front"][0] - r["front"][1]) for r in records
                          if all(f is not None for f in r["front"])), default=None)
    energy_residual = max_abs("physical_energy_residual")
    update_residual = max_abs("energy_update_residual")
    phase_residual = max_abs("mass_residual")
    checks.update(
        energy_and_mass=energy_residual <= 1e-8 and update_residual <= 1e-8 and phase_residual <= 1e-12,
        reflection=front_symmetry is not None and front_symmetry <= 1e-11 and max_abs("phase_symmetry") <= 1e-11
                   and max_abs("temperature_symmetry") <= 1e-9 and paired,
        geometry=all(r["crossings"] == 2 and all(f is not None for f in r["front"])
                     and not (r["phase_clipping"] or r["velocity_rescaling"]) for r in records),
        bounds=final["temperature_min_seen"] >= p["T_sat"] - 1e-8
               and final["temperature_max_seen"] <= p["T_wall"] + 1e-8
               and final["phase_min_seen"] >= -1e-8 and final["phase_max_seen"] <= 1 + 1e-8,
        repeated_crossings=final["status"] == "complete" and min(outward) >= 2 and not any(inward)
                           and max(rate_deviation) <= 0.15 and all(
                               abs(v) <= 1e-8 for r in crossing_rows for v in r["physical_energy_residual"]
                           ) and final["temperature_min_seen"] >= p["T_sat"] - 1e-8
                           and final["temperature_max_seen"] <= p["T_wall"] + 1e-8,
    )
    dt = p["dt"]
    step_times = run["t0"] + dt * np.arange(round(run["completed_duration"] / dt))
    exact_left_wall = dt * np.sum(ref.wall_flux(step_times))
    exact_left_latent = dt * np.sum(ref.interface_flux(step_times))
    return dict(
        completed_requested_duration=abs(run["completed_duration"] - run["requested_duration"]) < 0.5 * dt,
        terminal_accuracy=accuracy_final, checks_through_terminal_state=checks,
        first_sampled_accuracy_breach=first_breach,
        outward_crossings=outward, inward_crossings=inward, crossing_times=[r["time"] for r in crossing_rows],
        max_rate_relative_error=max(rate_deviation),
        max_crossing_rate_relative_error=max(
            (err for r, err in zip(records, rate_deviation) if r["cell_crossings"]), default=None),
        max_front_symmetry_m=front_symmetry, max_physical_energy_residual=energy_residual,
        max_update_energy_residual=update_residual, max_mass_residual=phase_residual,
        left_rule_wall_error=exact_left_wall - final["exact_wall_heat"],
        left_rule_latent_error=exact_left_latent - final["exact_latent_heat"],
        start_front=start["front"], end_front=final["front"],
    )


def compare_alignments(runs):
    """Use a common elapsed time if a pair stops before five seconds."""
    alignment = {}
    for first, second in zip(runs[::2], runs[1::2]):
        grid = first["name"].split("_")[0]
        both_complete = all(run["summary"]["completed_requested_duration"] for run in (first, second))
        indexed = [{round(r["elapsed"], 9): r for r in run["records"] if r["elapsed"] >= 0.5}
                   for run in (first, second)]
        common = indexed[0].keys() & indexed[1].keys()
        elapsed = max(common, default=None)
        limits = dict(front_displacement=0.02, latent=0.02, sensible=0.15)
        differences = {key: None for key in limits}
        if elapsed is not None:
            a, b = [accuracy(index[elapsed], run["properties"]["h_lv"])
                    for index, run in zip(indexed, (first, second))]
            for key in limits:
                if None not in [*a[key], *b[key]]:
                    differences[key] = max(abs(x - y) for x, y in zip(a[key], b[key]))
        alignment[grid] = dict(
            comparison_elapsed=elapsed, matched_time_differences=differences,
            five_second_checks={key: val is not None and val <= limits[key]
                                for key, val in differences.items()} if both_complete else None,
        )
    return alignment


def main():
    ref = StefanReference(stefan_params(800, lx=0.4))
    start_a = 30.0
    front_a = ref.delta(start_a)
    start_b = float(start_a * ((front_a + 0.000125) / front_a) ** 2)
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5)
    runs = []
    payload = dict(
        protocol="docs/audit/MILESTONE_3_PROTOCOL.md",
        rates="Stored step input rates are evaluated at the preceding state; frozen diagnostics use sampled state.",
        runs=runs,
    )
    for grid, nx, dt in (("coarse", 400, 0.000125), ("fine", 800, 0.00003125)):
        for alignment, start in (("A", start_a), ("B", start_b)):
            run = benchmark(nx=nx, dt=dt, duration=5.0, start_time=start, observe=observe,
                            name=f"{grid}_{alignment}", wall_options=options)
            runs.append(run)
            save("milestone_3.json", payload)
            run["summary"] = summarize(run)
            print(run["name"], run["cpu_seconds"], run["summary"]["checks_through_terminal_state"], flush=True)
    save("milestone_3.json", dict(payload, alignment=compare_alignments(runs)))


if __name__ == "__main__":
    main()
