"""Limited CPU verification via run_2d. Run from the repository root as a module."""
import argparse
from time import process_time

import numpy as np
from scipy.special import expit

from ._common import save, stefan_params
from src import run_2d
from src.energy import mdot_from_heatflux_2d, mdot_from_probes_2d
from src.mirrored_stefan import MirroredStefanOptions
from src.stefan1d import StefanReference


def benchmark(nx=200, duration=0.5, dt=0.0005, width=1.5, mobility=1.0,
              closure="probe", latent="interface", name="combined", *, save_every=None,
              start_time=30.0, wall_options=None, observe=None, initial_temperature=None):
    """Start at the M1 similarity state and record both half-domain budgets."""
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=dt, t_end=duration,
                      eps=width * 0.2 / nx, sigma=0.0)
    p.save_every = save_every if save_every is not None else max(1, round(0.05 / dt))
    reference = StefanReference(p)
    x = (np.arange(p.Nx) - nx + 0.5) * p.dx
    centred = (p.Ny, p.Nx)
    phi0 = np.broadcast_to(expit((reference.delta(start_time) - abs(x)) / p.eps), centred)
    T0 = np.broadcast_to(reference.temperature(abs(x), start_time), centred)
    if initial_temperature is not None:
        # Optional alternative initial temperature (M4 cell-average sensitivity).
        T0 = np.broadcast_to(initial_temperature(p, reference, x, start_time), centred)
    initial_rate = np.sum(mdot_from_probes_2d(T0, phi0, p)[0, nx:]) * p.dx
    speed_scale = abs(initial_rate) / p.rho_v
    original_gamma = p.gamma
    p.gamma = original_gamma if mobility == "original" else mobility * speed_scale

    if closure == "probe":
        initial_selected_rate = mdot_from_probes_2d(T0, phi0, p, probe_cells=2.0)
    else:
        initial_selected_rate = mdot_from_heatflux_2d(T0, phi0, p)
    initial_selected_rate = [p.dx * initial_selected_rate[0, :nx].sum(),
                             p.dx * initial_selected_rate[0, nx:].sum()]
    records = []

    def record(t, state):
        phi, temperature = state["phi"], state["T"]
        budgets = state["budgets"]
        midpoint = phi[0] >= 0.5
        crossings = np.flatnonzero(midpoint != np.roll(midpoint, -1))
        positions = []
        exact = float(reference.delta(start_time + t))
        for half in (crossings[crossings < nx], crossings[crossings >= nx]):
            if half.size != 1 or half[0] == p.Nx - 1:
                positions.append(None)
                continue
            i = half[0]
            offset = (0.5 - phi[0, i]) / (phi[0, i + 1] - phi[0, i])
            positions.append(abs(x[i] + p.dx * offset))
        front_relative_error = [(pos - exact) / exact if pos is not None else None for pos in positions]
        front_displacement_error = [
            ((pos - records[0]["front"][i]) / (exact - records[0]["front_exact"]) - 1)
            if records and t > 0 and pos is not None and records[0]["front"][i] is not None
            else None for i, pos in enumerate(positions)
        ]
        sample = dict(
            time=start_time + t, elapsed=t, front=positions, front_exact=exact,
            front_relative_error=front_relative_error,
            displacement_relative_error=front_displacement_error,
            crossings=crossings.size,
            vapour_cells=[int(midpoint[:nx].sum()), int(midpoint[nx:].sum())],
            temperature_range=[temperature.min(), temperature.max()],
            phase_symmetry=np.max(np.abs(phi - phi[:, ::-1])),
            temperature_symmetry=np.max(np.abs(temperature - temperature[:, ::-1])),
            wrap_phase_jump=abs(phi[0, 0] - phi[0, -1]),
            wrap_temperature_jump=abs(temperature[0, 0] - temperature[0, -1]),
            exact_wall_heat=reference.cumulative_wall_heat(start_time, start_time + t),
            exact_latent_heat=reference.latent_energy(start_time, start_time + t),
            exact_sensible_change=reference.stored_energy(start_time + t) - reference.stored_energy(start_time),
            **{k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in budgets.items()},
        )
        if observe is not None:
            sample.update(observe(p, reference, x, phi, temperature, sample))
        records.append(sample)

    def callback(step, t, state):
        record(t, state)

    zero = [0.0, 0.0]
    initial = dict(phi=phi0, T=T0, budgets=dict(rate=initial_selected_rate,
                   mass_change=zero, mass_input=zero, mass_residual=zero, sensible_change=zero,
                   wall_heat=zero, interface_heat=zero, legacy_heat=zero, saturation_remap_heat=zero,
                   energy_update_residual=zero, physical_energy_residual=zero))
    record(0.0, initial)
    start_cpu = process_time()
    result = run_2d(p, phi0, T0=T0, callback=callback, heat_flux_closure=closure,
                    mirrored_stefan=wall_options or MirroredStefanOptions(latent))
    cpu_seconds = process_time() - start_cpu
    # During the step, the rate is evaluated on the old fields.
    if result["budgets"]["status"] == "complete":
        records[-1]["rate_on_final_fields"] = result["budgets"]["rate"].tolist()
    return dict(
        name=name, properties=vars(p), t0=start_time, closure=closure, latent=latent,
        mobility_factor=mobility, initial_probe_rate=initial_rate,
        speed_scale=speed_scale, eps_over_dx=width, requested_duration=duration,
        completed_duration=result["t"], cpu_seconds=cpu_seconds, records=records,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    runs = [benchmark()]
    if not args.pilot:
        runs.extend([
            benchmark(mobility=0.5, name="mobility_half"),
            benchmark(mobility=2.0, name="mobility_double"),
            benchmark(mobility="original", name="original_mobility"),
            benchmark(closure="legacy", name="legacy_closure"),
            benchmark(latent="legacy", name="legacy_latent"),
            benchmark(closure="legacy", latent="legacy", mobility="original", name="all_legacy_on_wall"),
            benchmark(latent="legacy", mobility="original", name="probe_only_on_wall"),
        ])
        if runs[0]["records"][-1]["status"] == "complete":
            runs.extend([
                benchmark(nx=400, dt=0.000125, name="refine_0.5mm"),
                benchmark(nx=800, dt=0.00003125, name="refine_0.25mm"),
                benchmark(dt=0.00025, name="half_dt"),
                benchmark(width=1.0, name="width_1dx"),
                benchmark(width=2.0, name="width_2dx"),
            ])
    for run in runs:
        tail = run["records"][-1]
        print(run["name"], tail["status"], "t", tail["elapsed"], "front", tail["front"],
              "move error", tail["displacement_relative_error"], "Tmin", tail["temperature_min_seen"],
              "energy", tail["physical_energy_residual"], "cpu", run["cpu_seconds"])
    save("milestone_2_pilot.json" if args.pilot else "milestone_2.json",
         dict(description=__doc__,
              rates="Each sampled rate after initialization is the most recent step's input. "
                    "Other diagnostics describe the resulting state. Both halves are per wall area.",
              runs=runs))


if __name__ == "__main__":
    main()
