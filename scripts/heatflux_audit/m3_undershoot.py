"""Targeted coarse-A diagnostic of the first M3 negative-temperature update."""
from ._common import save
from .m2 import benchmark
from src.energy import mdot_from_probes_2d
from src.mirrored_stefan import MirroredStefanOptions


def local_fluxes(p, ref, x, phi, T, sample):
    """Recompute the right edge-cell balance from the current fields."""
    half = p.Nx // 2
    count = sample["vapour_cells"][1]
    i = half + count - 1
    f = (phi[0, i] - 0.5) / (phi[0, i] - phi[0, i + 1])
    incoming = p.k_v * (T[0, i - 1] - T[0, i]) / p.dx
    rate = p.dx * mdot_from_probes_2d(T, phi, p, probe_cells=2.0)[0, half:].sum()
    outgoing = f * p.h_lv * rate
    change = p.dt * (incoming - outgoing) / (p.rho_v * p.Cp_v * p.dx)
    return dict(
        cell_x=x[i], cell_temperature=T[0, i], flux_fraction=f,
        conduction_in=incoming, assigned_latent_out=outgoing,
        interface_heat_flux=p.h_lv * rate,
        predicted_temperature_next=T[0, i] + change,
        exact_cell_temperature=float(ref.temperature(x[i], sample["time"])),
    )


def main():
    run = benchmark(nx=400, dt=0.000125, duration=1.8, name="coarse_A_local_balance",
                    save_every=1, wall_options=MirroredStefanOptions(track_cell_crossings=True),
                    observe=local_fluxes)
    samples = run.pop("records")
    failure = next(i for i, s in enumerate(samples) if s.get("first_bound_violation"))
    crossing = next(i for i, s in enumerate(samples) if s.get("cell_crossings"))
    keep = sorted({0, crossing - 1, crossing, crossing + 1, failure - 2,
                   failure - 1, failure, failure + 1, len(samples) - 1})
    run["records"] = [samples[i] for i in keep]
    save("milestone_3_local_balance.json", dict(
        description=__doc__,
        setup="Identical coarse A solver; observe every step and retain transition and first breach windows.",
        units="Fluxes are W/m², temperature relative to saturation is K, and distance is m.",
        run=run,
    ))


if __name__ == "__main__":
    main()
