"""M4: conservative moving cut-cell thermal interface (sharp-interface benchmark operator).

Run from the repository root:

    .venv/bin/python -m scripts.heatflux_audit.m4 operator   # isolated operator tests
    .venv/bin/python -m scripts.heatflux_audit.m4 replay     # M3 coarse-A local replay
    .venv/bin/python -m scripts.heatflux_audit.m4 study      # unchanged M3 four-case protocol

Each stage writes its own section of results/milestone_4.json.
"""
import argparse
import json
import os
from time import process_time

import numpy as np
from scipy.special import expit

from ._common import RESULTS, provenance, save, stefan_params
from .m2 import benchmark
from .m3 import compare_alignments, summarize
from src.cutcell_stefan import CutCellStefan1D, similarity_cell_averages
from src.energy import mdot_from_probes_2d
from src.mirrored_stefan import MirroredStefan, MirroredStefanOptions
from src.stefan1d import StefanReference, phase_rhs_1d

OUT = "milestone_4.json"
GRIDS = (("coarse", 1e-3 / 2, 1.25e-4), ("fine", 2.5e-4, 3.125e-5))
REF = StefanReference(stefan_params(800, lx=0.4))
THETA_W = REF.T_wall - REF.T_sat


def operator_for(dx, alpha_min=0.5):
    return CutCellStefan1D(dx, REF.k, REF.rho * REF.Cp, REF.rho * REF.h, THETA_W, alpha_min)


def update(section, value):
    path = os.path.join(RESULTS, OUT)
    payload = {}
    if os.path.exists(path):
        with open(path) as f:
            payload = json.load(f)
        payload.pop("provenance", None)
    value = dict(value, provenance=provenance())
    payload[section] = value
    save(OUT, payload)


# ── isolated operator ───────────────────────────────────────────────────────

def linear_cell_averages(dx, n, delta):
    lo = dx * np.arange(n)
    hi = np.maximum(np.minimum(lo + dx, delta), lo)
    return THETA_W * ((hi - lo) - (hi**2 - lo**2) / (2 * delta)) / dx


def trajectory(dx, dt, t0, t1, alpha_min=0.5, frozen=False, init=None, sample_every=None):
    """Advance the standalone operator; check energy and bounds at every step."""
    op = operator_for(dx, alpha_min)
    n = int(round(0.2 / dx))
    delta = float(REF.delta(t0))
    theta = similarity_cell_averages(REF, dx, n, t0) if init is None else init(dx, n, delta)
    energy0, sensible0 = op.total_energy(theta, delta), op.sensible(theta)
    wall = interface = 0.0
    worst = dict(residual=0.0, step_residual=0.0, min_vapour=np.inf, max=-np.inf)
    events = dict(split=0, merge=0, face=0)
    jumps, steps = [], int(round((t1 - t0) / dt))
    rate_dev = 0.0
    samples = []
    start = process_time()
    q_prev = None
    for step in range(steps):
        before = op.total_energy(theta, delta)
        new, delta_new, f, ev = op.advance(theta, delta, dt, delta_new=delta if frozen else None)
        wall += dt * f.q_wall
        interface += dt * f.q_interface
        step_res = op.total_energy(new, delta_new) - before - dt * f.q_wall
        if frozen:
            step_res += dt * f.q_interface   # fixed front: interface heat leaves the domain
        worst["step_residual"] = max(worst["step_residual"], abs(step_res))
        cut_before, cut_after = int(delta // dx), int(delta_new // dx)
        events["face"] += cut_after - cut_before
        for key in ("split", "merge"):
            events[key] += ev[key]
        if q_prev is not None and (ev["split"] or ev["merge"] or cut_after != cut_before):
            jumps.append(abs(f.q_interface - q_prev) / f.q_interface)
        q_prev = f.q_interface
        theta, delta = new, delta_new
        vapour = theta[: int(np.ceil(delta / dx))]
        worst["min_vapour"] = min(worst["min_vapour"], float(vapour.min()))
        worst["max"] = max(worst["max"], float(theta.max()))
        if not frozen:
            t = t0 + (step + 1) * dt
            rate_dev = max(rate_dev, abs(f.q_interface / REF.interface_flux(t - dt) - 1))
        if sample_every and (step + 1) % sample_every == 0:
            samples.append(dict(elapsed=(step + 1) * dt, delta=delta, q_interface=f.q_interface))
    cpu = process_time() - start
    total = op.total_energy(theta, delta) - energy0 - wall + (interface if frozen else 0.0)
    worst["residual"] = abs(total)
    out = dict(dx=dx, dt=dt, t0=t0, t1=t1, steps=steps, alpha_min=alpha_min, frozen=frozen,
               cpu_seconds=cpu, cpu_us_per_step=1e6 * cpu / steps, events=events,
               max_relative_q_change_at_events=max(jumps, default=None),
               final_energy_residual=total, max_step_energy_residual=worst["step_residual"],
               min_vapour_superheat=worst["min_vapour"], max_superheat=worst["max"],
               wall_heat=wall, interface_heat=interface, delta=delta, samples=samples)
    if not frozen:
        exact = float(REF.delta(t1))
        d_sens = op.sensible(theta) - sensible0
        exact_sens = REF.stored_energy(t1) - REF.stored_energy(t0)
        out.update(
            front_position_error=(delta - exact) / exact,
            displacement_error=(delta - REF.delta(t0)) / (exact - REF.delta(t0)) - 1,
            latent_error=REF.rho * REF.h * (delta - REF.delta(t0)) / REF.latent_energy(t0, t1) - 1,
            sensible_error=d_sens / exact_sens - 1, sensible_error_J=d_sens - exact_sens,
            wall_error=wall / REF.cumulative_wall_heat(t0, t1) - 1,
            max_rate_relative_error=rate_dev,
            final_cell_average_error=float(np.max(np.abs(theta - similarity_cell_averages(REF, dx, theta.size, t1)))),
        )
    else:
        out["final_theta"] = None
        out["linear_steady_max_error"] = float(np.max(np.abs(theta - linear_cell_averages(dx, theta.size, delta))))
    return out


def start_times(dx):
    """t0 values placing the front at a chosen fraction alpha of a cell."""
    def at(alpha, cells):
        delta = (cells + alpha) * dx
        return float(delta**2 / (4 * REF.xi**2 * REF.alpha))
    return at


def stage_operator():
    results = {}
    # O1. Stationary interface: exact linear steady state and relaxation from cold vapour.
    stationary = []
    for dx, dt in ((5e-4, 1.25e-4), (2.5e-4, 3.125e-5)):
        op = operator_for(dx)
        n = int(round(0.2 / dx))
        for alpha in (0.567, 0.817, 0.3):          # ICV both one and two cells
            delta = (34 + alpha) * 5e-4
            lin = linear_cell_averages(dx, n, delta)
            one, _, f, _ = op.advance(lin, delta, dt, delta_new=delta)
            stationary.append(dict(dx=dx, alpha=alpha, delta=delta, one_step_max_change=float(np.max(np.abs(one - lin))),
                                   q_interface=f.q_interface, exact_q=REF.k * THETA_W / delta))
        relax = trajectory(dx, dt, 30.0, 30.0 + 40.0, frozen=True, init=lambda d, n, de: np.zeros(n))
        stationary.append(dict(relaxation_from_cold=relax))
    results["stationary"] = stationary

    # O2. Moving within one cell (no ICV or cut-cell event), O3 crossings.
    dx, dt = 5e-4, 1.25e-4
    at = start_times(dx)
    t_in = at(0.70, 33)
    within = trajectory(dx, dt, t_in, t_in + 0.4)
    t_face = at(0.97, 33)
    face = trajectory(dx, dt, t_face, t_face + 0.4)
    t_centre = at(0.47, 34)
    centre = trajectory(dx, dt, t_centre, t_centre + 0.4)
    results["within_one_cell"] = within
    results["face_crossing"] = face
    results["icv_split_at_centre"] = centre

    # O4-O7. Repeated crossings, two alignments, three grids; M3 window.
    t_a = 2.0
    delta_a = float(REF.delta(t_a))
    t_b = float(t_a * ((delta_a + 1.25e-4) / delta_a) ** 2)
    repeated, m3_window = [], []
    for dx, dt in ((1e-3, 5e-4), (5e-4, 1.25e-4), (2.5e-4, 3.125e-5)):
        for name, t0 in (("A", t_a), ("B", t_b)):
            repeated.append(dict(alignment=name, **trajectory(dx, dt, t0, t0 + 10.0, sample_every=round(0.5 / dt))))
        for name, t0 in (("A", 30.0), ("B", 30.448531)):
            m3_window.append(dict(alignment=name, **trajectory(dx, dt, t0, t0 + 5.0)))
    for rows in (repeated, m3_window):
        for coarse, fine in zip(rows[:-2], rows[2:]):
            fine["observed_order_displacement"] = float(np.log2(abs(coarse["displacement_error"])
                                                                / abs(fine["displacement_error"])))
            fine["observed_order_sensible"] = float(np.log2(abs(coarse["sensible_error"])
                                                            / abs(fine["sensible_error"])))
    results["repeated_crossings_t2_to_t12"] = repeated
    results["m3_window_cell_average_start"] = m3_window

    # Point-value start (the M3 array, cell-centre exact values taken as averages).
    def point(dx, n, delta):
        theta = REF.temperature((np.arange(n) + 0.5) * dx, 30.0) - REF.T_sat
        return theta
    results["m3_window_point_value_start"] = [
        trajectory(dx, dt, 30.0, 35.0, init=point) for _, dx, dt in GRIDS]

    # O8. Small cut-cell ablation: merging threshold versus the local positivity limit.
    ablation = []
    for alpha_min in (0.5, 0.25, 0.1, 0.02):
        op = operator_for(5e-4, alpha_min)
        row = dict(alpha_min=alpha_min, local_step_limit=op.local_step_limit(), dt=1.25e-4)
        try:
            run = trajectory(5e-4, 1.25e-4, t_a, t_a + 4.0, alpha_min=alpha_min)
            row.update({k: run[k] for k in ("min_vapour_superheat", "max_superheat", "max_step_energy_residual",
                                            "displacement_error", "max_rate_relative_error", "events")})
        except (ValueError, FloatingPointError) as error:
            row["error"] = str(error)
        row["min_vapour_superheat"] = row.get("min_vapour_superheat")
        ablation.append(row)
    results["small_cut_cell_ablation"] = ablation
    update("isolated_operator", results)


# ── M3 local replay ─────────────────────────────────────────────────────────

REPLAY_ELAPSED = 1.795750


def capture(store, target):
    def observe(p, ref, x, phi, T, sample):
        if abs(sample["elapsed"] - target) < 0.25 * p.dt:
            store.update(p=p, x=x.copy(), phi=phi.copy(), T=T.copy())
        return {}
    return observe


def stage_replay():
    dt, nx = 1.25e-4, 400
    every = round(REPLAY_ELAPSED / dt)
    legacy_state, cut_state = {}, {}
    legacy = benchmark(nx=nx, dt=dt, duration=1.8, name="coarse_A_legacy", save_every=every,
                       wall_options=MirroredStefanOptions(track_cell_crossings=True),
                       observe=capture(legacy_state, REPLAY_ELAPSED))
    p, x, phi, T = (legacy_state[k] for k in ("p", "x", "phi", "T"))
    t = 30.0 + REPLAY_ELAPSED
    half = nx
    count = int(np.count_nonzero(phi[0, half:] >= 0.5))
    edge = half + count - 1

    # (a) the legacy step from the stored state reproduces the M3 undershoot.
    wall = MirroredStefan(p, phi, T, np.zeros_like(phi), np.zeros_like(phi), MirroredStefanOptions())
    mdot = mdot_from_probes_2d(T, phi, p, probe_cells=2.0)
    _, T_legacy = wall.step(phi, T, mdot)

    # (b) the cut-cell operator applied to the same legacy state.
    op = operator_for(p.dx)
    theta = T[0, half:] - p.T_sat
    delta = p.dx * phi[0, half:].sum()
    f = op.fluxes(theta, delta)
    new_theta, delta_new, _, _ = op.advance(theta, delta, dt, fluxes=f)
    icv_cells = list(range(f.j, int(np.ceil(delta / p.dx))))
    same_state = dict(
        delta_from_volume=delta, interface_from_phase=float(abs(x[edge]) + p.dx * (phi[0, edge] - 0.5)
                                                            / (phi[0, edge] - phi[0, edge + 1])),
        icv_cells_distance=[(m + 0.5) * p.dx for m in icv_cells], icv_volume=f.volume,
        icv_mean_superheat=f.theta_icv, conduction_into_icv=float(f.faces[-1]),
        interface_flux=f.q_interface, exact_interface_flux=float(REF.interface_flux(t)),
        icv_superheat_next=float(p.dx * new_theta[f.j:].sum() / (delta_new - f.j * p.dx)),
        positivity_margin=1 - dt * op.k * (1 / (0.5 * (p.dx + f.volume)) + 2 / f.volume) / (op.rho_cp * f.volume),
        edge_cell_distance=float(abs(x[edge])), edge_cell_next_cutcell=float(new_theta[count - 1]),
        edge_cell_next_legacy=float(T_legacy[0, edge] - p.T_sat),
        edge_cell_now=float(T[0, edge] - p.T_sat),
    )

    # (c) the M4 coupled trajectory to the same instant.
    cut = benchmark(nx=nx, dt=dt, duration=1.8, name="coarse_A_cutcell", save_every=every,
                    wall_options=MirroredStefanOptions(track_cell_crossings=True, thermal_operator="cutcell",
                                                       cut_source_kernel="central"),
                    observe=capture(cut_state, REPLAY_ELAPSED))
    Tc, phic = cut_state["T"], cut_state["phi"]
    theta_c = Tc[0, half:] - p.T_sat
    delta_c = p.dx * phic[0, half:].sum()
    fc = op.fluxes(theta_c, delta_c)
    exact_avg = similarity_cell_averages(REF, p.dx, nx, t)
    m = int(round(abs(x[edge]) / p.dx - 0.5))
    coupled = dict(
        delta_from_volume=delta_c, exact_delta=float(REF.delta(t)),
        cell_at_m3_edge_superheat=float(theta_c[m]), cell_at_m3_edge_exact_average=float(exact_avg[m]),
        icv_volume=fc.volume, icv_mean_superheat=fc.theta_icv, conduction_into_icv=float(fc.faces[-1]),
        interface_flux=fc.q_interface, exact_interface_flux=float(REF.interface_flux(t)),
        min_vapour_superheat_seen=cut["records"][-1]["vapour_temperature_min_seen"] - p.T_sat,
        temperature_min_seen=cut["records"][-1]["temperature_min_seen"],
        status=cut["records"][-1]["status"], cpu_seconds=cut["cpu_seconds"],
        max_physical_energy_residual=max(float(np.max(np.abs(r["physical_energy_residual"])))
                                         for r in cut["records"]),
    )
    update("m3_local_replay", dict(
        description="Coarse A at elapsed 1.795750 s: M3 undershoot step versus the cut-cell operator.",
        units="Superheat K relative to saturation, flux W/m^2, distance m (right half).",
        legacy_cpu_seconds=legacy["cpu_seconds"], legacy_status=legacy["records"][-1]["status"],
        same_state=same_state, m4_trajectory=coupled,
    ))


# ── four-case study ─────────────────────────────────────────────────────────

def cell_average_start(p, ref, x, t):
    nx = p.Nx // 2
    averages = similarity_cell_averages(ref, p.dx, nx, t)
    return p.T_sat + averages[np.floor(np.abs(x) / p.dx).astype(int)]


def light_observe(p, ref, x, phi, T, sample):
    return dict(exact_cell_average_sensible=float(
        p.rho_v * p.Cp_v * p.dx * similarity_cell_averages(ref, p.dx, p.Nx // 2, sample["time"]).sum()))


def phase_only(nx, dt, start, duration, gamma, eps_factor=1.5):
    """Attribution: the same phase update driven by the exact analytical rate."""
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=dt, eps=eps_factor * 0.2 / nx, sigma=0.0)
    p.gamma = gamma
    s = (np.arange(nx) + 0.5) * p.dx
    a = expit((REF.delta(start) - s) / p.eps)
    gaps = []
    steps = int(round(duration / dt))
    for step in range(steps):
        kernel = np.zeros_like(a)
        kernel[1:-1] = np.abs(a[2:] - a[:-2])
        rate = REF.rho * REF.speed(start + step * dt) * kernel / (p.dx * kernel.sum())
        a = a + dt * phase_rhs_1d(a, rate, p.gamma, p)
        if (step + 1) % round(0.5 / dt) == 0:
            m = np.flatnonzero(a < 0.5)[0]
            front = (m - 0.5 + (a[m - 1] - 0.5) / (a[m - 1] - a[m])) * p.dx
            exact = float(REF.delta(start + (step + 1) * dt))
            gaps.append(dict(elapsed=(step + 1) * dt, front_minus_volume=front - p.dx * a.sum(),
                             volume_minus_exact=p.dx * a.sum() - exact,
                             displacement_error=(front - REF.delta(start)) / (exact - REF.delta(start)) - 1))
    return gaps


def stage_study(include_sensitivity=True):
    start_a = 30.0
    front_a = REF.delta(start_a)
    start_b = float(start_a * ((front_a + 0.000125) / front_a) ** 2)
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5,
                                    thermal_operator="cutcell", cut_source_kernel="central")
    variants = [("primary_m3_initial_arrays", None)]
    if include_sensitivity:
        variants.append(("sensitivity_cell_average_start", cell_average_start))
    study = {}
    for label, init in variants:
        runs = []
        for grid, nx, dt in (("coarse", 400, 0.000125), ("fine", 800, 0.00003125)):
            for alignment, start in (("A", start_a), ("B", start_b)):
                run = benchmark(nx=nx, dt=dt, duration=5.0, start_time=start, observe=light_observe,
                                name=f"{grid}_{alignment}", wall_options=options, initial_temperature=init)
                run["summary"] = summarize(run)
                print(label, run["name"], run["cpu_seconds"], run["summary"]["checks_through_terminal_state"],
                      flush=True)
                runs.append(run)
        study[label] = dict(runs=runs, alignment=compare_alignments(runs))
        update("four_case_study", dict(protocol="docs/audit/MILESTONE_3_PROTOCOL.md (unchanged)",
                                       operator="cutcell", alpha_min=0.5, **study))
    attribution = []
    for grid, nx, dt in (("coarse", 400, 0.000125), ("fine", 800, 0.00003125)):
        gamma = next(r for r in study["primary_m3_initial_arrays"]["runs"]
                     if r["name"] == f"{grid}_A")["properties"]["gamma"]
        start = process_time()
        gaps = phase_only(nx, dt, 30.0, 5.0, gamma)
        attribution.append(dict(grid=grid, gamma=gamma, cpu_seconds=process_time() - start, samples=gaps))
    update("phase_transport_attribution", dict(
        description="Phase update alone driven by the exact analytical rate, same kernel, mobility and width.",
        runs=attribution))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("operator", "replay", "study"))
    args = parser.parse_args()
    {"operator": stage_operator, "replay": stage_replay, "study": stage_study}[args.stage]()


if __name__ == "__main__":
    main()
