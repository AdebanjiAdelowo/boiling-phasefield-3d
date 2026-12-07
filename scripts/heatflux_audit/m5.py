"""M5: cell-average initialisation and the phase-field front lag.

Run from the repository root (see docs/audit/MILESTONE_5_PROTOCOL.md):

    .venv/bin/python -m scripts.heatflux_audit.m5 init      # I1 initialisation verification
    .venv/bin/python -m scripts.heatflux_audit.m5 phase     # phase-only exact-rate study
    .venv/bin/python -m scripts.heatflux_audit.m5 coupled   # only if the phase criteria pass

Each stage writes its own section of results/milestone_5.json.
"""
import argparse
import json
import os
from time import process_time

import numpy as np
from scipy.special import expit, logit

from ._common import RESULTS, provenance, save, stefan_params
from .m2 import benchmark
from .m3 import compare_alignments, summarize
from src.cutcell_stefan import (CutCellStefan1D, mirrored_initial_temperature,
                                similarity_cell_averages, source_kernel)
from src.mirrored_stefan import MirroredStefanOptions
from src.stefan1d import StefanReference

OUT = "milestone_5.json"
REF = StefanReference(stefan_params(800, lx=0.4))
GRIDS = (("coarse", 400, 0.000125), ("fine", 800, 0.00003125))
T_A = 30.0
DELTA_A = float(REF.delta(T_A))
T_B = float(T_A * ((DELTA_A + 0.000125) / DELTA_A) ** 2)
# M4 mobilities gamma = U_* (milestone_4.json, primary runs).
GAMMA = {("coarse", "A"): 0.00028202695229189215, ("coarse", "B"): 0.0002799225280682362,
         ("fine", "A"): 0.00028088688707613563, ("fine", "B"): 0.00027880248030279106}


def update(section, value):
    path = os.path.join(RESULTS, OUT)
    payload = {}
    if os.path.exists(path):
        with open(path) as f:
            payload = json.load(f)
        payload.pop("provenance", None)
    payload[section] = dict(value, provenance=provenance())
    save(OUT, payload)


def grid_params(nx, dt, eps_factor=1.5):
    return stefan_params(2 * nx, lx=0.4, ny=2, dt=dt, eps=eps_factor * 0.2 / nx, sigma=0.0)


def start_time_for(delta):
    return float(delta**2 / (4 * REF.xi**2 * REF.alpha))


# ── I1: initialisation ──────────────────────────────────────────────────────

def stage_init():
    rows = []
    for grid, nx, dt in GRIDS:
        p = grid_params(nx, dt)
        x = (np.arange(p.Nx) - nx + 0.5) * p.dx
        op = CutCellStefan1D(p.dx, p.k_v, p.rho_v * p.Cp_v, p.rho_v * p.h_lv, p.T_wall - p.T_sat)
        for alignment, t0 in (("A", T_A), ("B", T_B)):
            phi = expit((REF.delta(t0) - np.abs(x)) / p.eps)
            delta = float(REF.delta(t0))
            delta_v = p.dx * phi[nx:].sum()
            for init in ("cell_average", "cell_centre"):
                T = mirrored_initial_temperature(p, REF, x, t0, init)
                theta = T[nx:] - p.T_sat
                sensible = p.rho_v * p.Cp_v * p.dx * theta.sum()
                beyond = p.dx * np.arange(nx) >= delta
                q = op.fluxes(theta, delta_v).q_interface
                rows.append(dict(
                    grid=grid, alignment=alignment, initialization=init, t0=t0,
                    sensible=sensible, exact_sensible=float(REF.stored_energy(t0)),
                    sensible_relative_error=sensible / REF.stored_energy(t0) - 1,
                    max_superheat_beyond_front=float(np.max(np.abs(theta[beyond]))),
                    mirror_exact=bool(np.array_equal(T, T[::-1])),
                    latent_volume=delta_v, exact_delta=delta,
                    latent_relative_error=delta_v / delta - 1,
                    initial_q_interface=q, exact_q_interface=float(REF.interface_flux(t0)),
                    q_relative_error=q / REF.interface_flux(t0) - 1,
                ))
    checks = all(r["sensible_relative_error"] == 0 or abs(r["sensible_relative_error"]) <= 1e-12
                 for r in rows if r["initialization"] == "cell_average")
    checks &= all(r["max_superheat_beyond_front"] == 0 and r["mirror_exact"] and abs(r["q_relative_error"]) <= 0.01
                  for r in rows if r["initialization"] == "cell_average")
    update("initialisation", dict(rows=rows, cell_average_passes=bool(checks)))
    for r in rows:
        print(r["grid"], r["alignment"], r["initialization"], f"{r['sensible_relative_error']:.2e}",
              f"{r['latent_relative_error']:.2e}", f"{r['q_relative_error']:+.4f}")


# ── phase-only exact-rate study ─────────────────────────────────────────────

def phase_rhs_batch(phi, source, gamma, eps, dx):
    """Row-wise `phase_rhs_1d` arithmetic (rho_v = 1 folded into source)."""
    dphi_f = (phi[:, 1:] - phi[:, :-1]) / dx
    phi_f = 0.5 * (phi[:, 1:] + phi[:, :-1])
    mag_f = np.sqrt(dphi_f ** 2 + 1e-14)
    J_f = gamma[:, None] * (eps[:, None] * dphi_f - phi_f * (1.0 - phi_f) / mag_f * dphi_f)
    rhs = np.zeros_like(phi)
    rhs[:, :-1] += J_f / dx
    rhs[:, 1:] -= J_f / dx
    return rhs + source


def phase_rows(grid):
    rows = []
    kernels = (("K1", "central", True), ("K2", "logistic", True),
               ("K3", "central", False), ("K4", "logistic", False))
    for name, kind, norm in kernels:
        for alignment, t0 in (("A", T_A), ("B", T_B)):
            rows.append(dict(block="K", label=f"{name}_{alignment}", kernel=kind, normalised=norm,
                             gamma=GAMMA[grid, alignment], gamma_factor=1.0, eps_factor=1.5,
                             t0=t0, alignment=alignment, offset=None))
    for factor in (0.5, 2.0, 4.0, 8.0):
        for name, kind in (("K1", "central"), ("K2", "logistic")):
            rows.append(dict(block="G", label=f"{name}_gamma{factor:g}", kernel=kind, normalised=True,
                             gamma=factor * GAMMA[grid, "A"], gamma_factor=factor, eps_factor=1.5,
                             t0=T_A, alignment="A", offset=None))
    for width in (1.0, 2.0, 3.0):
        for name, kind in (("K1", "central"), ("K2", "logistic")):
            rows.append(dict(block="W", label=f"{name}_eps{width:g}dx", kernel=kind, normalised=True,
                             gamma=GAMMA[grid, "A"], gamma_factor=1.0, eps_factor=width,
                             t0=T_A, alignment="A", offset=None))
    return rows


def offset_rows(grid, dx):
    rows = []
    for f in (0.0, 0.25, 0.5, 0.75):
        for name, kind in (("K1", "central"), ("K2", "logistic")):
            rows.append(dict(block="L", label=f"{name}_offset{f:g}", kernel=kind, normalised=True,
                             gamma=GAMMA[grid, "A"], gamma_factor=1.0, eps_factor=1.5,
                             t0=start_time_for(DELTA_A + f * dx), alignment="A", offset=f))
    return rows


def estimators(phi, s, dx, eps):
    m = np.argmax(phi < 0.5, axis=1)
    r = np.arange(phi.shape[0])
    lo, hi = phi[r, m - 1], phi[r, m]
    e1 = (m - 0.5 + (lo - 0.5) / (lo - hi)) * dx
    e2 = dx * phi.sum(axis=1)
    band = (phi > 1e-3) & (phi < 1 - 1e-3)
    w = np.where(band, phi * (1 - phi), 0.0)
    clipped = np.clip(phi, 1e-3, 1 - 1e-3)
    z = logit(clipped)
    e3 = (w * (s + eps[:, None] * z)).sum(axis=1) / w.sum(axis=1)
    sw = w.sum(axis=1)
    sm = (w * s).sum(axis=1) / sw
    zm = (w * z).sum(axis=1) / sw
    slope = (w * (s - sm[:, None]) * (z - zm[:, None])).sum(axis=1) / (w * (s - sm[:, None]) ** 2).sum(axis=1)
    wc = source_kernel(phi, "central")
    e4 = (wc * s).sum(axis=1) / wc.sum(axis=1)
    crossings = np.count_nonzero(np.diff(phi >= 0.5, axis=1), axis=1)
    return e1, e2, e3, e4, -1.0 / slope / eps, crossings


def run_batch(grid, nx, dt, rows, duration=5.0):
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    n = len(rows)
    gamma = np.array([r["gamma"] for r in rows])
    eps = np.array([r["eps_factor"] * dx for r in rows])
    t0 = np.array([r["t0"] for r in rows])
    logistic = np.array([r["kernel"] == "logistic" for r in rows])
    normalised = np.array([r["normalised"] for r in rows])
    delta0 = REF.delta(t0)
    phi = expit((delta0[:, None] - s) / eps[:, None])
    phi0_volume = dx * phi.sum(axis=1)
    mass_in = np.zeros(n)
    phase_min = phi.min(axis=1)
    phase_max = phi.max(axis=1)
    steps = int(round(duration / dt))
    every = int(round(0.05 / dt))
    samples = []
    bad_crossings = np.zeros(n, dtype=int)
    start = process_time()
    for step in range(steps):
        speed = REF.rho * REF.speed(t0 + step * dt)          # exact mass flux, left rule
        w = np.where(logistic[:, None], source_kernel(phi, "logistic"), source_kernel(phi, "central"))
        scale = np.where(normalised, 1.0 / (dx * w.sum(axis=1)),
                         np.where(logistic, 1.0 / eps, 1.0 / (2 * dx)))
        source = speed[:, None] * w * scale[:, None] / REF.rho
        mass_in += dt * dx * source.sum(axis=1)
        phi = phi + dt * phase_rhs_batch(phi, source, gamma, eps, dx)
        np.minimum(phase_min, phi.min(axis=1), out=phase_min)
        np.maximum(phase_max, phi.max(axis=1), out=phase_max)
        if (step + 1) % every == 0:
            e1, e2, e3, e4, width, crossings = estimators(phi, s, dx, eps)
            bad_crossings += crossings != 1
            samples.append(dict(elapsed=(step + 1) * dt, exact=REF.delta(t0 + (step + 1) * dt),
                                e1=e1, e2=e2, e3=e3, e4=e4, width=width))
    cpu = process_time() - start
    exact_final = samples[-1]["exact"]
    out = []
    for i, row in enumerate(rows):
        gaps = np.array([smp["e1"][i] - smp["e2"][i] for smp in samples])
        late = np.array([smp["elapsed"] >= 0.5 - 1e-12 for smp in samples])
        final = samples[-1]
        disp = exact_final[i] - delta0[i]
        out.append(dict(
            row, grid=grid,
            gap_final=float(gaps[-1]), max_abs_gap_late=float(np.max(np.abs(gaps[late]))),
            gap_series=[float(g) for g in gaps[::5]], gap_series_elapsed=[float(smp["elapsed"]) for smp in samples[::5]],
            displacement_error={k: float((final[k][i] - delta0[i]) / disp - 1) for k in ("e1", "e2", "e3", "e4")},
            position_error_m={k: float(final[k][i] - exact_final[i]) for k in ("e1", "e2", "e3", "e4")},
            width_ratio_final=float(final["width"][i]),
            phase_min=float(phase_min[i]), phase_max=float(phase_max[i]),
            mass_residual_m=float(dx * phi[i].sum() - phi0_volume[i] - mass_in[i]),
            exact_volume_error_m=float(final["e2"][i] - exact_final[i]),
            nonsingle_crossing_samples=int(bad_crossings[i]),
        ))
    return out, cpu


def evaluate_phase(rows):
    """Protocol section 3 criteria for K2 against K1."""
    by = {(r["grid"], r["label"]): r for r in rows}
    result = dict(per_case={}, criteria={})
    c1 = c4 = True
    for grid in ("coarse", "fine"):
        for alignment in ("A", "B"):
            k1, k2 = by[grid, f"K1_{alignment}"], by[grid, f"K2_{alignment}"]
            red_final = 1 - abs(k2["gap_final"]) / abs(k1["gap_final"])
            red_max = 1 - k2["max_abs_gap_late"] / k1["max_abs_gap_late"]
            e1 = abs(k2["displacement_error"]["e1"]) < abs(k1["displacement_error"]["e1"])
            result["per_case"][f"{grid}_{alignment}"] = dict(
                gap_reduction_final=red_final, gap_reduction_max=red_max, e1_displacement_improved=e1)
            c1 &= red_final >= 0.5 and red_max >= 0.5
            c4 &= e1
    spread = {}
    c2 = True
    for grid in ("coarse", "fine"):
        for kernel in ("K1", "K2"):
            gaps = [by[grid, f"{kernel}_offset{f:g}"]["gap_final"] for f in (0.0, 0.25, 0.5, 0.75)]
            spread[f"{grid}_{kernel}"] = max(gaps) - min(gaps)
        c2 &= spread[f"{grid}_K2"] <= spread[f"{grid}_K1"]
    k2_rows = [r for r in rows if r["kernel"] == "logistic" and r["normalised"]]
    c3 = all(r["phase_min"] >= -1e-8 and r["phase_max"] <= 1 + 1e-8 and abs(r["mass_residual_m"]) <= 1e-15
             and r["nonsingle_crossing_samples"] == 0 for r in k2_rows)
    result["alignment_spread_m"] = spread
    result["criteria"] = dict(gap_reduction=bool(c1), alignment_spread=bool(c2),
                              bounds_mass_geometry=bool(c3), e1_displacement=bool(c4))
    result["justified_improvement"] = all(result["criteria"].values())
    return result


def stage_phase():
    all_rows, cpu = [], {}
    for grid, nx, dt in GRIDS:
        rows = phase_rows(grid) + offset_rows(grid, 0.2 / nx)
        out, seconds = run_batch(grid, nx, dt, rows)
        all_rows += out
        cpu[grid] = seconds
        print(grid, "rows", len(rows), "cpu", round(seconds, 1), flush=True)
    evaluation = evaluate_phase(all_rows)
    reproduction = {grid: next(r for r in all_rows if r["grid"] == grid and r["label"] == "K1_A")["gap_final"]
                    for grid in ("coarse", "fine")}
    update("phase_only", dict(
        description="Exact analytical mass flux; batched phase_rhs_1d arithmetic; one half-domain per row.",
        cpu_seconds=cpu, m4_attribution_reproduction_gap_m=reproduction,
        m4_attribution_reference_gap_m=dict(coarse=-22.6e-6, fine=-14.35e-6),
        rows=all_rows, evaluation=evaluation))
    for r in all_rows:
        print(r["grid"], r["label"], f"gap {1e6 * r['gap_final']:+.2f} um", f"max {1e6 * r['max_abs_gap_late']:.2f}",
              {k: round(100 * v, 3) for k, v in r["displacement_error"].items()}, f"w {r['width_ratio_final']:.4f}",
              f"phi [{r['phase_min']:.1e},{r['phase_max'] - 1:.1e}]", f"m {r['mass_residual_m']:.1e}",
              r["nonsingle_crossing_samples"])
    print(json.dumps(evaluation, indent=1, default=float))


# ── coupled confirmation ────────────────────────────────────────────────────

def stage_coupled():
    with open(os.path.join(RESULTS, OUT)) as f:
        phase = json.load(f)["phase_only"]["evaluation"]
    if not phase["justified_improvement"]:
        raise SystemExit("Protocol section 3 not met: coupled confirmation is not run.")
    with open(os.path.join(RESULTS, "milestone_4.json")) as f:
        reference = {r["name"]: r for r in json.load(f)["four_case_study"]["sensitivity_cell_average_start"]["runs"]}
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5,
                                    thermal_operator="cutcell", cut_source_kernel="logistic")
    runs, comparison = [], {}
    for grid, nx, dt in GRIDS:
        for alignment, start in (("A", T_A), ("B", T_B)):
            run = benchmark(nx=nx, dt=dt, duration=5.0, start_time=start, name=f"{grid}_{alignment}",
                            wall_options=options,
                            initial_temperature=lambda p, ref, x, t: mirrored_initial_temperature(p, ref, x, t))
            run["summary"] = summarize(run)
            runs.append(run)
            ref_run = reference[run["name"]]
            new, old = run["records"][-1], ref_run["records"][-1]
            acc_new, acc_old = run["summary"]["terminal_accuracy"], ref_run["summary"]["terminal_accuracy"]
            gap_new = new["front"][1] - new["vapour_volume"][1]
            gap_old = old["front"][1] - old["vapour_volume"][1]
            comparison[run["name"]] = dict(
                checks=run["summary"]["checks_through_terminal_state"],
                gap_new=gap_new, gap_m4=gap_old, gap_reduction=1 - abs(gap_new) / abs(gap_old),
                accuracy_new={k: v[1] for k, v in acc_new.items()},
                accuracy_m4={k: v[1] for k, v in acc_old.items()},
                gamma=run["properties"]["gamma"], cpu_seconds=run["cpu_seconds"],
                min_vapour_superheat=new["vapour_temperature_min_seen"] - REF.T_sat,
                max_physical_energy_residual=run["summary"]["max_physical_energy_residual"],
                max_front_symmetry_m=run["summary"]["max_front_symmetry_m"],
            )
            c = comparison[run["name"]]
            c["passes"] = bool(
                all(c["checks"].values()) and c["gap_reduction"] >= 0.5
                and abs(c["accuracy_new"]["front_displacement"]) < abs(c["accuracy_m4"]["front_displacement"])
                and all(abs(c["accuracy_new"][k]) <= abs(c["accuracy_m4"][k]) + 1e-3 for k in ("latent", "sensible"))
                and c["min_vapour_superheat"] > 0)
            print(run["name"], round(run["cpu_seconds"], 1), c["passes"], f"gap {1e6 * gap_new:+.2f} vs {1e6 * gap_old:+.2f}",
                  {k: round(100 * v, 4) for k, v in c["accuracy_new"].items()}, flush=True)
            update("coupled_confirmation", dict(reference="milestone_4.json sensitivity_cell_average_start",
                                                runs=runs, comparison=comparison))
    update("coupled_confirmation", dict(reference="milestone_4.json sensitivity_cell_average_start",
                                        runs=runs, comparison=comparison, alignment=compare_alignments(runs),
                                        all_pass=all(c["passes"] for c in comparison.values())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("init", "phase", "coupled"))
    args = parser.parse_args()
    {"init": stage_init, "phase": stage_phase, "coupled": stage_coupled}[args.stage]()


if __name__ == "__main__":
    main()
