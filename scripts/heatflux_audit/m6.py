"""M6: post-hoc re-scoring of M5 kernel evidence and coupled confirmation.

Run from the repository root (see docs/audit/MILESTONE_6_PROTOCOL.md):

    .venv/bin/python -m scripts.heatflux_audit.m6 rescore    # reads milestone_5.json, no simulation
    .venv/bin/python -m scripts.heatflux_audit.m6 residual   # phase-only residual histories
    .venv/bin/python -m scripts.heatflux_audit.m6 coupled    # only if the amended criteria pass

Writes results/milestone_6.json only. M5 files are read, never written.
"""
import argparse
import json
import os
from time import process_time

import numpy as np
from scipy.special import expit

from ._common import RESULTS, provenance, save
from .m2 import benchmark
from .m3 import compare_alignments, summarize
from .m5 import GRIDS, REF, T_A, T_B, phase_rhs_batch, phase_rows
from src.cutcell_stefan import mirrored_initial_temperature, source_kernel
from src.mirrored_stefan import MirroredStefanOptions

OUT = "milestone_6.json"
FROZEN_CEILING_UM = {"coarse": 5.6369, "fine": 3.4338}     # MILESTONE_6_PROTOCOL.md section 2
MASS_CEILING_M = 1e-12
BUDGET_K1_RERUN_S = 280.0


def load(name):
    with open(os.path.join(RESULTS, name)) as f:
        return json.load(f)


def update(section, value):
    path = os.path.join(RESULTS, OUT)
    payload = load(OUT) if os.path.exists(path) else {}
    payload.pop("provenance", None)
    payload[section] = dict(value, provenance=provenance())
    save(OUT, payload)


# ── re-scoring ───────────────────────────────────────────────────────────────

def stage_rescore():
    m5 = load("milestone_5.json")["phase_only"]
    rows = m5["rows"]
    by = {(r["grid"], r["label"]): r for r in rows}

    def e1(grid, label):
        return by[grid, label]["position_error_m"]["e1"]

    thresholds, spreads = {}, {}
    for grid in ("coarse", "fine"):
        lag = 0.5 * (abs(e1(grid, "K1_A")) + abs(e1(grid, "K1_B")))
        ceiling = 0.25 * lag
        assert round(1e6 * ceiling, 4) == FROZEN_CEILING_UM[grid], (grid, 1e6 * ceiling)
        thresholds[grid] = dict(k1_e1_A=e1(grid, "K1_A"), k1_e1_B=e1(grid, "K1_B"),
                                reference_lag=lag, ceiling=ceiling)
        spreads[grid] = {k: abs(e1(grid, f"{k}_A") - e1(grid, f"{k}_B")) for k in ("K1", "K2")}
        spreads[grid]["ratio_K2_to_K1"] = spreads[grid]["K2"] / spreads[grid]["K1"]

    def rows_of(kind):
        return [r for r in rows if r["kernel"] == kind and r["normalised"]]

    def common(kind):
        selected = rows_of(kind)
        label = "K2" if kind == "logistic" else "K1"
        return dict(
            A_mass=max(abs(r["mass_residual_m"]) for r in selected) <= MASS_CEILING_M,
            max_abs_mass_residual_m=max(abs(r["mass_residual_m"]) for r in selected),
            bounds_geometry=all(r["phase_min"] >= -1e-8 and r["phase_max"] <= 1 + 1e-8
                                and r["nonsingle_crossing_samples"] == 0 for r in selected),
            B_alignment=all(spreads[g][label] <= thresholds[g]["ceiling"] for g in ("coarse", "fine")),
        )

    original = m5["evaluation"]
    k2 = common("logistic")
    k2.update(gap_reduction=original["criteria"]["gap_reduction"],
              e1_displacement=original["criteria"]["e1_displacement"])
    k2["passes"] = all(k2[k] for k in ("A_mass", "bounds_geometry", "B_alignment", "gap_reduction", "e1_displacement"))
    k1 = common("central")
    k1["passes"] = all(k1[k] for k in ("A_mass", "bounds_geometry", "B_alignment"))
    k1["note"] = "Gap-reduction and E1 criteria are defined relative to K1 and do not apply to it."
    update("rescore", dict(
        label="Post-hoc re-scoring of frozen M5 evidence; not an independent validation.",
        source=dict(file="milestone_5.json", section="phase_only", commit=m5["provenance"]["commit"]),
        original_m5=dict(criteria=original["criteria"], justified_improvement=original["justified_improvement"],
                         decision="CONDITIONAL GO (unchanged)"),
        frozen_thresholds=thresholds, alignment_spreads_m=spreads,
        supplementary_offset_spreads_m=original["alignment_spread_m"],
        amended_m6=dict(K2=k2, K1=k1)))
    print(json.dumps(dict(thresholds=thresholds, spreads=spreads, K2=k2, K1=k1), indent=1, default=float))


# ── residual histories ──────────────────────────────────────────────────────

def residual_batch(grid, nx, dt, rows, duration=5.0):
    """The m5.run_batch arithmetic, additionally recording the mass residual."""
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    gamma = np.array([r["gamma"] for r in rows])
    eps = np.array([r["eps_factor"] * dx for r in rows])
    t0 = np.array([r["t0"] for r in rows])
    logistic = np.array([r["kernel"] == "logistic" for r in rows])
    normalised = np.array([r["normalised"] for r in rows])
    phi = expit((REF.delta(t0)[:, None] - s) / eps[:, None])
    phi0_volume = dx * phi.sum(axis=1)
    mass_in = np.zeros(len(rows))
    steps, every = int(round(duration / dt)), int(round(0.05 / dt))
    times, history = [], []
    start = process_time()
    for step in range(steps):
        speed = REF.rho * REF.speed(t0 + step * dt)
        w = np.where(logistic[:, None], source_kernel(phi, "logistic"), source_kernel(phi, "central"))
        scale = np.where(normalised, 1.0 / (dx * w.sum(axis=1)),
                         np.where(logistic, 1.0 / eps, 1.0 / (2 * dx)))
        source = speed[:, None] * w * scale[:, None] / REF.rho
        mass_in += dt * dx * source.sum(axis=1)
        phi = phi + dt * phase_rhs_batch(phi, source, gamma, eps, dx)
        if (step + 1) % every == 0:
            times.append((step + 1) * dt)
            history.append(dx * phi.sum(axis=1) - phi0_volume - mass_in)
    cpu = process_time() - start
    m = np.argmax(phi < 0.5, axis=1)
    r = np.arange(len(rows))
    e1 = (m - 0.5 + (phi[r, m - 1] - 0.5) / (phi[r, m - 1] - phi[r, m])) * dx
    gap = e1 - dx * phi.sum(axis=1)
    return np.array(times), np.array(history), gap, cpu


def drift(times, values):
    slope, intercept = np.polyfit(times, values, 1)
    fit = slope * times + intercept
    ss = np.sum((values - values.mean()) ** 2)
    r2 = 1 - np.sum((values - fit) ** 2) / ss if ss > 0 else 0.0
    tail = values[int(0.2 * len(values)):]
    consistent = bool(np.all(tail < 0) or np.all(tail > 0))
    return dict(slope_m_per_s=float(slope), r2=float(r2), sign_consistent_last80=consistent,
                systematic=bool(r2 >= 0.9 and consistent))


def stage_residual():
    m5 = {(r["grid"], r["label"]): r for r in load("milestone_5.json")["phase_only"]["rows"]}
    out, cpu = [], {}
    for grid, nx, dt in GRIDS:
        rows = [r for r in phase_rows(grid) if r["block"] == "K" and r["label"][:2] in ("K1", "K2")]
        times, history, gap, seconds = residual_batch(grid, nx, dt, rows)
        cpu[grid] = seconds
        for i, row in enumerate(rows):
            ref = m5[grid, row["label"]]
            series = history[:, i]
            out.append(dict(
                grid=grid, label=row["label"], kernel=row["kernel"],
                reproduces_m5_bitwise=bool(series[-1] == ref["mass_residual_m"] and gap[i] == ref["gap_final"]),
                final_residual_m=float(series[-1]), m5_final_residual_m=ref["mass_residual_m"],
                max_abs_residual_m=float(np.max(np.abs(series))), drift=drift(times, series),
                series_elapsed=times[::10].tolist(), series_m=series[::10].tolist()))
            print(grid, row["label"], out[-1]["reproduces_m5_bitwise"], f"{series[-1]:.2e}",
                  f"max {out[-1]['max_abs_residual_m']:.2e}", out[-1]["drift"], flush=True)
    update("residual_history", dict(
        description="New phase-only diagnostic: the eight M5 K1/K2 K-block rows with residual sampled every 0.05 s.",
        cpu_seconds=cpu, rows=out))


# ── coupled confirmation ────────────────────────────────────────────────────

def coupled_set(kernel):
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5,
                                    thermal_operator="cutcell", cut_source_kernel=kernel)
    runs = []
    for grid, nx, dt in GRIDS:
        for alignment, start in (("A", T_A), ("B", T_B)):
            run = benchmark(nx=nx, dt=dt, duration=5.0, start_time=start, name=f"{grid}_{alignment}",
                            wall_options=options,
                            initial_temperature=lambda p, ref, x, t: mirrored_initial_temperature(p, ref, x, t))
            run["summary"] = summarize(run)
            run["kernel"] = kernel
            runs.append(run)
            print(kernel, run["name"], round(run["cpu_seconds"], 1), flush=True)
    return runs


def metrics(run):
    s, f = run["summary"], run["records"][-1]
    acc = s["terminal_accuracy"]
    records = run["records"]
    return dict(
        checks=s["checks_through_terminal_state"],
        e1_displacement=acc["front_displacement"][1], e1_position_rel=acc["front_position"][1],
        e1_position_m=f["front"][1] - f["front_exact"], e2_position_m=f["vapour_volume"][1] - f["front_exact"],
        latent=acc["latent"][1], sensible=acc["sensible"][1], wall=acc["wall"][1],
        max_physical_energy_residual=s["max_physical_energy_residual"],
        max_update_energy_residual=s["max_update_energy_residual"],
        max_mass_residual=s["max_mass_residual"], max_volume_flux_mismatch=f["max_volume_flux_mismatch"],
        max_front_symmetry_m=s["max_front_symmetry_m"],
        max_phase_symmetry=max(r["phase_symmetry"] for r in records),
        max_temperature_symmetry=max(r["temperature_symmetry"] for r in records),
        min_vapour_superheat=f["vapour_temperature_min_seen"] - REF.T_sat,
        temperature_range=[f["temperature_min_seen"], f["temperature_max_seen"]],
        phase_range=[f["phase_min_seen"], f["phase_max_seen"]],
        outward=s["outward_crossings"], inward=s["inward_crossings"],
        all_two_crossings=all(r["crossings"] == 2 for r in records),
        # Safeguard counters exist on advanced states; records[0] is the initial state.
        clipping=max(r["phase_clipping"] for r in records[1:]),
        rescaling=max(r["velocity_rescaling"] for r in records[1:]),
        remap_heat=max(abs(v) for r in records[1:] for v in r["saturation_remap_heat"]),
        front_volume_gap_m=f["front"][1] - f["vapour_volume"][1], cpu_seconds=run["cpu_seconds"],
        max_rate_relative_error=s["max_rate_relative_error"],
    )


def compare(k2, k1):
    n = dict(
        N1=all(k2["checks"].values()),
        N2=abs(k2["e1_displacement"]) <= 0.5 * abs(k1["e1_displacement"])
           and abs(k2["e1_position_m"]) < abs(k1["e1_position_m"]),
        N3=abs(k2["e2_position_m"]) <= abs(k1["e2_position_m"]) + 1e-7
           and k2["max_volume_flux_mismatch"] <= 1e-15 and k2["max_mass_residual"] <= 1e-12,
        N4=all(abs(k2[q]) <= abs(k1[q]) + 1e-3 for q in ("latent", "sensible", "wall")),
        N5=k2["max_physical_energy_residual"] <= 1e-8 and k2["max_update_energy_residual"] <= 1e-8,
        N6=bool(k2["checks"]["reflection"]),
        N7=k2["min_vapour_superheat"] > 0 and bool(k2["checks"]["bounds"]) and k2["all_two_crossings"]
           and not any(k2["inward"]) and k2["clipping"] == 0 and k2["rescaling"] == 0 and k2["remap_heat"] == 0,
    )
    return {k: bool(v) for k, v in n.items()}


def stage_coupled():
    rescore = load(OUT)["rescore"]
    if not rescore["amended_m6"]["K2"]["passes"]:
        raise SystemExit("Amended M6 phase-only criteria not met: coupled confirmation is not run.")
    spent = sum(load(OUT)["residual_history"]["cpu_seconds"].values())
    k2_runs = coupled_set("logistic")
    k2_cpu = sum(r["cpu_seconds"] for r in k2_runs)
    update("coupled_raw_K2", dict(note="Checkpoint before scoring.", runs=k2_runs))
    m4_reference = {r["name"]: r for r in load("milestone_4.json")["four_case_study"]["sensitivity_cell_average_start"]["runs"]}
    if 2 * k2_cpu <= BUDGET_K1_RERUN_S:          # measured K2 + projected K1 (protocol section 5)
        k1_runs = coupled_set("central")
        comparator = "K1 rerun under identical settings"
        update("coupled_raw_K1", dict(note="Checkpoint before scoring.", runs=k1_runs))
    else:
        k1_runs = [m4_reference[r["name"]] for r in k2_runs]
        comparator = "frozen M4 sensitivity records (K1 rerun would exceed the 280 CPU s gate)"
    reproduction = {}
    if comparator.startswith("K1 rerun"):
        keys = ("front", "vapour_volume", "sensible_change", "wall_heat", "physical_energy_residual", "mass_change")
        for run in k1_runs:
            new, old = run["records"][-1], m4_reference[run["name"]]["records"][-1]
            reproduction[run["name"]] = all(np.array_equal(np.asarray(new[k], float), np.asarray(old[k], float))
                                            for k in keys)
    cases = {}
    for a, b in zip(k2_runs, k1_runs):
        m2, m1 = metrics(a), metrics(b)
        cases[a["name"]] = dict(K2=m2, K1=m1, criteria=compare(m2, m1))
    align = {}
    for kernel, runs in (("K2", k2_runs), ("K1", k1_runs)):
        align[kernel] = dict(m3=compare_alignments(runs))
        for grid in ("coarse", "fine"):
            e = {r["name"][-1]: metrics(r)["e1_position_m"] for r in runs if r["name"].startswith(grid)}
            align[kernel][f"{grid}_e1_position_spread_m"] = abs(e["A"] - e["B"])
    n8 = all(v for g in align["K2"]["m3"].values() for v in (g["five_second_checks"] or {"x": False}).values())
    for grid in ("coarse", "fine"):
        align[f"{grid}_spread_ratio_K2_to_K1"] = (align["K2"][f"{grid}_e1_position_spread_m"]
                                                  / align["K1"][f"{grid}_e1_position_spread_m"])
    all_n = all(all(c["criteria"].values()) for c in cases.values()) and n8
    update("coupled_confirmation", dict(
        comparator=comparator, k1_reproduces_m4_sensitivity_bitwise=reproduction,
        cpu_seconds=dict(K2=k2_cpu, K1=sum(r["cpu_seconds"] for r in k1_runs) if reproduction else None,
                         residual_history=spent),
        cases=cases, alignment=align, N8=bool(n8), all_non_regression_pass=bool(all_n),
        runs="coupled_raw_K2 and coupled_raw_K1 sections" if reproduction else "coupled_raw_K2; K1 in milestone_4.json"))
    for name, c in cases.items():
        print(name, c["criteria"], {k: c["K2"][k] for k in ("e1_displacement", "latent", "sensible")},
              {k: c["K1"][k] for k in ("e1_displacement", "latent", "sensible")})
    print("N8", n8, "reproduction", reproduction, "all", all_n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("rescore", "residual", "coupled"))
    args = parser.parse_args()
    {"rescore": stage_rescore, "residual": stage_residual, "coupled": stage_coupled}[args.stage]()


if __name__ == "__main__":
    main()
