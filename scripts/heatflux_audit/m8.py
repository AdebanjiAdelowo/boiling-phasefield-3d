"""M8: finest-grid alignment, floating-point drift mechanism and coupled alignment.

Run from the repository root (see docs/audit/MILESTONE_8_PROTOCOL.md):

    .venv/bin/python -m scripts.heatflux_audit.m8 pilot     # timing only, no scientific output
    .venv/bin/python -m scripts.heatflux_audit.m8 floors    # diagnostic resolution floors
    .venv/bin/python -m scripts.heatflux_audit.m8 A         # 0.125 mm logistic-only alignment
    .venv/bin/python -m scripts.heatflux_audit.m8 B         # drift mechanism (phase-only, fine grid)
    .venv/bin/python -m scripts.heatflux_audit.m8 C         # coarse coupled alignment + matched phase-only
    .venv/bin/python -m scripts.heatflux_audit.m8 A2        # optional 0.125 mm eps/dx = 3 (budget permitting)

Writes results/milestone_8.json only. Every stage is gated by a CPU ledger.
"""
import argparse
import json
import math
import os
from time import process_time

import numpy as np
from scipy.special import expit

from ._common import RESULTS, provenance, save, stefan_params
from .m2 import benchmark
from .m3 import summarize
from .m5 import REF, T_A, phase_rhs_batch, start_time_for
from .m7 import DELTA_A, GRID, OFFSETS, Kahan, gamma_rule, make_rows, run_rows, summarise_group, two_sum
from src.cutcell_stefan import mirrored_initial_temperature, source_kernel
from src.mirrored_stefan import MirroredStefanOptions

OUT = "milestone_8.json"
TOTAL_GATE_S = 580.0                     # 600 s authorised, 20 s margin
STAGE_CAP_S = {"A": 200.0, "B": 200.0, "C": 100.0, "A2": 200.0}
BAND = 1e-6                              # near-saturation band: 1 - BAND < phi < 1


def load(name=OUT):
    path = os.path.join(RESULTS, name)
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        return json.load(f)


def update(section, value, cpu=None):
    payload = load()
    payload.pop("provenance", None)
    payload[section] = dict(value, provenance=provenance())
    if cpu is not None:
        payload.setdefault("ledger", []).append(dict(stage=section, cpu_seconds=cpu))
    save(OUT, payload)


def spent():
    return sum(e["cpu_seconds"] for e in load().get("ledger", []))


def require(stage):
    projected = load()["pilot"]["projected_cpu_seconds"][stage]
    if projected > STAGE_CAP_S[stage] or spent() + projected > TOTAL_GATE_S:
        update(f"stopped_{stage}", dict(projected=projected, spent=spent(), stage_cap=STAGE_CAP_S[stage],
                                        total_gate=TOTAL_GATE_S, note="Stage not run: budget gate."))
        raise SystemExit(f"{stage}: projected {projected:.0f} s (spent {spent():.0f} s) exceeds the gate")
    return projected


def stage_a_gate(need_improve=True):
    """Protocol section 2 gate for later stages."""
    a = load().get("stage_A")
    if a is None:
        raise SystemExit("Stage A has not run.")
    g = a["group"]
    stable = (g["phase_range"][0] >= -1e-8 and g["phase_range"][1] <= 1 + 1e-8
              and g["nonsingle_crossings"] == 0 and g["max_abs_mass_residual_m"] <= 1e-12)
    improve = g["max_abs_e1_late"] < 2.415000285072716e-06 and g["spread_max_late"] < 1.7423799760045433e-06
    if not stable or (need_improve and not improve):
        raise SystemExit(f"Stage A gate not met (stable={stable}, improve={improve}).")


# ── Stage B runner ──────────────────────────────────────────────────────────

def drift_trace(duration=5.0, dt_factor=1.0, compensate=None, reference=False, stats=True,
                steps=None, bin_s=0.25):
    """Fine-grid logistic phase-only run, alignment A, exact analytical rate.

    compensate: None | "upper" | "lower" | "all" carries the TwoSum error of the
    state update (diagnostic only) for cells with phi > 1 - BAND ("upper"), the
    complement ("lower") or every cell. reference=True additionally evolves a
    fully compensated (double-double) copy for a per-cell deficit map.
    """
    nx, dt0 = GRID["fine"]
    dt = dt0 * dt_factor
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    eps = np.array([1.5 * dx])
    gamma = np.array([gamma_rule(nx, dt0)])
    phi = expit((DELTA_A - s) / eps[0])[None, :]
    lo = np.zeros_like(phi)
    phi0 = math.fsum(phi[0])
    injected = Kahan()
    if reference:
        rhi, rlo = phi.copy(), np.zeros_like(phi)
    n_steps = steps if steps is not None else int(round(duration / dt))
    per_bin = max(1, int(round(bin_s / dt)))
    bins, acc = [], None
    start = process_time()
    for step in range(n_steps):
        speed = REF.rho * REF.speed(T_A + step * dt)
        w = source_kernel(phi, "logistic")
        src = speed * w * (1.0 / (dx * w.sum(axis=1)))[:, None] / REF.rho
        inc = dt * phase_rhs_batch(phi, src, gamma, eps, dx)
        injected.add(float(dt) * float(np.sum(src)) * dx)
        new, err = two_sum(phi, inc)
        if stats:
            if acc is None:
                acc = dict(loss=0.0, absorbed=0.0, n_abs=0, n_band=0, n_one=0, n_nonzero=0, upper_loss=0.0,
                           band_inc_over_half_ulp=0.0)
            upper = phi[0] > 1 - BAND
            absorbed = (inc[0] != 0) & (new[0] == phi[0])
            acc["loss"] += -dx * float(np.sum(err))
            acc["upper_loss"] += -dx * float(np.sum(err[0][upper]))
            acc["absorbed"] += -dx * float(np.sum(inc[0][absorbed]))
            acc["n_abs"] += int(absorbed.sum())
            acc["n_band"] += int((upper & (phi[0] < 1.0)).sum())
            acc["n_one"] += int((phi[0] == 1.0).sum())
            acc["n_nonzero"] += int((inc[0] != 0).sum())
            band = upper & (phi[0] < 1.0)
            if band.any():
                acc["band_inc_over_half_ulp"] += float(np.mean(np.abs(inc[0][band]))) / 5.551115123125783e-17
        if compensate is not None:
            mask = {"upper": phi > 1 - BAND, "lower": phi <= 1 - BAND, "all": np.ones_like(phi, bool)}[compensate]
            lo = lo + np.where(mask, err, 0.0)
            new, lo = two_sum(new, lo)
        if reference:
            wr = source_kernel(rhi, "logistic")
            sr = speed * wr * (1.0 / (dx * wr.sum(axis=1)))[:, None] / REF.rho
            sh, e = two_sum(rhi, dt * phase_rhs_batch(rhi, sr, gamma, eps, dx))
            rhi, rlo = two_sum(sh, rlo + e)
        phi = new
        if (step + 1) % per_bin == 0:
            volume = dx * (math.fsum(phi[0]) + math.fsum(lo[0]) - phi0)
            row = dict(elapsed=(step + 1) * dt, residual=volume - injected.s,
                       delta_v=dx * (math.fsum(phi[0]) + math.fsum(lo[0])))
            if stats:
                row.update(acc, n_abs=acc["n_abs"] / per_bin, n_band=acc["n_band"] / per_bin,
                           n_one=acc["n_one"] / per_bin, band_inc_over_half_ulp=acc["band_inc_over_half_ulp"] / per_bin)
                acc = None
            bins.append(row)
    cpu = process_time() - start
    if steps is not None:
        return cpu
    out = dict(dt=dt, duration=duration, compensate=compensate, cpu_seconds=cpu, bins=bins,
               final_residual=bins[-1]["residual"])
    if reference:
        deficit = (rhi + rlo - phi - lo)[0]
        upper = phi[0] > 1 - BAND
        dist = (bins[-1]["delta_v"] - s) / eps[0]
        hist_edges = [-np.inf, 0, 5, 10, 20, 30, 40, np.inf]
        out["reference"] = dict(
            total_deficit_m=dx * math.fsum(deficit), upper_fraction=float(deficit[upper].sum() / deficit.sum()),
            deficit_by_distance_eps={f"[{a},{b})": dx * float(deficit[(dist >= a) & (dist < b)].sum())
                                     for a, b in zip(hist_edges[:-1], hist_edges[1:])},
            reference_residual_m=dx * (math.fsum(rhi[0]) + math.fsum(rlo[0]) - phi0) - injected.s)
    return out


def growth(times, values):
    t, v = np.asarray(times), np.abs(np.asarray(values))
    keep = t >= 1.0
    return float(np.polyfit(np.log(t[keep]), np.log(v[keep]), 1)[0])


# ── stages ──────────────────────────────────────────────────────────────────

PILOT = 1000


def stage_pilot():
    pilot_start = process_time()
    t = {}
    rows = make_rows("finest", [("logistic", 1.5)])
    t["A"] = run_rows("finest", rows, steps=PILOT) / PILOT * int(round(5.0 / GRID["finest"][1]))
    t["A2"] = t["A"]
    fine = int(round(5.0 / GRID["fine"][1]))
    per_stats_ref = drift_trace(steps=PILOT, reference=True) / PILOT
    per_stats = drift_trace(steps=PILOT) / PILOT
    per_comp = drift_trace(steps=PILOT, compensate="upper", stats=False) / PILOT
    t["B"] = (per_stats_ref * 4 * fine            # B1: 20 s with stats and reference
              + per_stats * (2 * fine + fine / 2)  # B4: dt/2 and 2dt, 5 s
              + per_comp * 3 * fine)               # B2: upper, lower, all compensation, 5 s
    start = process_time()
    benchmark(nx=400, dt=0.000125, duration=PILOT * 0.000125, start_time=T_A, name="pilot",
              wall_options=MirroredStefanOptions(track_cell_crossings=True, thermal_operator="cutcell"),
              initial_temperature=lambda p, ref, x, tt: mirrored_initial_temperature(p, ref, x, tt))
    coupled_case = (process_time() - start) / PILOT * 40000
    phase_coarse = run_rows("coarse", make_rows("coarse", [("logistic", 1.5)]), steps=PILOT) / PILOT * 40000
    t["C"] = 8 * coupled_case + phase_coarse
    update("pilot", dict(note="Timing only; no scientific output.", pilot_steps=PILOT, projected_cpu_seconds=t,
                         per_step=dict(drift_stats_reference=per_stats_ref, drift_stats=per_stats,
                                       drift_compensated=per_comp, coupled_case_seconds=coupled_case)),
           cpu=process_time() - pilot_start)
    print(json.dumps(t, indent=1))


def stage_floors():
    """Float64 resolution of each diagnostic (no time stepping)."""
    ulp = np.spacing
    out = {}
    for grid, (nx, dt) in GRID.items():
        dx = 0.2 / nx
        total = DELTA_A / dx
        out[grid] = dict(
            phase_mass_front_m=float(dx * ulp(total)),
            front_position_m=float(ulp(0.02)),
            phi_half_front_from_phi_rounding_m=float(ulp(0.5) * 4 * 1.5 * dx),
        )
    out["energy_J_per_m2"] = float(np.spacing(200.0))
    out["temperature_K"] = float(np.spacing(10.0))
    out["ulp_below_one"] = float(1.0 - np.nextafter(1.0, 0.0))
    update("floors", out)
    print(json.dumps(out, indent=1))


def left_rule_offset(t0, dt, steps):
    k = np.arange(steps)
    return float(dt * np.sum(REF.speed(t0 + k * dt)) - (REF.delta(t0 + steps * dt) - REF.delta(t0)))


def e2_model(rows, grid):
    nx, dt = GRID[grid]
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    steps = int(round(5.0 / dt))
    out = []
    for r in rows:
        d0 = REF.delta(r["t0"])
        trunc = float(dx * expit((d0 - s) / (r["eps_factor"] * dx)).sum() - d0)
        model = trunc + left_rule_offset(r["t0"], dt, steps)
        out.append(dict(offset=r["offset"], e2_final=r["e2_final"], model=model,
                        model_error=r["e2_final"] - model))
    return out


def stage_A(eps_factor=1.5, label="A"):
    require(label)
    rows = make_rows("finest", [("logistic", eps_factor)])
    out, cpu = run_rows("finest", rows)
    group = summarise_group(out)
    model = e2_model(out, "finest")
    m7 = load("milestone_7.json")
    prior = {g: m7[f"alignment_{g}"]["groups"][f"logistic_eps{eps_factor:g}"] for g in ("coarse", "fine")}
    prior_model = {}
    for g in ("coarse", "fine"):
        members = [r for r in m7[f"alignment_{g}"]["rows"] if r["kernel"] == "logistic" and r["eps_factor"] == eps_factor]
        prior_model[g] = dict(max_abs_e2=max(r["e2_max_abs"] for r in members))
    update(f"stage_{label}", dict(eps_factor=eps_factor, gamma=rows[0]["gamma"], rows=out, group=group,
                                  e2_model=model, m7_groups=prior, m7_e2=prior_model), cpu=cpu)
    print(label, round(cpu, 1), {k: group[k] for k in ("max_abs_e1_late", "mean_e1_final", "spread_max_late",
                                                       "e2_max_abs", "max_abs_mass_residual_m", "nonsingle_crossings",
                                                       "phase_range")},
          "max model error", max(abs(m["model_error"]) for m in model), flush=True)


def stage_B():
    stage_a_gate()
    require("B")
    start = process_time()
    runs = {}
    runs["B1_20s_stats_reference"] = drift_trace(duration=20.0, reference=True)
    for label, kw in (("B2_compensate_upper", dict(compensate="upper", stats=False)),
                      ("B2_compensate_lower", dict(compensate="lower", stats=False)),
                      ("B2_compensate_all", dict(compensate="all", stats=False)),
                      ("B4_dt_half", dict(dt_factor=0.5)), ("B4_dt_double", dict(dt_factor=2.0))):
        runs[label] = drift_trace(**kw)
        print(label, f"{runs[label]['final_residual']:.3e}", round(runs[label]["cpu_seconds"], 1), flush=True)
    b1 = runs["B1_20s_stats_reference"]
    bins = b1["bins"]
    times = [b["elapsed"] for b in bins]
    loss = np.array([b["loss"] for b in bins])
    absorbed = np.array([b["absorbed"] for b in bins])
    n_abs = np.array([b["n_abs"] for b in bins])
    disp = np.array([b["delta_v"] for b in bins]) - DELTA_A
    rate = loss / np.diff([0.0] + times)
    corr = lambda a, b: float(np.corrcoef(a, b)[0, 1] ** 2)
    at5 = next(b for b in bins if abs(b["elapsed"] - 5.0) < 1e-9)
    analysis = dict(
        residual_5s=at5["residual"], residual_20s=bins[-1]["residual"],
        growth_exponent_residual=growth(times, [b["residual"] for b in bins]),
        growth_exponent_n_abs=growth(times, n_abs),
        absorbed_fraction_of_loss_20s=float(absorbed.sum() / loss.sum()),
        upper_fraction_of_loss_20s=float(sum(b["upper_loss"] for b in bins) / loss.sum()),
        r2_rate_vs_n_abs=corr(rate, n_abs), r2_rate_vs_displacement=corr(rate, disp),
        r2_n_abs_vs_displacement=corr(n_abs, disp),
        compensation_reduction={k: abs(at5["residual"]) / max(abs(runs[k]["final_residual"]), 1e-300)
                                for k in ("B2_compensate_upper", "B2_compensate_lower", "B2_compensate_all")},
        per_step_loss={lab: abs(r["final_residual"]) / round(5.0 / r["dt"])
                       for lab, r in (("dt", dict(final_residual=at5["residual"], dt=b1["dt"])),
                                      ("dt_half", runs["B4_dt_half"]), ("dt_double", runs["B4_dt_double"]))},
        # Standard model: each update of a cell with phi <= 1 + ulp rounds by at most ulp(1)/2.
        rigorous_bound_m=float(0.2 / 800 * 0.5 * np.spacing(1.0) * sum(b["n_nonzero"] for b in bins)),
        r2_rate_vs_front_cell_phase=corr(rate, np.mod(np.array([b["delta_v"] for b in bins]) / (0.2 / 800), 1.0)),
        band_inc_over_half_ulp_first_last=[bins[0]["band_inc_over_half_ulp"], bins[-1]["band_inc_over_half_ulp"]],
        n_abs_first_last=[float(n_abs[0]), float(n_abs[-1])],
    )
    for r in runs.values():
        r.pop("bins_full", None)
    update("stage_B", dict(runs=runs, analysis=analysis), cpu=process_time() - start)
    print(json.dumps(analysis, indent=1, default=float))


def stage_C():
    stage_a_gate()
    require("C")
    start = process_time()
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5, thermal_operator="cutcell",
                                    cut_source_kernel="logistic")
    runs, cases = [], []
    for f in OFFSETS:
        t0 = start_time_for(DELTA_A + f * 0.0005)
        run = benchmark(nx=400, dt=0.000125, duration=5.0, start_time=t0, name=f"coarse_offset{f:g}",
                        wall_options=options,
                        initial_temperature=lambda p, ref, x, t: mirrored_initial_temperature(p, ref, x, t))
        run["summary"] = summarize(run)
        recs = run["records"]
        last = recs[-1]
        acc = run["summary"]["terminal_accuracy"]
        cases.append(dict(
            offset=f, t0=t0, gamma=run["properties"]["gamma"], cpu_seconds=run["cpu_seconds"],
            checks=run["summary"]["checks_through_terminal_state"],
            e1_m=last["front"][1] - last["front_exact"], e2_m=last["vapour_volume"][1] - last["front_exact"],
            e1_series=[r["front"][1] - r["front_exact"] for r in recs[1:]][::5],
            elapsed_series=[r["elapsed"] for r in recs[1:]][::5],
            latent=acc["latent"][1], sensible=acc["sensible"][1], wall=acc["wall"][1],
            max_physical_energy_residual=run["summary"]["max_physical_energy_residual"],
            max_update_energy_residual=run["summary"]["max_update_energy_residual"],
            max_front_symmetry_m=run["summary"]["max_front_symmetry_m"],
            max_phase_symmetry=max(r["phase_symmetry"] for r in recs),
            max_temperature_symmetry=max(r["temperature_symmetry"] for r in recs),
            min_vapour_superheat=last["vapour_temperature_min_seen"] - REF.T_sat,
            outward=run["summary"]["outward_crossings"], inward=run["summary"]["inward_crossings"],
            two_crossings=all(r["crossings"] == 2 for r in recs),
            safeguards=dict(clipping=max(r["phase_clipping"] for r in recs[1:]),
                            rescaling=max(r["velocity_rescaling"] for r in recs[1:]),
                            remap=max(abs(v) for r in recs[1:] for v in r["saturation_remap_heat"]))))
        runs.append(run)
        print("C", f, round(run["cpu_seconds"], 1), all(cases[-1]["checks"].values()),
              f"e1 {1e6 * cases[-1]['e1_m']:+.3f} um", flush=True)
    update("stage_C_raw", dict(note="Checkpoint before scoring.", runs=runs))
    # Matched phase-only reference: same offsets, same per-case gamma.
    rows = make_rows("coarse", [("logistic", 1.5)])
    for row, case in zip(rows, cases):
        row["gamma"] = case["gamma"]
    phase, _ = run_rows("coarse", rows)
    for case, ref in zip(cases, phase):
        case["phase_only_e1_m"] = ref["e1_final"]
        case["feedback_difference_m"] = case["e1_m"] - ref["e1_final"]
    e1 = np.array([c["e1_m"] for c in cases])
    p1 = np.array([c["phase_only_e1_m"] for c in cases])
    summary = dict(coupled_mean_e1=float(e1.mean()), coupled_spread_5s=float(e1.max() - e1.min()),
                   phase_mean_e1=float(p1.mean()), phase_spread_5s=float(p1.max() - p1.min()),
                   max_abs_feedback_difference=float(np.max(np.abs(e1 - p1))),
                   max_abs_latent=max(abs(c["latent"]) for c in cases),
                   max_abs_sensible=max(abs(c["sensible"]) for c in cases),
                   max_abs_wall=max(abs(c["wall"]) for c in cases),
                   max_energy_residual=max(max(c["max_physical_energy_residual"], c["max_update_energy_residual"])
                                           for c in cases))
    update("stage_C", dict(cases=cases, summary=summary), cpu=process_time() - start)
    print(json.dumps(summary, indent=1, default=float))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "floors", "A", "B", "C", "A2"))
    stage = parser.parse_args().stage
    if stage == "A2":
        stage_a_gate(need_improve=False)
        stage_A(eps_factor=3.0, label="A2")
    else:
        {"pilot": stage_pilot, "floors": stage_floors, "A": stage_A, "B": stage_B, "C": stage_C}[stage]()


if __name__ == "__main__":
    main()
