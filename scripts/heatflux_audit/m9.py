"""M9: mass-deficit transport and fine-grid coupled alignment.

Run from the repository root (see docs/audit/MILESTONE_9_PROTOCOL.md):

    .venv/bin/python -m scripts.heatflux_audit.m9 pilot   # timing only
    .venv/bin/python -m scripts.heatflux_audit.m9 A       # deficit accounting + shared-source intervention
    .venv/bin/python -m scripts.heatflux_audit.m9 B       # 0.25 mm coupled eight-offset alignment

Writes results/milestone_9.json only. Production code is not modified.
"""
import argparse
import json
import os
import signal
from time import process_time

import numpy as np
from scipy.special import expit

from ._common import RESULTS, provenance, save
from .m2 import benchmark
from .m3 import summarize
from .m5 import REF, T_A, phase_rhs_batch, start_time_for
from .m7 import DELTA_A, GRID, OFFSETS, gamma_rule, make_rows, run_rows, two_sum
from src.cutcell_stefan import mirrored_initial_temperature, source_kernel
from src.mirrored_stefan import MirroredStefanOptions

OUT = "milestone_9.json"
TOTAL_GATE_S = 410.0                     # 420 s authorised, 10 s margin
STAGE_CAP_S = {"A": 45.0, "B": 320.0}
BAND = 1e-6
SNAPSHOTS = (0.5, 1.0, 2.0, 5.0)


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


# ── Stage A: deficit accounting ─────────────────────────────────────────────

def parts(phi, speed, gamma, eps, dx, weights_from=None):
    """Flux-divergence and source parts of the phase RHS (their sum is phase_rhs_batch bit for bit)."""
    w = source_kernel(phi if weights_from is None else weights_from, "logistic")
    src = speed * w * (1.0 / (dx * w.sum(axis=1)))[:, None] / REF.rho
    flux = phase_rhs_batch(phi, np.zeros_like(phi), gamma, eps, dx)
    return flux, src


def deficit_run(duration=5.0, steps=None):
    nx, dt = GRID["fine"]
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    eps = np.array([1.5 * dx])
    gamma = np.array([gamma_rule(nx, dt)])
    phi = expit((DELTA_A - s) / eps[0])[None, :]
    rhi, rlo = phi.copy(), np.zeros_like(phi)          # full-precision reference
    xhi, xlo = phi.copy(), np.zeros_like(phi)          # intervention: shares the float state's source
    c_round, c_flux, c_src, c_other, c_xflux, c_xother = (np.zeros(nx) for _ in range(6))
    created_upper = 0.0
    n_steps = steps if steps is not None else int(round(duration / dt))
    snap_steps = {int(round(t / dt)): t for t in SNAPSHOTS}
    snaps = []
    start = process_time()
    for step in range(n_steps):
        speed = REF.rho * REF.speed(T_A + step * dt)
        f64, s64 = parts(phi, speed, gamma, eps, dx)
        inc64 = dt * (f64 + s64)
        fr, sr = parts(rhi, speed, gamma, eps, dx)
        incr = dt * (fr + sr)
        fx, sx = parts(xhi, speed, gamma, eps, dx, weights_from=phi)
        incx = dt * (fx + sx)
        new, err = two_sum(phi, inc64)
        c_round += err[0]
        created_upper += np.sum(err[0, phi[0] > 1 - BAND])
        dxf = dt * (fx - f64)[0]
        c_xflux += dxf
        c_xother += (incx - inc64)[0] - dxf
        df, ds = dt * (fr - f64)[0], dt * (sr - s64)[0]
        c_flux += df
        c_src += ds
        c_other += (incr - inc64)[0] - df - ds
        h, e = two_sum(rhi, incr)
        rhi, rlo = two_sum(h, rlo + e)
        h, e = two_sum(xhi, incx)
        xhi, xlo = two_sum(h, xlo + e)
        phi = new
        if (step + 1) in snap_steps:
            D = ((rhi - phi) + rlo)[0]
            D2 = ((xhi - phi) + xlo)[0]
            delta_v = dx * phi[0].sum()
            band = phi[0] > 1 - BAND
            near = np.abs(delta_v - s) <= 5 * eps[0]
            other = ~band & ~near
            total = dx * D.sum()

            def regions(v):
                return {name: float(dx * v[m].sum()) for name, m in (("band", band), ("interface_5eps", near & ~band),
                                                                     ("other", other))}
            full_closure = D - (c_round + c_flux + c_src + c_other)
            shared_closure = D2 - (c_round + c_xflux + c_xother)
            rounding = dx * c_round.sum()
            allowance = 3.6e-17 + 0.02 * abs(total)
            checks = dict(
                full_closure=np.max(np.abs(full_closure)) <= 1e-14
                and dx * np.sum(np.abs(full_closure)) <= allowance,
                shared_closure=np.max(np.abs(shared_closure)) <= 1e-14
                and dx * np.sum(np.abs(shared_closure)) <= 3.6e-17 + 0.02 * abs(dx * D2.sum()),
                conservative=max(abs(dx * v.sum()) for v in (c_flux, c_src, c_xflux)) <= allowance,
            )
            profiles = dict(deficit=D, rounding=c_round, flux=c_flux, source=c_src,
                            arithmetic=c_other, shared_deficit=D2, shared_flux=c_xflux,
                            shared_arithmetic=c_xother)
            snaps.append(dict(
                elapsed=snap_steps[step + 1], total_deficit_m=total,
                D=regions(D), round=regions(c_round), flux=regions(c_flux), src=regions(c_src),
                shared_D=regions(D2), shared_flux=regions(c_xflux), checks=checks,
                weighted_l1_m={k: float(dx * np.abs(v).sum()) for k, v in profiles.items()},
                closure_l1_m=[float(dx * np.abs(v).sum()) for v in (full_closure, shared_closure)],
                shared_closure_max_cell=float(np.max(np.abs(shared_closure))),
                cell_profiles={k: v.tolist() for k, v in profiles.items()},
                phase_mass_front_m=float(delta_v),
                creation_upper_fraction=float(dx * created_upper / rounding),
                sum_round=float(dx * c_round.sum()), sum_flux=float(dx * c_flux.sum()),
                sum_src=float(dx * c_src.sum()), sum_other=float(dx * c_other.sum()),
                closure_max_cell=float(np.max(np.abs(full_closure))),
                band_fraction_D=float(D[band].sum() / D.sum()),
                band_fraction_round=float(c_round[band].sum() / c_round.sum()),
                band_fraction_D_shared_source=float(D2[band].sum() / D2.sum()),
                total_deficit_shared_source_m=float(dx * D2.sum()),
                profile_D_by_distance_eps={f"[{a},{b})": float(dx * D[((delta_v - s) / eps[0] >= a)
                                                                    & ((delta_v - s) / eps[0] < b)].sum())
                                           for a, b in ((-40, -5), (-5, 0), (0, 5), (5, 10), (10, 20), (20, 30),
                                                        (30, 40), (40, 80))}))
    cpu = process_time() - start
    return cpu if steps is not None else (snaps, cpu)


# ── Stage B: fine coupled alignment ─────────────────────────────────────────

def stage_B():
    require("B")
    start = process_time()
    options = MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5, thermal_operator="cutcell",
                                    cut_source_kernel="logistic")
    nx, dt = GRID["fine"]
    dx = 0.2 / nx
    runs, cases = [], []
    for f in OFFSETS:
        t0 = start_time_for(DELTA_A + f * dx)
        run = benchmark(nx=nx, dt=dt, duration=5.0, start_time=t0, name=f"fine_offset{f:g}", wall_options=options,
                        initial_temperature=lambda p, ref, x, t: mirrored_initial_temperature(p, ref, x, t))
        run["summary"] = summarize(run)
        recs, last, acc = run["records"], run["records"][-1], run["summary"]["terminal_accuracy"]
        safeguards = dict(clipping=max(r["phase_clipping"] for r in recs[1:]),
                          rescaling=max(r["velocity_rescaling"] for r in recs[1:]),
                          remap=max(abs(v) for r in recs[1:] for v in r["saturation_remap_heat"]))
        checks = dict(run["summary"]["checks_through_terminal_state"],
                      duration=run["summary"]["completed_requested_duration"],
                      heat_partition=all(abs(v) <= tol for key, tol in
                                         (("latent", 0.0005), ("sensible", 0.005), ("wall", 0.0001))
                                         for v in acc[key]),
                      vapour_superheat=last["vapour_temperature_min_seen"] - REF.T_sat > 1e-12,
                      safeguards=not any(safeguards.values()))
        cases.append(dict(
            offset=f, t0=t0, gamma=run["properties"]["gamma"], cpu_seconds=run["cpu_seconds"],
            checks=checks,
            signed_heat_errors_both_halves={k: acc[k] for k in ("latent", "sensible", "wall")},
            e1_m=last["front"][1] - last["front_exact"], e2_m=last["vapour_volume"][1] - last["front_exact"],
            latent=acc["latent"][1], sensible=acc["sensible"][1], wall=acc["wall"][1],
            max_physical_energy_residual=run["summary"]["max_physical_energy_residual"],
            max_update_energy_residual=run["summary"]["max_update_energy_residual"],
            max_mass_residual=run["summary"]["max_mass_residual"],
            max_front_symmetry_m=run["summary"]["max_front_symmetry_m"],
            max_phase_symmetry=max(r["phase_symmetry"] for r in recs),
            max_temperature_symmetry=max(r["temperature_symmetry"] for r in recs),
            min_vapour_superheat=last["vapour_temperature_min_seen"] - REF.T_sat,
            temperature_range=[last["temperature_min_seen"], last["temperature_max_seen"]],
            outward=run["summary"]["outward_crossings"], inward=run["summary"]["inward_crossings"],
            two_crossings=all(r["crossings"] == 2 for r in recs),
            safeguards=safeguards))
        runs.append(run)
        print("B", f, round(run["cpu_seconds"], 1), all(cases[-1]["checks"].values()),
              f"e1 {1e6 * cases[-1]['e1_m']:+.3f} um", flush=True)
        update("stage_B_raw", dict(runs=runs, cases=cases))
        if not all(checks.values()):
            update("stopped_B", dict(reason="case failed registered checks", offset=f, checks=checks))
            return
    rows = make_rows("fine", [("logistic", 1.5)])
    for row, case in zip(rows, cases):
        row["gamma"] = case["gamma"]
    phase, _ = run_rows("fine", rows)
    for case, ref in zip(cases, phase):
        case["phase_only_e1_m"] = ref["e1_final"]
        case["feedback_difference_m"] = case["e1_m"] - ref["e1_final"]
    m6 = {r["name"]: r for r in load("milestone_6.json")["coupled_raw_K2"]["runs"]}
    keys = ("front", "vapour_volume", "sensible_change", "wall_heat", "mass_change", "physical_energy_residual")
    reproduction = {k: bool(np.array_equal(np.asarray(runs[0]["records"][-1][k], float),
                                           np.asarray(m6["fine_A"]["records"][-1][k], float))) for k in keys}
    e1 = np.array([c["e1_m"] for c in cases])
    p1 = np.array([c["phase_only_e1_m"] for c in cases])
    e2 = np.array([c["e2_m"] for c in cases])
    summary = dict(coupled_mean_e2=float(e2.mean()), coupled_spread_e2=float(np.ptp(e2)),
                   coupled_max_abs_e2=float(np.abs(e2).max()),
                   coupled_mean_e1=float(e1.mean()), coupled_spread_5s=float(e1.max() - e1.min()),
                   coupled_max_abs_e1=float(np.abs(e1).max()),
                   phase_mean_e1=float(p1.mean()), phase_spread_5s=float(p1.max() - p1.min()),
                   max_abs_feedback_difference=float(np.max(np.abs(e1 - p1))),
                   spread_ratio=float((e1.max() - e1.min()) / (p1.max() - p1.min())),
                   max_abs_latent=max(abs(c["latent"]) for c in cases),
                   max_abs_sensible=max(abs(c["sensible"]) for c in cases),
                   max_abs_wall=max(abs(c["wall"]) for c in cases),
                   max_energy_residual=max(max(c["max_physical_energy_residual"], c["max_update_energy_residual"])
                                           for c in cases),
                   offset0_reproduces_m6_fine_A_bitwise=reproduction,
                   offset_half_vs_m6_fine_B_e1_difference_m=float(
                       e1[4] - (m6["fine_B"]["records"][-1]["front"][1] - m6["fine_B"]["records"][-1]["front_exact"])))
    summary["alignment_tracking"] = (
        0.75 <= summary["spread_ratio"] <= 1.25
        and summary["max_abs_feedback_difference"] <= max(5e-7, 0.25 * np.ptp(p1))
    )
    update("stage_B", dict(cases=cases, summary=summary), cpu=process_time() - start)
    print(json.dumps(summary, indent=1, default=float))


# ── stages ──────────────────────────────────────────────────────────────────

def stage_pilot():
    start = process_time()
    t = {"A": deficit_run(steps=1000) / 1000 * int(round(5.0 / GRID["fine"][1]))}
    nx, dt = GRID["fine"]
    s0 = process_time()
    benchmark(nx=nx, dt=dt, duration=1000 * dt, start_time=T_A, name="pilot",
              wall_options=MirroredStefanOptions(track_cell_crossings=True, thermal_operator="cutcell"),
              initial_temperature=lambda p, ref, x, tt: mirrored_initial_temperature(p, ref, x, tt))
    case = (process_time() - s0) / 1000 * int(round(5.0 / dt))
    phase = run_rows("fine", make_rows("fine", [("logistic", 1.5)]), steps=1000) / 1000 * int(round(5.0 / dt))
    t["B"] = 8 * case + phase
    update("pilot", dict(note="Timing only.", projected_cpu_seconds=t, coupled_case_seconds=case,
                         phase_only_seconds=phase), cpu=process_time() - start)
    print(t)


def stage_A():
    require("A")
    snaps, cpu = deficit_run()
    last = snaps[-1]
    rounding = last["band_fraction_round"]
    bounded = all(all(sn["checks"].values()) for sn in snaps)
    update("stage_A", dict(snapshots=snaps, bounded=bounded,
                          redistribution=bounded and last["creation_upper_fraction"] > 0.8
                          and rounding - last["band_fraction_D"] >= 0.2,
                          flux_sufficient=bounded and rounding - last["band_fraction_D_shared_source"] >= 0.2,
                          source_material=abs(last["band_fraction_D"] - last["band_fraction_D_shared_source"]) >= 0.1),
           cpu=cpu)
    for sn in snaps:
        print(sn["elapsed"], f"total {sn['total_deficit_m']:.3e}", f"band {sn['band_fraction_D']:.3f}",
              f"shared {sn['band_fraction_D_shared_source']:.3f}", f"sumflux {sn['sum_flux']:.1e}",
              f"sumsrc {sn['sum_src']:.1e}", f"closure {sn['closure_max_cell']:.1e}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "A", "B"))
    stage = parser.parse_args().stage
    previous = spent()
    cap = min(STAGE_CAP_S.get(stage, 10.0), TOTAL_GATE_S - previous)
    if cap <= 0:
        raise SystemExit("M9 CPU budget exhausted")

    def timeout(*_):
        raise TimeoutError("M9 CPU limit reached")

    signal.signal(signal.SIGPROF, timeout)
    start = process_time()
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        {"pilot": stage_pilot, "A": stage_A, "B": stage_B}[stage]()
    except TimeoutError:
        signal.setitimer(signal.ITIMER_PROF, 0)
        update(f"stopped_{stage}", dict(reason="CPU cap reached"), cpu=process_time() - start)
        raise SystemExit("M9 CPU limit reached")
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        section = f"stage_{stage}"
        if spent() == previous and section not in load():
            payload = load()
            stop = payload.get(f"stopped_{stage}", {})
            update(f"stopped_{stage}", stop, cpu=process_time() - start)


if __name__ == "__main__":
    main()
