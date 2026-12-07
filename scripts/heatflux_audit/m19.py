"""M19: the opt-in planar cut-cell route of run_2d(mode='heat_flux') on the analytical Stefan benchmark.

    .venv/bin/python -m scripts.heatflux_audit.m19 --cpu-cap <c>

Gates per MILESTONE_19_PROTOCOL.md, Amendment A. Warnings are recorded, never suppressed.
"""
import argparse
import json
import math
import os
import signal
import warnings
from pathlib import Path
from time import process_time

import numpy as np
from scipy import stats
from scipy.special import expit

from ._common import RESULTS, provenance, stefan_params
from src.cutcell_stefan import similarity_cell_averages
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d
from src.stefan1d import StefanReference

OUT = Path(RESULTS) / "milestone_19.json"
T0 = 24.7
GRIDS = (100, 141, 200, 283, 400)
U = 2.0 ** -53
FLOORS = dict(front=1e-9, wall_heat=1e-9, latent=1e-9, sensible=1e-9)
ORDER_WINDOW = (1.7, 2.5)


def dt_for(nx, lx=0.2):
    return 5e-4 * ((lx / nx) / 1e-3) ** 2


def params(nx, t_end):
    return stefan_params(nx, lx=0.2, ny=4, dt=dt_for(nx), t_end=t_end, save_every=10 ** 9)


def initial_state(p, ref, raw=False):
    nx, dx = p.Nx, p.dx
    d0 = float(ref.delta(T0))
    if raw:     # the Phase 0 arrays verbatim (point samples at nodes x = i dx)
        x = np.arange(nx) * dx
        phi = 0.5 * (1 - np.tanh((x - d0) / (2 * p.eps)))
        T = np.asarray(ref.temperature(x, T0), float)
    else:       # exact cell averages, phase mass matched to delta(t0)
        faces = dx * np.arange(nx + 1)

        def averages(c):
            return np.diff(-p.eps * np.logaddexp(0, (c - faces) / p.eps)) / dx
        lo, hi = d0 - 5 * dx, d0 + 5 * dx
        for _ in range(200):
            c = (lo + hi) / 2
            lo, hi = (c, hi) if dx * averages(c).sum() < d0 else (lo, c)
        phi = averages((lo + hi) / 2)
        T = p.T_sat + similarity_cell_averages(ref, dx, nx, T0)
    return np.repeat(phi[None, :], p.Ny, axis=0), np.repeat(T[None, :], p.Ny, axis=0)


def run_case(nx, t_end, record, raw=False, phase_normal="legacy", callback=None, save_every=None):
    p = params(nx, t_end)
    if save_every is not None:
        p.save_every = save_every
    ref = StefanReference(p)
    phi0, T0f = initial_state(p, ref, raw)
    res = run_2d(p, phi0, T0=T0f, callback=callback,
                 planar_cutcell=PlanarCutCellOptions(record_times=tuple(record), phase_normal=phase_normal))
    return p, ref, res


def metrics(p, ref, res):
    d = res["planar_cutcell"]
    n = d["steps"]
    recs = d["records"]
    tau = n * p.dt
    t_abs = T0 + tau
    front_err = max(abs(r["front"] - float(ref.delta(T0 + r["time"]))) for r in recs)
    wall_exact = float(ref.cumulative_wall_heat(T0, t_abs))
    lat_exact = float(ref.latent_energy(T0, t_abs))
    sens_exact = float(ref.stored_energy(t_abs) - ref.stored_energy(T0))
    last = recs[-1]
    assert abs(last["time"] - tau) < 1e-12
    q_exact = ref.rho * ref.h * ref.speed(T0 + np.arange(n) * p.dt)
    rel = np.abs(d["trace_interface_flux"] - q_exact) / q_exact
    tol_T = 4 * n * U * (p.T_wall - p.T_sat)
    X = d["energy_scale"]
    exact = dict(
        energy=bool(d["max_energy_residual"] <= 4 * n * U * X),
        impulse=bool(d["max_impulse"] <= 4 * n * U * X),
        mass=bool(d["max_mass_closure"] <= 4 * n * p.Nx * U * float(ref.delta(T0))),
        temperature_bound=bool(d["temperature_min_superheat"] >= -tol_T
                               and d["temperature_max_superheat"] <= (p.T_wall - p.T_sat) + tol_T),
        single_crossing=bool(all(all(c == 1 for c in r["crossings"]) for r in recs)),
        rows_identical=bool(d["rows_identical"] and all(r["rows_identical"] for r in recs)),
        no_reversal=bool(not d["reversals"]))
    by_time = {round(r["requested"], 6): r for r in recs}
    report = {}
    for t in (28.0, 40.0, 60.0):
        r = by_time.get(round(t - T0, 6))
        if r is not None:
            dl = float(ref.delta(T0 + r["time"]))
            report[str(t)] = dict(time_actual=T0 + r["time"], front_error_rel=(r["front"] - dl) / dl,
                                  half_height_error_rel=None if r["half_height"] is None else (r["half_height"] - dl) / dl,
                                  tmin_superheat=r["tmin"])
    return dict(nx=p.Nx, dx=p.dx, dt=p.dt, steps=n, gamma=d["gamma"], end_time=t_abs, exact_checks=exact,
                front=front_err, wall_heat=abs(last["wall_heat"] - wall_exact) / wall_exact,
                latent=abs(last["latent"] - lat_exact) / lat_exact, sensible=abs(last["sensible"] - sens_exact) / sens_exact,
                pointwise_flux=float(rel.max()), rms_flux=float(np.sqrt(np.mean(rel ** 2))),
                temperature_min_superheat=d["temperature_min_superheat"], temperature_tolerance=tol_T,
                temperature_max_superheat=d["temperature_max_superheat"],
                max_energy_residual=d["max_energy_residual"], max_impulse=d["max_impulse"],
                max_mass_closure=d["max_mass_closure"], reversals=d["reversals"], regroupings=d["regroupings"],
                n_regroupings=len(d["regroupings"]), report=report,
                record_values={round(r["requested"], 6): dict(front=r["front"], wall_heat=r["wall_heat"],
                                                              latent=r["latent"], sensible=r["sensible"])
                               for r in recs})


def fit(h, e):
    res = stats.linregress(np.log(h), np.log(e))
    tq = stats.t.ppf(0.975, len(h) - 2)
    return dict(order=float(res.slope), ci95=[float(res.slope - tq * res.stderr), float(res.slope + tq * res.stderr)],
                r2=float(res.rvalue ** 2))


def score(rows):
    rows = sorted(rows, key=lambda r: -r["dx"])
    h = np.array([r["dx"] for r in rows])
    out = {}
    for k, f in FLOORS.items():
        e = np.array([r[k] for r in rows])
        bound = 2 * e[-1] * (h / h[-1]) ** 2 + f
        all_floor = bool(np.all(e <= f))
        ft = None if all_floor else fit(h, e)
        out[k] = dict(errors=e.tolist(), bounds=bound.tolist(), consistent=bool(np.all(e <= bound)), fit=ft,
                      order_ok=bool(all_floor or ORDER_WINDOW[0] <= ft["order"] <= ORDER_WINDOW[1]),
                      floor=f, passes_by_floor=all_floor)
    for k in ("pointwise_flux", "rms_flux"):
        ft = fit(h, [r[k] for r in rows])
        out[k] = dict(errors=[r[k] for r in rows], fit=ft, diagnostic=True, lower_bound_below_0_7=bool(ft["ci95"][0] < 0.7))
    return out


def main(cap):
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("CPU ceiling reached")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance(), protocol="MILESTONE_19_PROTOCOL.md Amendment A", grids=GRIDS)

    def save():
        tmp = OUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
        os.replace(tmp, OUT)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            # Pilot: 400 steps at N = 400.
            tick = process_time()
            p = params(400, 400 * dt_for(400))
            ref = StefanReference(p)
            phi0, T0f = initial_state(p, ref)
            run_2d(p, phi0, T0=T0f, planar_cutcell=PlanarCutCellOptions())
            rate = (process_time() - tick) / 400
            steps = {nx: math.ceil(15.3 / dt_for(nx)) for nx in GRIDS}
            steps_a = math.ceil(35.3 / dt_for(200))
            per_cell_row = rate / 400                  # cost per step scales weakly with Nx; use the N=400 rate
            proj = 1.5 * rate * (sum(steps.values()) + steps_a) + 3.0
            spent = process_time() - start
            data["pilot"] = dict(cpu_per_step_N400=rate, projection=proj, spent=spent, cap=cap)
            save()
            if proj + spent > cap:
                raise TimeoutError("Pilot projection exceeds the M19 cap; stopping before gate runs")
            rec_ref = sorted(set(np.round(np.arange(0.5, 15.3 + 1e-9, 0.5), 6).tolist() + [round(28 - T0, 6), round(40 - T0, 6)]))
            rows = []
            for nx in GRIDS:
                p, ref, res = run_case(nx, 15.3, rec_ref)
                rows.append(metrics(p, ref, res))
                data["refinement"] = rows
                save()
                print("refinement", nx, rows[-1]["exact_checks"], flush=True)
            rec_a = sorted(set(rec_ref + np.round(np.arange(15.5, 35.3 + 1e-9, 0.5), 6).tolist() + [round(60 - T0, 6)]))
            p, ref, res = run_case(200, 35.3, rec_a)
            case_a = metrics(p, ref, res)
            data["case_A"] = case_a
            save()
            try:
                p, ref, res = run_case(200, 15.3, rec_ref, raw=True)
                data["case_A_raw"] = dict(status="ran", **{k: v for k, v in metrics(p, ref, res).items()
                                                           if k not in ("regroupings", "record_values")})
            except ValueError as exc:
                data["case_A_raw"] = dict(status="refused by the route", reason=str(exc))
            save()
        data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message)[:120]}" for w in caught}))
        sc = score(rows)
        data["scores"] = sc
        r200 = next(r for r in rows if r["nx"] == 200)
        ident = all(case_a["record_values"][k] == r200["record_values"][k] for k in r200["record_values"])
        bound_a = 2 * r200["front"] + FLOORS["front"]
        errs_a = {t: abs(v["front_error_rel"]) * float(StefanReference(params(200, 1.0)).delta(float(t)))
                  for t, v in case_a["report"].items()}
        data["case_A_gate"] = dict(bitwise_identical_to_refinement_at_40s=bool(ident), front_errors_abs=errs_a,
                                   bound=bound_a, late_ok=bool(all(e <= bound_a for e in errs_a.values())),
                                   exact_ok=bool(all(case_a["exact_checks"].values())))
        exact_all = all(all(r["exact_checks"].values()) for r in rows)
        acc_all = all(v["consistent"] and v["order_ok"] for k, v in sc.items() if k in FLOORS)
        g = data["case_A_gate"]
        data["decision"] = "GO" if (exact_all and acc_all and g["bitwise_identical_to_refinement_at_40s"]
                                    and g["late_ok"] and g["exact_ok"]) else "NO-GO"
    except TimeoutError as exc:
        data["stopped"] = str(exc)
        data["decision"] = "STOPPED (budget)"
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["cpu_seconds"] = process_time() - start
        for r in data.get("refinement", []):
            r.pop("record_values", None)
        if "case_A" in data:
            data["case_A"].pop("record_values", None)
        save()
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpu-cap", type=float, required=True)
    d = main(ap.parse_args().cpu_cap)
    print(json.dumps({k: d.get(k) for k in ("pilot", "decision", "case_A_gate", "cpu_seconds", "warnings")}, indent=1, default=str))
