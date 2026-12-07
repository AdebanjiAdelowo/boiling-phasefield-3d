"""M7: default-kernel verification, alignment sensitivity and phase-mass drift.

Run from the repository root (see docs/audit/MILESTONE_7_PROTOCOL.md):

    .venv/bin/python -m scripts.heatflux_audit.m7 pilot       # timing pilot and cost projection
    .venv/bin/python -m scripts.heatflux_audit.m7 history     # 5 s bitwise reproduction checks
    .venv/bin/python -m scripts.heatflux_audit.m7 alignment coarse fine [finest]
    .venv/bin/python -m scripts.heatflux_audit.m7 drift
    .venv/bin/python -m scripts.heatflux_audit.m7 drift_long

Every stage checks the CPU ledger in results/milestone_7.json and refuses to
start if the projected cumulative cost would exceed the protocol gate.
"""
import argparse
import json
import math
import os
from time import process_time

import numpy as np
from scipy.special import expit, logit

from ._common import RESULTS, provenance, save, stefan_params
from .m2 import benchmark
from .m5 import GAMMA, REF, T_A, estimators, phase_rhs_batch, start_time_for
from src.cutcell_stefan import mirrored_initial_temperature, source_kernel
from src.energy import mdot_from_probes_2d
from src.mirrored_stefan import MirroredStefanOptions

OUT = "milestone_7.json"
GATE_S = 290.0
DELTA_A = float(REF.delta(T_A))
ALPHA = REF.alpha
GRID = {"coarse": (400, 0.000125), "fine": (800, 0.00003125), "finest": (1600, 0.0000078125)}
OFFSETS = [k / 8 for k in range(8)]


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


def require(stage, projected):
    total = spent() + projected
    if total > GATE_S:
        update(f"stopped_{stage}", dict(projected_cpu_seconds=projected, spent_cpu_seconds=spent(),
                                        gate=GATE_S, note="Stage not run: projected cumulative cost exceeds gate."))
        raise SystemExit(f"{stage}: projected cumulative {total:.0f} CPU s exceeds the {GATE_S:.0f} s gate")


def projection(key):
    pilot = load().get("pilot")
    if not pilot:
        raise SystemExit("Run the timing pilot first.")
    return pilot["projected_cpu_seconds"][key]


# ── mobility rule (M3/M4) ───────────────────────────────────────────────────

def gamma_rule(nx, dt, t0=T_A):
    """gamma = U_* from the M1 probe offsets on the cell-centre exact fields (m2.benchmark)."""
    p = stefan_params(2 * nx, lx=0.4, ny=2, dt=dt, eps=1.5 * 0.2 / nx, sigma=0.0)
    x = (np.arange(p.Nx) - nx + 0.5) * p.dx
    phi0 = np.broadcast_to(expit((REF.delta(t0) - abs(x)) / p.eps), (p.Ny, p.Nx))
    T0 = np.broadcast_to(REF.temperature(abs(x), t0), (p.Ny, p.Nx))
    return float(abs(np.sum(mdot_from_probes_2d(T0, phi0, p)[0, nx:]) * p.dx) / p.rho_v)


# ── batched phase-only runner ───────────────────────────────────────────────

def make_rows(grid, kernels_eps):
    nx, dt = GRID[grid]
    dx = 0.2 / nx
    gamma = GAMMA.get((grid, "A")) or gamma_rule(nx, dt)
    rows = []
    for kernel, eps_factor in kernels_eps:
        for f in OFFSETS:
            rows.append(dict(grid=grid, kernel=kernel, eps_factor=eps_factor, offset=f, gamma=gamma,
                             t0=start_time_for(DELTA_A + f * dx)))
    return rows


def run_rows(grid, rows, duration=5.0, steps=None):
    nx, dt = GRID[grid]
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    gamma = np.array([r["gamma"] for r in rows])
    eps = np.array([r["eps_factor"] * dx for r in rows])
    t0 = np.array([r["t0"] for r in rows])
    L = np.array([r["kernel"] == "logistic" for r in rows])
    C = ~L
    delta0 = REF.delta(t0)
    phi = expit((delta0[:, None] - s) / eps[:, None])
    phi0_volume = dx * phi.sum(axis=1)
    mass_in = np.zeros(len(rows))
    n_steps = steps if steps is not None else int(round(duration / dt))
    every = int(round(0.05 / dt))
    w = np.empty_like(phi)
    samples = []
    start = process_time()
    for step in range(n_steps):
        speed = REF.rho * REF.speed(t0 + step * dt)
        w[L] = phi[L] * (1.0 - phi[L])
        w[C] = source_kernel(phi[C], "central")
        source = speed[:, None] * w * (1.0 / (dx * w.sum(axis=1)))[:, None] / REF.rho
        mass_in += dt * dx * source.sum(axis=1)
        phi = phi + dt * phase_rhs_batch(phi, source, gamma, eps, dx)
        if (step + 1) % every == 0:
            e1, e2, e3, e4, width, crossings = estimators(phi, s, dx, eps)
            exact = REF.delta(t0 + (step + 1) * dt)
            band = (phi > 1e-3) & (phi < 1 - 1e-3)
            wb = np.where(band, phi * (1 - phi), 0.0)
            fit = s + eps[:, None] * logit(np.clip(phi, 1e-3, 1 - 1e-3)) - e3[:, None]
            distortion = np.sqrt((wb * fit**2).sum(axis=1) / wb.sum(axis=1))
            samples.append(dict(elapsed=(step + 1) * dt, e1=e1 - exact, e2=e2 - exact, e3=e3 - exact,
                                width=width, distortion=distortion, crossings=crossings,
                                gap=e1 - e2, pmin=phi.min(axis=1), pmax=phi.max(axis=1)))
    cpu = process_time() - start
    if steps is not None:
        return cpu
    out = []
    for i, row in enumerate(rows):
        series = {k: np.array([smp[k][i] for smp in samples]) for k in samples[0] if k != "elapsed"}
        t = np.array([smp["elapsed"] for smp in samples])
        late = t >= 0.5 - 1e-12
        out.append(dict(row, e1_final=float(series["e1"][-1]), e1_max_abs_late=float(np.max(np.abs(series["e1"][late]))),
                        e2_max_abs=float(np.max(np.abs(series["e2"]))), e2_final=float(series["e2"][-1]),
                        e3_final=float(series["e3"][-1]),
                        gap_final=float(series["gap"][-1]), width_ratio_final=float(series["width"][-1]),
                        distortion_final_m=float(series["distortion"][-1]),
                        phase_range=[float(series["pmin"].min()), float(series["pmax"].max())],
                        nonsingle_crossings=int(np.count_nonzero(series["crossings"] != 1)),
                        mass_residual_m=float(dx * phi[i].sum() - phi0_volume[i] - mass_in[i]),
                        e1_series=series["e1"][::5].tolist(), elapsed_series=t[::5].tolist()))
    return out, cpu


def summarise_group(rows):
    """Offset statistics for one (grid, kernel, eps) group of eight rows."""
    finals = np.array([r["e1_final"] for r in rows])
    t = np.array(rows[0]["elapsed_series"])
    E = np.array([r["e1_series"] for r in rows])          # offsets x sampled times
    late = t >= 0.5 - 1e-12
    spread_t = E.max(axis=0) - E.min(axis=0)
    return dict(
        max_abs_e1_late=max(r["e1_max_abs_late"] for r in rows),
        mean_e1_final=float(finals.mean()), mean_abs_e1_final=float(np.abs(finals).mean()),
        spread_final=float(finals.max() - finals.min()), spread_max_late=float(spread_t[late].max()),
        e2_max_abs=max(r["e2_max_abs"] for r in rows),
        width_ratio_final=[r["width_ratio_final"] for r in rows],
        distortion_final_m=[r["distortion_final_m"] for r in rows],
        phase_range=[min(r["phase_range"][0] for r in rows), max(r["phase_range"][1] for r in rows)],
        nonsingle_crossings=sum(r["nonsingle_crossings"] for r in rows),
        max_abs_mass_residual_m=max(abs(r["mass_residual_m"]) for r in rows),
    )


ALIGN_ROWS = {"coarse": [("logistic", 1.5), ("central", 1.5), ("logistic", 2.0), ("logistic", 3.0)],
              "fine": [("logistic", 1.5), ("central", 1.5), ("logistic", 2.0), ("logistic", 3.0)],
              "finest": [("logistic", 1.5), ("central", 1.5)]}


# ── drift runner ────────────────────────────────────────────────────────────

def two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


class Kahan:
    def __init__(self):
        self.s, self.c = 0.0, 0.0

    def add(self, x):
        y = x - self.c
        t = self.s + y
        self.c = (t - self.s) - y
        self.s = t


def drift_run(grid="fine", kernel="logistic", dt_factor=1.0, duration=5.0, dtype=np.float64,
              double_double=False, steps=None, sample=0.05):
    nx, dt0 = GRID[grid]
    dt = dt0 * dt_factor
    dx = 0.2 / nx
    s = (np.arange(nx) + 0.5) * dx
    eps = np.array([1.5 * dx])
    gamma = np.array([GAMMA.get((grid, "A")) or gamma_rule(nx, dt0)])
    phi = expit((DELTA_A - s) / eps[0])[None, :].astype(dtype)
    phi0_exact = math.fsum(phi[0].astype(float))
    phi0_naive = dx * phi.astype(np.float64).sum()     # M6 diagnostic, plain summation
    naive_in = 0.0
    comp_in = Kahan()
    rounding = Kahan()          # exact per-step update rounding: fl(phi + inc) - (phi + inc)
    telescoping = Kahan()       # sum(dt*rhs) - dt*sum(source): flux-divergence and product rounding
    if double_double:
        hi, lo = phi.astype(np.float64).copy(), np.zeros_like(phi, dtype=np.float64)
        dd_in = Kahan()
    n_steps = steps if steps is not None else int(round(duration / dt))
    every = max(1, int(round(sample / dt)))
    rec = []
    start = process_time()
    for step in range(n_steps):
        speed = REF.rho * REF.speed(T_A + step * dt)
        w = source_kernel(phi, kernel)
        source = (speed * w * (1.0 / (dx * w.sum(axis=1)))[:, None] / REF.rho).astype(dtype)
        inc = (dtype(dt) * phase_rhs_batch(phi, source, gamma.astype(dtype), eps.astype(dtype), dtype(dx))).astype(dtype)
        intended = float(dt) * float(np.sum(source.astype(np.float64))) * dx
        naive_in += float(dt * dx * source.sum())
        comp_in.add(intended)
        if dtype is np.float64:
            new, err = two_sum(phi, inc)
            rounding.add(-dx * float(np.sum(err)))
            telescoping.add(dx * float(np.sum(inc)) - intended)
        else:
            new = phi + inc
            exact_change = new.astype(np.float64) - phi.astype(np.float64)   # exact for float32 operands
            rounding.add(dx * float(np.sum(exact_change - inc.astype(np.float64))))
            telescoping.add(dx * float(np.sum(inc.astype(np.float64))) - intended)
        if double_double:
            wd = source_kernel(hi, kernel)
            src_d = speed * wd * (1.0 / (dx * wd.sum(axis=1)))[:, None] / REF.rho
            inc_d = dt * phase_rhs_batch(hi, src_d, gamma, eps, dx)
            dd_in.add(float(dt) * float(np.sum(src_d)) * dx)
            sh, e = two_sum(hi, inc_d)
            lo = lo + e
            hi, lo = two_sum(sh, lo)
        phi = new
        if (step + 1) % every == 0:
            vol = dx * (math.fsum(phi[0].astype(float)) - phi0_exact)
            row = dict(elapsed=(step + 1) * dt,
                       naive=float(dx * phi.astype(np.float64).sum() - phi0_naive - naive_in),
                       compensated=vol - comp_in.s, rounding=rounding.s, telescoping=telescoping.s)
            if double_double:
                row["double_double"] = dx * (math.fsum(hi[0]) + math.fsum(lo[0]) - phi0_exact) - dd_in.s
            rec.append(row)
    cpu = process_time() - start
    if steps is not None:
        return cpu
    return rec, cpu, dt


def classify(times, values):
    times, values = np.asarray(times), np.asarray(values)
    slope, intercept = np.polyfit(times, values, 1)
    ss = np.sum((values - values.mean()) ** 2)
    r2 = float(1 - np.sum((values - slope * times - intercept) ** 2) / ss) if ss > 0 else 0.0
    tail = values[int(0.2 * len(values)):]
    consistent = bool(np.all(tail < 0) or np.all(tail > 0))
    late = times >= 1.0
    mag = np.abs(values[late])
    b = float(np.polyfit(np.log(times[late]), np.log(mag), 1)[0]) if np.all(mag > 0) else None
    if r2 >= 0.9 and consistent and b is not None and 0.8 <= b <= 1.2:
        kind = "linear"
    elif (not consistent) or (b is not None and 0.3 <= b <= 0.7):
        kind = "random-walk-like"
    else:
        kind = "other systematic"
    return dict(slope_m_per_s=float(slope), r2=r2, sign_consistent_last80=consistent, growth_exponent=b, kind=kind)


def drift_summary(rec, dt, label, cpu):
    t = [r["elapsed"] for r in rec]
    keys = [k for k in rec[0] if k != "elapsed"]
    out = dict(label=label, dt=dt, cpu_seconds=cpu, final={k: rec[-1][k] for k in keys},
               max_abs={k: float(max(abs(r[k]) for r in rec)) for k in keys},
               classification={k: classify(t, [r[k] for r in rec]) for k in ("naive", "compensated")
                               if any(r[k] != 0 for r in rec)},
               attribution_closure_m=float(max(abs(r["compensated"] - r["rounding"] - r["telescoping"]) for r in rec)),
               series_elapsed=t[::4], series={k: [r[k] for r in rec][::4] for k in keys})
    return out


# ── stages ──────────────────────────────────────────────────────────────────

PILOT_STEPS = 1000


def stage_pilot():
    timings, projected = {}, {}
    for grid in ("coarse", "fine", "finest"):
        rows = make_rows(grid, ALIGN_ROWS[grid])
        per = run_rows(grid, rows, steps=PILOT_STEPS) / PILOT_STEPS
        n = int(round(5.0 / GRID[grid][1]))
        timings[f"alignment_{grid}"] = dict(rows=len(rows), seconds_per_step=per, steps=n)
        projected[f"alignment_{grid}"] = per * n
    for label, kw in (("drift_dd", dict(double_double=True)), ("drift_f64", {}),
                      ("drift_f32", dict(dtype=np.float32))):
        per = drift_run(steps=PILOT_STEPS, **kw) / PILOT_STEPS
        timings[label] = dict(seconds_per_step=per)
    fine_steps = int(round(5.0 / GRID["fine"][1]))
    coarse_steps = int(round(5.0 / GRID["coarse"][1]))
    coarse_per = drift_run(grid="coarse", steps=PILOT_STEPS) / PILOT_STEPS
    projected["drift"] = (timings["drift_dd"]["seconds_per_step"] * fine_steps * 2          # K2 and K1 with dd
                          + timings["drift_f64"]["seconds_per_step"] * (2 * fine_steps + fine_steps / 2)  # dt/2, 2dt
                          + timings["drift_f32"]["seconds_per_step"] * fine_steps
                          + coarse_per * coarse_steps)
    projected["drift_long"] = timings["drift_f64"]["seconds_per_step"] * 4 * fine_steps    # 20 s
    projected["history"] = 12.0
    projected["total"] = sum(projected.values())
    cpu = sum(v.get("seconds_per_step", 0) for v in timings.values()) * PILOT_STEPS + coarse_per * PILOT_STEPS
    update("pilot", dict(pilot_steps=PILOT_STEPS, timings=timings, projected_cpu_seconds=projected,
                         gate=GATE_S), cpu=cpu)
    print(json.dumps(dict(timings=timings, projected=projected), indent=1, default=float))


def stage_history():
    require("history", projection("history"))
    m4 = {r["name"]: r for r in load("milestone_4.json")["four_case_study"]["sensitivity_cell_average_start"]["runs"]}
    m6 = {r["name"]: r for r in load("milestone_6.json")["coupled_raw_K2"]["runs"]}
    keys = ("front", "vapour_volume", "sensible_change", "wall_heat", "mass_change", "physical_energy_residual")
    start = process_time()
    out = {}
    for label, options, reference in (
            ("explicit_central_vs_M4_sensitivity", dict(cut_source_kernel="central"), m4),
            ("default_vs_M6_logistic", {}, m6)):
        run = benchmark(nx=400, dt=0.000125, duration=5.0, start_time=T_A, name="coarse_A",
                        wall_options=MirroredStefanOptions(track_cell_crossings=True, energy_residual_limit=1e-5,
                                                           thermal_operator="cutcell", **options),
                        initial_temperature=lambda p, ref, x, t: mirrored_initial_temperature(p, ref, x, t))
        new, old = run["records"][-1], reference["coarse_A"]["records"][-1]
        out[label] = dict(bitwise={k: bool(np.array_equal(np.asarray(new[k], float), np.asarray(old[k], float)))
                                   for k in keys},
                          records_equal=len(run["records"]) == len(reference["coarse_A"]["records"]))
        out[label]["all_bitwise"] = all(out[label]["bitwise"].values())
        print(label, out[label], flush=True)
    update("history", out, cpu=process_time() - start)


def stage_alignment(grids):
    m5 = {(r["grid"], r["label"]): r for r in load("milestone_5.json")["phase_only"]["rows"] if r["block"] == "L"}
    for grid in grids:
        require(f"alignment_{grid}", projection(f"alignment_{grid}"))
        rows = make_rows(grid, ALIGN_ROWS[grid])
        out, cpu = run_rows(grid, rows)
        groups = {}
        for kernel, eps_factor in ALIGN_ROWS[grid]:
            members = [r for r in out if r["kernel"] == kernel and r["eps_factor"] == eps_factor]
            groups[f"{kernel}_eps{eps_factor:g}"] = summarise_group(members)
        repro = {}
        for r in out:
            label = {"logistic": "K2", "central": "K1"}[r["kernel"]] + f"_offset{r['offset']:g}"
            if r["eps_factor"] == 1.5 and (grid, label) in m5:
                repro[label] = r["gap_final"] == m5[grid, label]["gap_final"]
        update(f"alignment_{grid}", dict(rows=out, groups=groups, m5_offset_reproduction_bitwise=repro,
                                         gamma=rows[0]["gamma"]), cpu=cpu)
        print(grid, round(cpu, 1), json.dumps({k: {q: v[q] for q in ("max_abs_e1_late", "mean_e1_final", "spread_max_late",
                                                                       "e2_max_abs", "max_abs_mass_residual_m")}
                                               for k, v in groups.items()}, default=float), repro, flush=True)


def stage_drift():
    require("drift", projection("drift"))
    runs, total = [], 0.0
    plan = (("fine_logistic_dt", dict(double_double=True)),
            ("fine_central_dt", dict(kernel="central", double_double=True)),
            ("fine_logistic_dt_half", dict(dt_factor=0.5)),
            ("fine_logistic_dt_double", dict(dt_factor=2.0)),
            ("fine_logistic_float32", dict(dtype=np.float32)),
            ("coarse_logistic_dt", dict(grid="coarse")))
    for label, kw in plan:
        rec, cpu, dt = drift_run(**kw)
        total += cpu
        runs.append(drift_summary(rec, dt, label, cpu))
        print(label, round(cpu, 1), {k: f"{v:.2e}" for k, v in runs[-1]["final"].items()},
              {k: v["kind"] for k, v in runs[-1]["classification"].items()},
              f"closure {runs[-1]['attribution_closure_m']:.1e}", flush=True)
    update("drift", dict(runs=runs, longdouble_is_float64=bool(np.finfo(np.longdouble).eps == np.finfo(float).eps)),
           cpu=total)


def stage_drift_long():
    require("drift_long", projection("drift_long"))
    rec, cpu, dt = drift_run(duration=20.0, sample=0.25)
    summary = drift_summary(rec, dt, "fine_logistic_dt_20s", cpu)
    delta_change = float(REF.delta(T_A + 20.0) - REF.delta(T_A))
    summary["relative_to_volume_change"] = {k: v / delta_change for k, v in summary["max_abs"].items()}
    update("drift_long", summary, cpu=cpu)
    print(round(cpu, 1), summary["final"], summary["classification"], summary["relative_to_volume_change"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "history", "alignment", "drift", "drift_long"))
    parser.add_argument("grids", nargs="*", default=["coarse", "fine"])
    args = parser.parse_args()
    if args.stage == "alignment":
        stage_alignment(args.grids)
    else:
        {"pilot": stage_pilot, "history": stage_history, "drift": stage_drift,
         "drift_long": stage_drift_long}[args.stage]()


if __name__ == "__main__":
    main()
