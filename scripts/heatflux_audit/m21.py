"""M21: opt-in face normal of the 1-D phase operator (KD-3), gated per MILESTONE_21_PROTOCOL.md Amendment A.

    .venv/bin/python -m scripts.heatflux_audit.m21 --cpu-cap <c> --suite-cpu <s>

The full test suite (G0, part 1) is run separately before this harness, and its CPU is passed in for the
ledger. This harness runs: G0 bitwise checks and the legacy M19 rerun (A5), the pilot, the A control
(N = 100), B (G2, G1, G3, G4, G5), and the legacy 300 s control. Warnings are recorded, never suppressed.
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

from . import m19, m20
from ._common import RESULTS, provenance
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d
from src.stefan1d import StefanReference, phase_rhs_1d

OUT = Path(RESULTS) / "milestone_21.json"
T0 = m19.T0
GRIDS = m19.GRIDS
G2_GRIDS = (100, 141, 200)
LONG = 300.0
SEED_HORIZON = 60.0
PHI_TAIL = float(expit(-20.0))
G2_BOUND = 2 * PHI_TAIL
G3A_BOUND = 1e-9
SEED_AMP = 1e-12
SEED_OFFSETS = (30, 40, 50)
REC_REF = sorted(set(np.round(np.arange(0.5, 15.3 + 1e-9, 0.5), 6).tolist() + [round(28 - T0, 6), round(40 - T0, 6)]))
REC_A = sorted(set(REC_REF + np.round(np.arange(15.5, 35.3 + 1e-9, 0.5), 6).tolist() + [round(60 - T0, 6)]))


def roundtrip(x):
    return json.loads(json.dumps(x, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))


def far_stats(p, row):
    centres = (np.arange(p.Nx) + 0.5) * p.dx
    s = p.dx * row.sum()
    vals = row[centres >= s + 20 * p.eps]
    if vals.size == 0:
        return s, 0.0, 0, 0
    inc = int(np.count_nonzero(np.diff(vals) > 0))
    nmax = int(np.count_nonzero((vals[1:-1] > vals[:-2]) & (vals[1:-1] > vals[2:]))) if vals.size > 2 else 0
    return s, float(vals.max()), inc, nmax


def seed(p, phi0):
    s0 = p.dx * phi0[0].sum()
    x = (np.arange(p.Nx) + 0.5) * p.dx
    bump = sum(SEED_AMP * np.exp(-(x - (s0 + k * p.eps)) ** 2 / (2 * p.eps ** 2)) for k in SEED_OFFSETS)
    return phi0 + bump[None, :], bump


def long_run(nx, normal, horizon, seeded=False, keep_until=0.0):
    p = m19.params(nx, horizon)
    p.save_every = int(round(1.0 / p.dt))
    ref = StefanReference(p)
    phi0, T0f = m19.initial_state(p, ref)
    bump = None
    if seeded:
        phi0, bump = seed(p, phi0)
    rec, profiles = [], {}

    def cb(step, t, st):
        row = st["phi"][0]
        s, m, inc, nmax = far_stats(p, row)
        rec.append(dict(step=step, t=t, front=s, m=m, increases=inc, local_maxima=nmax))
        if t <= keep_until + 1e-9:
            profiles[step] = row.copy()
    res = run_2d(p, phi0, T0=T0f, callback=cb, planar_cutcell=PlanarCutCellOptions(phase_normal=normal))
    d = res["planar_cutcell"]
    n = d["steps"]
    X = d["energy_scale"]
    exact = dict(energy=bool(d["max_energy_residual"] <= 4 * n * m19.U * X),
                 mass=bool(d["max_mass_closure"] <= 4 * n * p.Nx * m19.U * float(ref.delta(T0))),
                 no_reversal=bool(not d["reversals"]), rows_identical=bool(d["rows_identical"]))
    info = dict(nx=nx, normal=normal, horizon=horizon, steps=n, record_interval=p.save_every * p.dt,
                exact_checks=exact, max_energy_residual=d["max_energy_residual"],
                max_mass_closure=d["max_mass_closure"], n_regroupings=len(d["regroupings"]),
                seeded_mass=None if bump is None else float(p.dx * bump.sum()), records=rec)
    return p, info, profiles


def g2_eval(info):
    rec = [r for r in info["records"]]
    t = np.array([r["t"] for r in rec])
    m = np.array([r["m"] for r in rec])
    worst = int(np.argmax(m))
    out = dict(bound=G2_BOUND, max_m=float(m.max()), max_m_time=float(t[worst]), pass_=bool(np.all(m <= G2_BOUND)),
               first_exceed=None, m_start=float(m[0]), m_end=float(m[-1]))
    exc = np.flatnonzero(m > G2_BOUND)
    if exc.size:
        out["first_exceed"] = dict(t=float(t[exc[0]]), m=float(m[exc[0]]))
    # Secondary (reported): rate over the last 150 s, records with m > 0.
    sel = (t >= t[-1] - 150.0) & (m > 0)
    if sel.sum() >= 10:
        fit = stats.linregress(t[sel], np.log(m[sel]))
        tq = stats.t.ppf(0.975, sel.sum() - 2)
        alg = stats.linregress(np.log(t[sel]), np.log(m[sel]))
        out["rate"] = dict(lambda_per_s=float(fit.slope), stderr=float(fit.stderr),
                           ci95=[float(fit.slope - tq * fit.stderr), float(fit.slope + tq * fit.stderr)],
                           r2=float(fit.rvalue ** 2), n=int(sel.sum()),
                           alg_exponent=float(alg.slope), alg_r2=float(alg.rvalue ** 2))
    else:
        out["rate"] = dict(lambda_per_s=None, note="fewer than 10 records with m > 0 in the last 150 s: decaying")
    mid = m[np.searchsorted(t, t[-1] - 150.0)]
    last20 = m[np.searchsorted(t, t[-1] - 20.0)]
    r = out["rate"]
    if m[-1] < mid:
        cls = "decaying"
    elif last20 > 0 and m[-1] / last20 < 1.05:
        cls = "saturating"
    elif r.get("lambda_per_s") is not None and r["r2"] >= 0.99 and r["r2"] > r["alg_r2"]:
        cls = "exponential"
    elif r.get("lambda_per_s") is not None and r["alg_r2"] >= 0.99:
        cls = "algebraic"
    else:
        cls = "unclassified"
    out["classification"] = cls
    return out


def g1_count(records):
    viol = [r for r in records if r["increases"] or r["local_maxima"]]
    return dict(records=len(records), violating_records=len(viol),
                first=None if not viol else dict(t=viol[0]["t"], increases=viol[0]["increases"],
                                                  local_maxima=viol[0]["local_maxima"]))


def m19_run(nx, horizon, record, normal):
    """An M19 run through the route, with far-field monotonicity recorded about every 0.5 s (G1)."""
    p0 = m19.params(nx, horizon)
    every = int(round(0.5 / p0.dt))
    mono = []

    def cb(step, t, st):
        s, m, inc, nmax = far_stats(p0, st["phi"][0])
        mono.append(dict(t=t, m=m, increases=inc, local_maxima=nmax))
    p, ref, res = m19.run_case(nx, horizon, record, phase_normal=normal, callback=cb, save_every=every)
    return p, ref, res, mono


def main(cap, suite_cpu):
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("CPU ceiling reached")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance(), protocol="MILESTONE_21_PROTOCOL.md Amendment A", cpu_cap_harness=cap,
                suite_cpu_G0=suite_cpu, ledger=[], status={})

    def save():
        tmp = OUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
        os.replace(tmp, OUT)

    def ledger(item, t0):
        data["ledger"].append(dict(item=item, cpu_seconds=process_time() - t0))
        save()

    m19data = json.loads((Path(RESULTS) / "milestone_19.json").read_text())
    s1p = json.loads((Path(RESULTS) / "milestone_20_stage1prime.json").read_text())
    legacy_traces = {}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            # ---- G0: bitwise checks -------------------------------------------------------------
            tick = process_time()
            p = m19.params(100, 15.3)
            ref = StefanReference(p)
            phi0, _ = m19.initial_state(p, ref)
            rng = np.random.default_rng(2021)
            states = [phi0[0]] + [rng.random(p.Nx) * rng.choice([1.0, 1e-9, 1e-20]) for _ in range(100)]
            bit = True
            for st in states:
                mdot = rng.random(p.Nx) * 1e-3
                a = phase_rhs_1d(st, mdot, p.gamma, p)
                b = phase_rhs_1d(st, mdot, p.gamma, p, "legacy")
                dx, eps = p.dx, p.eps
                dphi_f = (st[1:] - st[:-1]) / dx
                phi_f = 0.5 * (st[1:] + st[:-1])
                mag_f = np.sqrt(dphi_f ** 2 + 1e-14)
                J_f = p.gamma * (eps * dphi_f - phi_f * (1.0 - phi_f) / mag_f * dphi_f)
                c = np.zeros_like(st)
                c[:-1] += J_f / dx
                c[1:] -= J_f / dx
                c = c + mdot / p.rho_v
                bit &= bool(np.array_equal(a, c) and np.array_equal(b, c))
            g0 = dict(phase_rhs_bitwise_101_states=bit, legacy_m19={})
            data["G0"] = g0
            if not bit:
                raise RuntimeError("G0 failed: legacy phase_rhs_1d not bitwise; stopping M21")
            # ---- G0 / A5: legacy M19 rerun, metrics equal to stored -----------------------------------
            for nx in GRIDS:
                p, ref, res = m19.run_case(nx, 15.3, REC_REF)
                met = m19.metrics(p, ref, res)
                stored = next(r for r in m19data["refinement"] if r["nx"] == nx)
                mine = roundtrip({k: met[k] for k in m20.D1_KEYS})
                diff = [k for k in m20.D1_KEYS if mine[k] != stored[k]]
                legacy_traces[nx] = res["planar_cutcell"]["trace_front"].copy()
                g0["legacy_m19"][str(nx)] = dict(mismatches=diff, pass_=not diff)
                save()
                print("G0 legacy", nx, diff, flush=True)
                if diff:
                    raise RuntimeError(f"G0 failed: legacy M19 rerun differs from stored at Nx = {nx}; stopping M21")
            p, ref, res = m19.run_case(200, 35.3, REC_A)
            met = m19.metrics(p, ref, res)
            mine = roundtrip({k: met[k] for k in m20.D1_KEYS})
            diff = [k for k in m20.D1_KEYS if mine[k] != m19data["case_A"][k]]
            legacy_traces["A"] = res["planar_cutcell"]["trace_front"].copy()
            g0["legacy_case_A"] = dict(mismatches=diff, pass_=not diff)
            if diff:
                raise RuntimeError("G0 failed: legacy Case A differs from stored; stopping M21")
            g0["pass_"] = True
            ledger("G0 bitwise checks and legacy M19 rerun (5 grids + Case A)", tick)
            print("G0 pass", flush=True)
            # ---- Pilot ---------------------------------------------------------------------------------
            tick = process_time()
            p = m19.params(200, 2000 * m19.dt_for(200))
            ref = StefanReference(p)
            phi0, T0f = m19.initial_state(p, ref)
            run_2d(p, phi0, T0=T0f, planar_cutcell=PlanarCutCellOptions(phase_normal="bounded"))
            rate = (process_time() - tick) / 2000
            m19_steps = sum(math.ceil(15.3 / m19.dt_for(nx)) for nx in GRIDS)
            steps = dict(
                A_control=math.ceil(LONG / m19.dt_for(100)) + math.ceil(15.3 / m19.dt_for(100)),
                B_G2=sum(math.ceil(LONG / m19.dt_for(nx)) for nx in G2_GRIDS),
                B_G3=m19_steps + math.ceil(35.3 / m19.dt_for(200)),
                B_G4=3 * m19_steps + math.ceil(15.3 / m19.dt_for(100)) + math.ceil(15.3 / m19.dt_for(141)),
                B_G5=sum(math.ceil(SEED_HORIZON / m19.dt_for(nx)) for nx in G2_GRIDS),
                legacy_control=math.ceil(LONG / m19.dt_for(100)))
            proj = 1.5 * rate * sum(steps.values()) + 10.0
            spent = process_time() - start
            data["pilot"] = dict(cpu_per_step_N200=rate, steps=steps, projection=proj, spent=spent, cap=cap)
            ledger("Pilot (2000 steps, N = 200, bounded)", tick)
            print("pilot", data["pilot"], flush=True)
            if spent + proj > cap:
                raise TimeoutError("Pilot projection exceeds the M21 harness budget; remaining items PENDING")
            # ---- A control (N = 100) ---------------------------------------------------------------------
            tick = process_time()
            pA, infoA, _ = long_run(100, "scaled", LONG)
            p, ref, res, monoA = m19_run(100, 15.3, REC_REF, "scaled")
            dA = float(np.max(np.abs(res["planar_cutcell"]["trace_front"] - legacy_traces[100])))
            data["A_control"] = dict(G2=g2_eval(infoA), G1=g1_count(infoA["records"] + monoA),
                                     G3a=dict(max_front_diff=dA, bound=G3A_BOUND, pass_=bool(dA <= G3A_BOUND)),
                                     long_run={k: v for k, v in infoA.items() if k != "records"},
                                     records=infoA["records"], eligible=False)
            ledger("A control: G2/G1 at N = 100 over 300 s, G3(a) at N = 100", tick)
            print("A control", data["A_control"]["G2"]["pass_"], data["A_control"]["G1"], dA, flush=True)
            # ---- B ------------------------------------------------------------------------------------------
            B = dict(G2={}, long_runs={})
            data["B"] = B
            unseeded_profiles = {}
            b_stopped = None
            for nx in G2_GRIDS:
                tick = process_time()
                pB, infoB, prof = long_run(nx, "bounded", LONG, keep_until=SEED_HORIZON)
                unseeded_profiles[nx] = prof
                B["G2"][str(nx)] = g2_eval(infoB)
                B["long_runs"][str(nx)] = infoB
                ledger(f"B G2 N = {nx}", tick)
                print("B G2", nx, B["G2"][str(nx)]["pass_"], B["G2"][str(nx)]["max_m"],
                      B["G2"][str(nx)]["classification"], flush=True)
                if not all(infoB["exact_checks"].values()):
                    b_stopped = f"exact check failed in the B long run at Nx = {nx}"
                    break
                if nx == 100 and not B["G2"]["100"]["pass_"]:
                    b_stopped = "G2 failed at Nx = 100; B stopped before finer grids (Amendment A6)"
                    break
            lam = {nx: B["G2"][str(nx)]["rate"].get("lambda_per_s") for nx in G2_GRIDS if str(nx) in B["G2"]}
            trend = dict(lambda_by_grid={str(k): v for k, v in lam.items()},
                         eps_by_grid={str(nx): m19.params(nx, 1.0).eps for nx in lam})
            if len(lam) == 3 and all(v is not None and v > 0 for v in lam.values()):
                fit = stats.linregress(np.log([m19.params(nx, 1.0).eps for nx in lam]), np.log(list(lam.values())))
                trend["loglog_slope_vs_eps"] = float(fit.slope)
            B["G2_rate_trend"] = trend
            B["G2_pass"] = bool(b_stopped is None and all(B["G2"][str(nx)]["pass_"] for nx in G2_GRIDS))
            save()
            if b_stopped is None:
                # G1 ------------------------------------------------------------------------------------
                g1_records = [r for nx in G2_GRIDS for r in B["long_runs"][str(nx)]["records"]]
                # G3 ------------------------------------------------------------------------------------
                tick = process_time()
                rows, g3a, runs = [], {}, {}
                for nx in GRIDS:
                    p, ref, res, mono = m19_run(nx, 15.3, REC_REF, "bounded")
                    g1_records += mono
                    met = m19.metrics(p, ref, res)
                    rows.append(met)
                    runs[nx] = (p, ref, res, met)
                    dd = float(np.max(np.abs(res["planar_cutcell"]["trace_front"] - legacy_traces[nx])))
                    g3a[str(nx)] = dict(max_front_diff=dd, pass_=bool(dd <= G3A_BOUND))
                    print("B G3", nx, met["exact_checks"], dd, flush=True)
                    if not all(met["exact_checks"].values()):
                        b_stopped = f"exact check (A7) failed in B G3 at Nx = {nx}"
                        break
                if b_stopped is None:
                    p, ref, res, mono = m19_run(200, 35.3, REC_A, "bounded")
                    g1_records += mono
                    case_a = m19.metrics(p, ref, res)
                    dd = float(np.max(np.abs(res["planar_cutcell"]["trace_front"] - legacy_traces["A"])))
                    g3a["A"] = dict(max_front_diff=dd, pass_=bool(dd <= G3A_BOUND))
                    sc = m19.score(rows)
                    r200 = next(r for r in rows if r["nx"] == 200)
                    ident = all(case_a["record_values"][k] == r200["record_values"][k] for k in r200["record_values"])
                    bound_a = 6.35e-7
                    errs_a = {t: abs(v["front_error_rel"]) * float(StefanReference(m19.params(200, 1.0)).delta(float(t)))
                              for t, v in case_a["report"].items()}
                    B["G3"] = dict(
                        G3a=g3a, G3a_pass=bool(all(v["pass_"] for v in g3a.values())),
                        G3b=sc["front"], G3b_pass=bool(sc["front"]["consistent"] and sc["front"]["order_ok"]),
                        G3c=dict(front_errors_abs=errs_a, bound=bound_a, pass_=bool(all(e <= bound_a for e in errs_a.values()))),
                        rows=[{k: v for k, v in r.items() if k != "record_values"} for r in rows])
                    B["G4_M19"] = dict(
                        A6=sc, A6_pass=bool(all(v["consistent"] and v["order_ok"] for k, v in sc.items() if k in m19.FLOORS)),
                        A7_pass=bool(all(all(r["exact_checks"].values()) for r in rows) and all(case_a["exact_checks"].values())),
                        A1=dict(bitwise_identical_to_refinement_at_40s=bool(ident), late_ok=B["G3"]["G3c"]["pass_"]),
                        A4_regroupings={str(r["nx"]): r["regroupings"] for r in rows},
                        A5_diagnostics={k: sc[k] for k in ("pointwise_flux", "rms_flux")},
                        case_A={k: v for k, v in case_a.items() if k != "record_values"})
                    ledger("B G3 (M19 set + Case A, bounded)", tick)
                B["G1"] = g1_count(g1_records)
                B["G1_pass"] = B["G1"]["violating_records"] == 0
                save()
            if b_stopped is None:
                # G4: Stage 1' under Amendment B through the bounded normal ---------------------------------
                tick = process_time()
                G4 = dict(D1={})
                B["G4_stage1prime"] = G4
                rows_r = {1.0: []}
                base = {}
                for nx in GRIDS:
                    p, ref, phi0, T0f, res = m20.case(nx, 1.0, "bounded")
                    met = m19.metrics(p, ref, res)
                    rows_r[1.0].append(met)
                    base[nx] = res
                    mine = roundtrip({k: met[k] for k in m20.D1_KEYS})
                    theirs = roundtrip({k: runs[nx][3][k] for k in m20.D1_KEYS})
                    diff = [k for k in m20.D1_KEYS if mine[k] != theirs[k]]
                    g = dict(metric_mismatches=diff)
                    if nx in (100, 141):
                        r2 = runs[nx][2]
                        g["arrays_bitwise"] = bool(np.array_equal(r2["phi"], res["phi"]) and np.array_equal(r2["T"], res["T"])
                                                   and np.array_equal(r2["planar_cutcell"]["trace_front"], res["planar_cutcell"]["trace_front"])
                                                   and np.array_equal(r2["planar_cutcell"]["trace_interface_flux"],
                                                                      res["planar_cutcell"]["trace_interface_flux"]))
                    g["pass"] = bool(not diff and g.get("arrays_bitwise", True))
                    met["exact_checks"] = m20.thermal_exact_B(p, ref, res, met)
                    G4["D1"][str(nx)] = g
                    print("G4 D1", nx, g, flush=True)
                    if not g["pass"]:
                        b_stopped = f"G4 D1 failed at Nx = {nx}"
                        break
                if b_stopped is None:
                    G4["reference"] = m20.qualify_reference()
                    tp = process_time()
                    p = m20.params(400, 1e-3, t_end=400 * m19.dt_for(400))
                    ref = m20.reference(p)
                    phi0, T0f = m19.initial_state(p, ref)
                    m20.run(p, phi0, T0f, ref, (), phase_normal="bounded")
                    G4["pilot"] = dict(cpu_per_step_N400=(process_time() - tp) / 400)
                    G4["D2"], G4["D3"], G4["runs"], G4["outflow_vs_legacy"] = {}, {}, {}, {}
                    for ratio in (0.1, 1e-3):
                        rows_r[ratio] = []
                        for nx in GRIDS:
                            p, ref, phi0, T0f, res = m20.case(nx, ratio, "bounded")
                            met = m19.metrics(p, ref, res)
                            met["exact_checks"] = m20.thermal_exact_B(p, ref, res, met)
                            d = res["planar_cutcell"]
                            met["outlet_phase_outflow"] = d["outlet_phase_outflow"]
                            met["far_phi_max"] = max(r["far_phi"] for r in d["records"])
                            gate = m20.d2_B(p, ref, base[nx], res, met["front"])
                            dD = m20.distortion(base[nx], res)
                            rows_r[ratio].append(met)
                            G4["runs"].setdefault(str(ratio), []).append(
                                {k: v for k, v in met.items() if k not in ("record_values", "regroupings")})
                            G4["D2"].setdefault(str(ratio), {})[str(nx)] = gate
                            G4["D3"].setdefault(str(ratio), {})[str(nx)] = dict(delta_D=dD, bound=d["u_max"] / p.gamma,
                                                                                D3a=bool(dD <= d["u_max"] / p.gamma))
                            legacy_row = next(r for r in s1p["runs"][str(ratio)] if r["nx"] == nx)
                            G4["outflow_vs_legacy"].setdefault(str(ratio), {})[str(nx)] = dict(
                                bounded=d["outlet_phase_outflow"], legacy=legacy_row.get("outlet_phase_outflow"),
                                far_phi_max_bounded=met["far_phi_max"], far_phi_max_legacy=legacy_row.get("far_phi_max"))
                            save()
                            ok = all(met["exact_checks"].values())
                            print("G4 run", ratio, nx, "exact", ok, "D2", gate["pass_"], flush=True)
                            if not ok:
                                b_stopped = f"G4 exact check failed at r = {ratio}, Nx = {nx}"
                                break
                            if not gate["pass_"]:
                                b_stopped = f"G4 D2' failed at r = {ratio}, Nx = {nx}"
                                break
                        if b_stopped:
                            break
                if b_stopped is None:
                    scores = {str(r): m19.score(rows_r[r]) for r in rows_r}
                    d3 = G4["D3"]
                    d3["D3b"] = {}
                    for nx in GRIDS:
                        a, b = d3["0.1"][str(nx)]["delta_D"], d3["0.001"][str(nx)]["delta_D"]
                        d3["D3b"][str(nx)] = (dict(ratio=b / a, pass_=bool(0.89 <= b / a <= 1.39)) if a > 1e-9 and b > 1e-9
                                              else dict(ratio=None, pass_=bool(a <= 1e-9 and b <= 1e-9)))
                    d3["D3c"] = {}
                    for r in ("0.1", "0.001"):
                        f400, f200 = d3[r]["400"]["delta_D"], d3[r]["200"]["delta_D"]
                        d3["D3c"][r] = dict(ratio=f400 / f200 if f200 else None, pass_=bool(f200 and 0.5 <= f400 / f200 <= 2.0))
                    G4["scores"] = scores
                    G4["summary"] = dict(
                        D1=all(g["pass"] for g in G4["D1"].values()), reference=bool(G4["reference"]["pass"]),
                        exact=all(all(m["exact_checks"].values()) for r in rows_r for m in rows_r[r]),
                        accuracy=all(v["consistent"] and v["order_ok"] for r in scores for k, v in scores[r].items() if k in m19.FLOORS),
                        D2=all(g["pass_"] for r in G4["D2"].values() for g in r.values()),
                        D3=(all(v["D3a"] for r in ("0.1", "0.001") for v in d3[r].values())
                            and all(v["pass_"] for v in d3["D3b"].values()) and all(v["pass_"] for v in d3["D3c"].values())))
                ledger("B G4 (Stage 1' under Amendment B, bounded)", tick)
            if b_stopped is None:
                # G5: seeded bumps ---------------------------------------------------------------------------
                tick = process_time()
                G5 = {}
                for nx in G2_GRIDS:
                    p, info, prof = long_run(nx, "bounded", SEED_HORIZON, seeded=True, keep_until=SEED_HORIZON)
                    base_prof = unseeded_profiles[nx]
                    common = sorted(set(prof) & set(base_prof))
                    b = np.array([float(np.max(np.abs(prof[k] - base_prof[k]))) for k in common])
                    tt = np.array([r["t"] for r in info["records"] if r["step"] in set(common)])
                    G5[str(nx)] = dict(records=len(common), b_max=float(b.max()), b_first=float(b[0]), b_end=float(b[-1]),
                                       b_end_over_amp=float(b[-1] / SEED_AMP), t_end=float(tt[-1]),
                                       series=[[float(x), float(y)] for x, y in zip(tt, b)],
                                       local_maxima_start=info["records"][0]["local_maxima"],
                                       local_maxima_end=info["records"][-1]["local_maxima"],
                                       seeded_mass=info["seeded_mass"],
                                       seeded_mass_end=float(p.dx * (prof[common[-1]] - base_prof[common[-1]]).sum()),
                                       exact_checks=info["exact_checks"],
                                       pass_=bool(np.all(b <= 2 * SEED_AMP)),
                                       label="decaying" if b[-1] < SEED_AMP else "bounded")
                    print("B G5", nx, G5[str(nx)]["b_max"], G5[str(nx)]["b_end"], G5[str(nx)]["pass_"], flush=True)
                B["G5"] = G5
                B["G5_pass"] = all(v["pass_"] for v in G5.values())
                ledger("B G5 (seeded bumps, 3 grids, 60 s)", tick)
            B["stopped"] = b_stopped
            save()
            # ---- Legacy control ------------------------------------------------------------------------------
            tick = process_time()
            pL, infoL, _ = long_run(100, "legacy", LONG)
            data["legacy_control"] = dict(G2=g2_eval(infoL), G1=g1_count(infoL["records"]),
                                          long_run={k: v for k, v in infoL.items() if k != "records"},
                                          records=infoL["records"])
            ledger("Legacy control: 300 s at N = 100", tick)
        data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message)[:120]}" for w in caught}))
        ok = (b_stopped is None and B.get("G2_pass") and B.get("G1_pass") and B["G3"]["G3a_pass"] and B["G3"]["G3b_pass"]
              and B["G3"]["G3c"]["pass_"] and B["G4_M19"]["A6_pass"] and B["G4_M19"]["A7_pass"]
              and B["G4_M19"]["A1"]["bitwise_identical_to_refinement_at_40s"] and all(B["G4_stage1prime"]["summary"].values())
              and B.get("G5_pass"))
        data["decision"] = "GO (B, opt-in)" if ok else "NO-GO"
    except (TimeoutError, RuntimeError) as exc:
        data["stopped"] = str(exc)
        data["decision"] = "STOPPED"
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["cpu_seconds"] = process_time() - start
        save()
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpu-cap", type=float, required=True)
    ap.add_argument("--suite-cpu", type=float, required=True)
    a = ap.parse_args()
    d = main(a.cpu_cap, a.suite_cpu)
    print(json.dumps({k: d.get(k) for k in ("pilot", "decision", "stopped", "cpu_seconds", "warnings", "ledger")},
                     indent=1, default=str))
