"""M20 Stage 1: planar wall-heated vapour layer with density ratio, prescribed liquid velocity.

    .venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap <c>

Gates per MILESTONE_20_PROTOCOL.md, Amendment A (execution order A3). Audit harness only: src/ is
not modified. The step loop is the M19 route (`src.planar_heatflux.run_planar_cutcell`) with one
addition, the conservative advection of phi by the prescribed kernel-profile face velocity (A1).
For r = 1 that branch is skipped, so the arithmetic is the route's.
"""
import argparse
import dataclasses
import json
import math
import os
import signal
import warnings
from pathlib import Path
from time import process_time

import numpy as np
from scipy.special import erf

from . import m19
from ._common import RESULTS, provenance, stefan_params
from .forward_reference import ForwardStefan, Problem
from src.cutcell_stefan import source_kernel
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d
from src.stefan1d import StefanReference, phase_rhs_1d
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS) / "milestone_20_stage1.json"
T0 = m19.T0
GRIDS = m19.GRIDS
HORIZON = 15.3
U = 2.0 ** -53
RHO_L = {1.0: 1.0, 0.1: 10.0, 1e-3: 1000.0}            # rho_v = 1 throughout
D1_KEYS = ("steps", "gamma", "front", "wall_heat", "latent", "sensible", "pointwise_flux", "rms_flux",
           "temperature_min_superheat", "temperature_max_superheat", "max_energy_residual", "max_impulse",
           "max_mass_closure", "reversals", "regroupings", "n_regroupings", "report", "exact_checks")
RECORDS = sorted(set(np.round(np.arange(0.5, HORIZON + 1e-9, 0.5), 6).tolist() + [round(28 - T0, 6), round(40 - T0, 6)]))


def params(nx, ratio, t_end=HORIZON):
    return stefan_params(nx, lx=0.2, ny=4, dt=m19.dt_for(nx), t_end=t_end, save_every=10 ** 9, rho_l=RHO_L[ratio])


def reference(p):
    """Vapour-only similarity solution; exact for any rho_l with the vapour at rest (protocol 1.2)."""
    return StefanReference(dataclasses.replace(p, rho_l=p.rho_v))


def logistic_averages(p, s):
    """Logistic cell averages with dx * sum = s (the stefan_initial_state construction)."""
    dx, faces = p.dx, p.dx * np.arange(p.Nx + 1)

    def averages(c):
        return np.diff(-p.eps * np.logaddexp(0, (c - faces) / p.eps)) / dx
    lo, hi = s - 5 * dx, s + 5 * dx
    for _ in range(200):
        c = (lo + hi) / 2
        lo, hi = (c, hi) if dx * averages(c).sum() < s else (lo, c)
    return averages((lo + hi) / 2)


def run(p, phi0, T0f, ref, record_times, outlet_flux=True, phase_normal="legacy"):
    """The M19 route loop plus prescribed-velocity advection (Amendment A1).

    `outlet_flux=False` zeroes the phase flux through the outlet face; it is used only by the
    labelled D2-cause diagnostic (m20_diag.py), never by a gated run (Amendment B keeps the flux)."""
    ratio = p.rho_v / p.rho_l
    ny, nx = phi0.shape
    dx, dt = p.dx, p.dt
    latent = p.rho_v * p.h_lv
    cap = (p.rho_v * p.Cp_v, p.rho_l * p.Cp_l)
    op = TwoSidedStefan1D(nx, dx, (p.k_v, p.k_l), cap, latent)
    gamma = p.gamma
    walls = (p.T_wall - p.T_sat, 0.0)

    phi = phi0.copy()
    s = dx * phi.sum(axis=1)
    E = np.zeros((ny, 2, nx))
    E[:, 0, :] = cap[0] * dx * (T0f - p.T_sat)
    faces = dx * np.arange(nx + 1)
    beyond = faces[:-1][None, :] >= s[:, None]
    if np.any(E[:, 0, :][beyond] != 0):
        raise ValueError("Superheat found in cells entirely beyond the vapour front")
    E0, s0, m0 = E.copy(), s.copy(), phi.sum(axis=1).copy()

    n_steps = int(round(p.t_end / dt))
    record = {int(round(t / dt)): float(t) for t in record_times}
    wall_heat = np.zeros(ny)
    impulse = np.zeros(ny)
    injected = np.zeros(ny)
    outflow = np.zeros(ny)
    tmin, tmax = float((T0f - p.T_sat).min()), float((T0f - p.T_sat).max())
    reversals, regroup, records = [], [], []
    j_prev = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
    trace_q = np.empty(n_steps)
    trace_s = np.empty(n_steps + 1)
    trace_s[0] = s[0]
    speeds = (1.0 - ratio) * ref.speed(T0 + np.arange(n_steps) * dt)     # U(t^n), Roccon Eq. 28
    liquid_nonzero = None
    u_tail = 0.0
    max_energy = max_mass = max_impulse = 0.0
    max_energy_B = max_impulse_B = 0.0           # Amendment B: outlet latent outflow booked
    trace_out = np.zeros(n_steps + 1)
    for step in range(n_steps):
        Uvel = float(speeds[step])
        for r in range(ny):
            pre = op.advance(E[r], s[r], s[r], dt, walls)
            sdot = (pre.interface_flux[0] - pre.interface_flux[1]) / latent
            w = source_kernel(phi[r], "logistic")
            mdot_vol = p.rho_v * sdot * w / (dx * w.sum())
            rhs = phase_rhs_1d(phi[r], mdot_vol, gamma, p, phase_normal)
            if Uvel != 0.0:
                uf = Uvel * (np.concatenate(([0.0], np.cumsum(w))) / w.sum())
                F = np.empty(nx + 1)
                F[0] = 0.0
                F[1:-1] = 0.5 * (phi[r][:-1] + phi[r][1:]) * uf[1:-1]
                F[-1] = phi[r][-1] * uf[-1] if outlet_flux else 0.0
                rhs = rhs - (F[1:] - F[:-1]) / dx
                outflow[r] += dt * F[-1]
                if r == 0:
                    tail = (faces < s[0] - 6 * p.eps)
                    if tail.any():
                        u_tail = max(u_tail, float(np.max(np.abs(uf[tail]))))
            phi[r] = phi[r] + dt * rhs
            s_new = dx * phi[r].sum()
            st = op.advance(E[r], s[r], s_new, dt, walls)
            if s_new < s[r]:
                reversals.append(dict(step=step, row=r, time=(step + 1) * dt, decrease=float(s[r] - s_new)))
            E[r] = st.sensible
            wall_heat[r] += dt * (st.boundary_flux[0] - st.boundary_flux[1])
            impulse[r] += st.motion_mismatch
            injected[r] += dt * sdot
            if r == 0:
                trace_q[step] = st.interface_flux[0]
            s[r] = s_new
        trace_s[step + 1] = s[0]
        if liquid_nonzero is None and np.any(E[:, 1, :] != 0):
            liquid_nonzero = dict(step=step, max_abs=float(np.max(np.abs(E[:, 1, :]))))
        j_now = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
        if j_now != j_prev:
            u = s[0] / dx
            regroup.append(dict(step=step, time=(step + 1) * dt, front=float(s[0]),
                                face_distance=float(abs(u - round(u))), groups_before=list(j_prev),
                                groups_after=list(j_now)))
            j_prev = j_now
        sup = E[:, 0, :] / (cap[0] * dx)
        tmin, tmax = min(tmin, float(sup.min())), max(tmax, float(sup.max()))
        energy = (E.sum(axis=(1, 2)) + latent * s) - (E0.sum(axis=(1, 2)) + latent * s0) - wall_heat
        max_energy = max(max_energy, float(np.max(np.abs(energy))))
        max_mass = max(max_mass, float(np.max(np.abs(dx * (phi.sum(axis=1) - m0) - injected + outflow))))
        max_impulse = max(max_impulse, float(np.max(np.abs(impulse))))
        max_energy_B = max(max_energy_B, float(np.max(np.abs(energy + latent * outflow))))
        max_impulse_B = max(max_impulse_B, float(np.max(np.abs(impulse + latent * outflow))))
        trace_out[step + 1] = outflow[0]
        if step + 1 in record:
            crossings = [int(np.count_nonzero(np.diff(row >= 0.5))) for row in phi]
            i = int(np.flatnonzero(np.diff(phi[0] >= 0.5))[0]) if crossings[0] == 1 else None
            centres = (np.arange(nx) + 0.5) * dx
            half = None if i is None else float(centres[i] + dx * (phi[0, i] - 0.5) / (phi[0, i] - phi[0, i + 1]))
            records.append(dict(time=(step + 1) * dt, requested=record[step + 1], front=float(s[0]), half_height=half,
                                crossings=crossings,
                                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                                wall_heat=float(wall_heat[0]), latent=float(latent * (s[0] - s0[0])),
                                sensible=float(E[0].sum() - E0[0].sum()), tmin=tmin, tmax=tmax,
                                distortion=float(np.max(np.abs(phi[0] - logistic_averages(p, float(s[0]))))),
                                phi_min=float(phi.min()), phi_max=float(phi.max()),
                                far_phi=float(np.max(phi[0][(np.arange(nx) + 0.5) * dx >= s[0] + 20 * p.eps], initial=0.0)),
                                E_row0=E[0].copy()))
    T = p.T_sat + E[:, 0, :] / (cap[0] * dx)
    diag = dict(steps=n_steps, gamma=gamma, records=records, regroupings=regroup, reversals=reversals,
                temperature_min_superheat=tmin, temperature_max_superheat=tmax,
                max_energy_residual=max_energy, max_mass_closure=max_mass, max_impulse=max_impulse,
                energy_scale=float(np.max(np.abs(E0.sum(axis=(1, 2)) + latent * s0)) + np.max(np.abs(wall_heat))),
                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                trace_interface_flux=trace_q, trace_front=trace_s, initial_front=float(s0[0]),
                liquid_nonzero=liquid_nonzero, outlet_phase_outflow=float(outflow[0]), u_max=float(np.max(speeds)),
                u_vapour_tail_max=u_tail, max_energy_residual_B=max_energy_B, max_impulse_B=max_impulse_B,
                trace_outflow=trace_out)
    return dict(phi=phi, T=T, planar_cutcell=diag)


def case(nx, ratio, phase_normal="legacy"):
    p = params(nx, ratio)
    ref = reference(p)
    phi0, T0f = m19.initial_state(p, ref)
    return p, ref, phi0, T0f, run(p, phi0, T0f, ref, RECORDS, phase_normal=phase_normal)


def roundtrip(x):
    return json.loads(json.dumps(x, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))


# ---------------------------------------------------------------- reference qualification R1-R4
def qualify_reference():
    p = params(200, 1.0)
    ref = reference(p)
    out = {}
    st = ref.St
    lam = math.sqrt(st / 2)                         # R1: Newton, independent of brentq
    for _ in range(60):
        f = lam * math.exp(lam * lam) * math.erf(lam) - st / math.sqrt(math.pi)
        df = math.exp(lam * lam) * math.erf(lam) * (1 + 2 * lam * lam) + 2 * lam / math.sqrt(math.pi)
        lam -= f / df
    out["R1"] = dict(newton=lam, brentq=ref.xi, rel=abs(lam - ref.xi) / ref.xi)
    out["R1"]["pass"] = bool(out["R1"]["rel"] <= 1e-14)

    a, dT, k = ref.alpha, ref.dT, ref.k             # R2: residuals of the closed form (Roccon Eq. 27)

    def eq27(x, t):                                  # written out independently; complex-capable
        return ref.T_wall - dT * erf(x / (2.0 * np.sqrt(a * t))) / erf(ref.xi)
    worst_pde = worst_bc = worst_same = 0.0
    for t in (24.7, 28.0, 40.0):
        s = float(ref.delta(t))
        h = 1e-4 * s
        cs = 1e-30
        for x in np.linspace(0.05, 0.95, 20) * s:
            worst_same = max(worst_same, abs(float(ref.temperature(np.array([x]), t)[0]) - eq27(x, t)) / dT)
            Tt = np.imag(eq27(x, t + 1j * cs * t)) / (cs * t)                        # complex step in t

            def Tx(xx):
                return np.imag(eq27(xx + 1j * cs * s, t)) / (cs * s)                   # complex step in x
            Txx = (-Tx(x + 2 * h) + 8 * Tx(x + h) - 8 * Tx(x - h) + Tx(x - 2 * h)) / (12 * h)   # 4th order
            worst_pde = max(worst_pde, abs(Tt - a * Txx) / (dT * a / s ** 2))
        # wall, interface value, Stefan condition (analytic derivative of erf profile)
        Tw = float(ref.temperature(np.array([0.0]), t)[0]) - ref.T_wall
        Ts = float(ref.temperature(np.array([s]), t)[0]) - ref.T_sat
        grad = -dT / erf(ref.xi) * 2 / math.sqrt(math.pi) * math.exp(-ref.xi ** 2) / (2 * math.sqrt(a * t))
        stefan = (-k * grad - ref.rho * ref.h * float(ref.speed(t))) / (ref.rho * ref.h * float(ref.speed(t)))
        worst_bc = max(worst_bc, abs(Tw) / dT, abs(Ts) / dT, abs(stefan))
    out["R2"] = dict(pde_rel=worst_pde, bc_rel=worst_bc, ref_vs_eq27=worst_same,
                     pass_=bool(worst_pde <= 1e-8 and worst_bc <= 1e-12 and worst_same <= 1e-14))

    out["R3"] = {}                                  # R3: independent forward solve, every ratio
    r3_ok = True
    for ratio in RHO_L:
        q = params(200, ratio)
        s0 = float(ref.delta(T0))
        prob = Problem(conductivity=(q.k_v, q.k_l), capacity=(q.rho_v * q.Cp_v, q.rho_l * q.Cp_l),
                       latent=q.rho_v * q.h_lv, length=q.Lx, start=s0,
                       initial=(lambda x: np.asarray(ref.temperature(np.asarray(x, float), T0), float) - ref.T_sat,
                                lambda x: np.zeros_like(np.asarray(x, float))),
                       wall=(lambda t: dT, lambda t: 0.0))
        times = np.linspace(0, HORIZON, 154)
        row = {}
        for nodes in (24, 40):
            f = ForwardStefan(prob, nodes).solve(HORIZON, rtol=1e-12, atol=1e-14)
            sf = f.position(times)
            row[nodes] = dict(front_rel=float(np.max(np.abs(sf - ref.delta(T0 + times)) / ref.delta(T0 + times))),
                              liquid_max_abs=float(max(np.max(np.abs(f.temperature(np.linspace(sf[j] + 1e-9, q.Lx, 50),
                                                                                   times[j])))
                                                       for j in range(0, len(times), 17))))
        row["pass"] = bool(row[40]["front_rel"] <= 1e-8 and row[40]["liquid_max_abs"] <= 1e-12)
        r3_ok &= row["pass"]
        out["R3"][str(ratio)] = row
    out["R3"]["pass"] = bool(r3_ok)

    worst = 0.0                                     # R4: global mass identity with outflow
    for ratio, rho_l in RHO_L.items():
        for t in (24.7, 28.0, 40.0):
            sd = float(ref.speed(t))
            u_l = (1 - ratio) * sd                   # Roccon Eq. 28
            lhs = (ref.rho - rho_l) * sd             # d/dt [rho_v s + rho_l (L - s)]
            rhs = -rho_l * u_l                       # mass leaving through the outlet
            worst = max(worst, abs(lhs - rhs) / (rho_l * sd))
    out["R4"] = dict(rel=worst, pass_=bool(worst <= 1e-13))
    out["pass"] = bool(out["R1"]["pass"] and out["R2"]["pass_"] and out["R3"]["pass"] and out["R4"]["pass_"])
    return out


# ---------------------------------------------------------------------------------- gates
def thermal_exact(p, ref, res, met):
    d = res["planar_cutcell"]
    n = d["steps"]
    ex = dict(met["exact_checks"])
    ex["liquid_sensible_zero"] = d["liquid_nonzero"] is None
    ex["mass_with_outflow"] = bool(d["max_mass_closure"] <= 4 * n * p.Nx * U * float(ref.delta(T0)))
    return ex


def d2(p, ref, a, b, front_err):
    """Invariance of s, thermal state and regroupings between ratio b and ratio 1 (a)."""
    da, db = a["planar_cutcell"], b["planar_cutcell"]
    n = da["steps"]
    steps_a = [g["step"] for g in da["regroupings"]]
    steps_b = [g["step"] for g in db["regroupings"]]
    ds = float(np.max(np.abs(da["trace_front"] - db["trace_front"])))
    cap = p.rho_v * p.Cp_v * p.dx
    dT = max(float(np.max(np.abs(ra["E_row0"][0] - rb["E_row0"][0]))) / cap
             for ra, rb in zip(da["records"], db["records"]))
    dT = max(dT, float(np.max(np.abs(a["T"] - b["T"]))))
    bound_s = 4 * n * p.Nx * U * float(ref.delta(T0))
    bound_T = 4 * n * U * (p.T_wall - p.T_sat)
    same = steps_a == steps_b
    shifted = []
    if not same:
        sa, sb = set(steps_a), set(steps_b)
        shifted = [g for g in da["regroupings"] + db["regroupings"] if g["step"] in (sa ^ sb)]
    primary = bool(same and ds <= bound_s and dT <= bound_T)
    fallback = bool((not same) and ds <= 0.1 * front_err)
    return dict(same_regroup_steps=same, max_front_diff=ds, max_T_diff=dT, bound_s=bound_s, bound_T=bound_T,
                fallback_bound=0.1 * front_err, shifted_regroupings=shifted, primary=primary, fallback=fallback,
                pass_=bool(primary or fallback))



# ------------------------------------------------------- Amendment B (written after the Stage 1 stop)
def thermal_exact_B(p, ref, res, met):
    """T1' with the outlet latent outflow booked; the unbooked residuals move to met['unbooked']."""
    ex = thermal_exact(p, ref, res, met)
    d = res["planar_cutcell"]
    n = d["steps"]
    latent = p.rho_v * p.h_lv
    o_max = float(np.max(d["trace_outflow"]))
    X = d["energy_scale"] + latent * o_max
    met["unbooked"] = dict(energy=ex.pop("energy"), impulse=ex.pop("impulse"),
                           max_energy_residual=d["max_energy_residual"], max_impulse=d["max_impulse"])
    met["booked"] = dict(max_energy_residual_B=d["max_energy_residual_B"], max_impulse_B=d["max_impulse_B"],
                         bound=4 * n * U * X, outflow_final=float(d["trace_outflow"][-1]))
    ex["energy_B"] = bool(d["max_energy_residual_B"] <= 4 * n * U * X)
    ex["impulse_B"] = bool(d["max_impulse_B"] <= 4 * n * U * X)
    return ex


def d2_B(p, ref, a, b, front_err):
    """D2': the front compared after adding back the outlet outflow; T bound widened by 2 G0 max|ds|."""
    g = d2(p, ref, a, b, front_err)
    da, db = a["planar_cutcell"], b["planar_cutcell"]
    ds = db["trace_front"] - da["trace_front"]
    g["max_front_diff_plus_outflow"] = float(np.max(np.abs(ds + db["trace_outflow"])))
    G0 = p.rho_v * p.h_lv * float(ref.speed(T0)) / p.k_v
    g["G0"] = G0
    g["bound_T"] = g["bound_T"] + 2 * G0 * float(np.max(np.abs(ds)))
    g["primary"] = bool(g["same_regroup_steps"] and g["max_front_diff_plus_outflow"] <= g["bound_s"]
                        and g["max_T_diff"] <= g["bound_T"])
    g["pass_"] = bool(g["primary"] or g["fallback"])
    return g


def distortion(a, b):
    ra, rb = a["planar_cutcell"]["records"], b["planar_cutcell"]["records"]
    return float(max(abs(x["distortion"] - y["distortion"]) for x, y in zip(ra, rb)))


def main(cap, amendment="A"):
    exact_fn = thermal_exact_B if amendment == "B" else thermal_exact
    d2_fn = d2_B if amendment == "B" else d2
    out_path = OUT.with_name("milestone_20_stage1prime.json") if amendment == "B" else OUT
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("CPU ceiling reached")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance(), protocol=f"MILESTONE_20_PROTOCOL.md Amendment {amendment}, Stage 1{chr(8242) if amendment == 'B' else ''}",
                grids=GRIDS, ratios=list(RHO_L), cpu_ceiling=cap, ledger=[])

    def save():
        tmp = out_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
        os.replace(tmp, out_path)

    def ledger(item, t0):
        data["ledger"].append(dict(item=item, cpu_seconds=process_time() - t0))

    def strip(m):
        return {k: v for k, v in m.items() if k not in ("record_values",)}
    m19data = json.loads((Path(RESULTS) / "milestone_19.json").read_text())
    runs = {}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            # ---- A3.1: D1 first ----------------------------------------------------------
            tick = process_time()
            d1 = dict(grids={})
            rows1 = []
            for nx in GRIDS:
                p, ref, phi0, T0f, res = case(nx, 1.0)
                met = m19.metrics(p, ref, res)
                rows1.append(met)
                runs[(nx, 1.0)] = (p, ref, res, met)
                stored = next(r for r in m19data["refinement"] if r["nx"] == nx)
                mine = roundtrip({k: met[k] for k in D1_KEYS})
                diff = [k for k in D1_KEYS if mine[k] != stored[k]]
                g = dict(metric_mismatches=diff)
                if nx in (100, 141):
                    r2d = run_2d(p, phi0, T0=T0f, planar_cutcell=PlanarCutCellOptions(record_times=tuple(RECORDS)))
                    dd = r2d["planar_cutcell"]
                    g["arrays_bitwise"] = bool(np.array_equal(r2d["phi"], res["phi"]) and np.array_equal(r2d["T"], res["T"])
                                               and np.array_equal(dd["trace_front"], res["planar_cutcell"]["trace_front"])
                                               and np.array_equal(dd["trace_interface_flux"],
                                                                  res["planar_cutcell"]["trace_interface_flux"]))
                g["pass"] = bool(not diff and g.get("arrays_bitwise", True))
                met["exact_checks"] = exact_fn(p, ref, res, met)           # T8 (and B) added after the D1 comparison
                d1["grids"][str(nx)] = g
                data["D1"] = d1
                save()
                print("D1", nx, g, flush=True)
                if not g["pass"]:
                    raise RuntimeError(f"D1 failed at Nx = {nx}; stopping (A3.1)")
            d1["pass"] = True
            ledger("D1 (ratio 1, 5 grids, plus run_2d at 100 and 141)", tick)
            save()
            # ---- A3.2: reference qualification ----------------------------------------------
            tick = process_time()
            data["reference"] = qualify_reference()
            ledger("Reference qualification R1-R4", tick)
            save()
            print("reference", data["reference"]["pass"], flush=True)
            if not data["reference"]["pass"]:
                raise RuntimeError("Reference qualification failed; stopping (section 7.1)")
            # ---- A3.3: pilot -------------------------------------------------------------------
            tick = process_time()
            p = params(400, 1e-3, t_end=400 * m19.dt_for(400))
            ref = reference(p)
            phi0, T0f = m19.initial_state(p, ref)
            run(p, phi0, T0f, ref, ())
            rate = (process_time() - tick) / 400
            steps = sum(math.ceil(HORIZON / m19.dt_for(nx)) for nx in GRIDS)
            proj = 1.5 * rate * 2 * steps
            spent = process_time() - start
            data["pilot"] = dict(cpu_per_step_N400=rate, projection=proj, spent=spent, suite_reserve=110.0, cap=cap)
            ledger("Pilot (400 steps, N = 400, r = 1e-3)", tick)
            save()
            if spent + proj + 110.0 > cap:
                raise TimeoutError("Pilot projection exceeds the Stage 1 ceiling; stopping before r < 1 runs (A3.3)")
            # ---- A3.4: r = 0.1 and 1e-3 ------------------------------------------------------------
            rows = {1.0: rows1}
            data["runs"] = {"1.0": [strip(m) for m in rows1]}
            data["D2"], data["D3"] = {}, {}
            for ratio in (0.1, 1e-3):
                tick = process_time()
                rows[ratio] = []
                for nx in GRIDS:
                    p, ref, phi0, T0f, res = case(nx, ratio)
                    met = m19.metrics(p, ref, res)
                    met["exact_checks"] = exact_fn(p, ref, res, met)
                    met["far_phi_max"] = max(r["far_phi"] for r in res["planar_cutcell"]["records"])
                    d = res["planar_cutcell"]
                    met["u_max"], met["u_vapour_tail_max"] = d["u_max"], d["u_vapour_tail_max"]
                    met["outlet_phase_outflow"] = d["outlet_phase_outflow"]
                    met["distortion_max"] = max(r["distortion"] for r in d["records"])
                    met["phi_range"] = [min(r["phi_min"] for r in d["records"]), max(r["phi_max"] for r in d["records"])]
                    met["half_height_offset_max"] = max(abs(r["half_height"] - r["front"]) for r in d["records"]
                                                        if r["half_height"] is not None)
                    base = runs[(nx, 1.0)]
                    gate = d2_fn(p, ref, base[2], res, met["front"])
                    dD = distortion(base[2], res)
                    rows[ratio].append(met)
                    runs[(nx, ratio)] = (p, ref, None, met)
                    data["runs"][str(ratio)] = [strip(m) for m in rows[ratio]]
                    data["D2"].setdefault(str(ratio), {})[str(nx)] = gate
                    data["D3"].setdefault(str(ratio), {})[str(nx)] = dict(delta_D=dD, bound=d["u_max"] / p.gamma,
                                                                          D3a=bool(dD <= d["u_max"] / p.gamma))
                    save()
                    ok = all(met["exact_checks"].values())
                    print("run", ratio, nx, "exact", ok, "D2", gate["pass_"], "dD", dD, flush=True)
                    if not ok:
                        raise RuntimeError(f"Exact check failed at r = {ratio}, Nx = {nx}; stopping (section 7.3)")
                    if not gate["pass_"]:
                        raise RuntimeError(f"D2 failed at r = {ratio}, Nx = {nx}; stopping (section 7.5)")
                ledger(f"Gate runs r = {ratio}", tick)
        data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message)[:120]}" for w in caught}))
        # ---- scoring --------------------------------------------------------------------------
        data["scores"] = {str(r): m19.score(rows[r]) for r in rows}
        d3 = data["D3"]
        for nx in GRIDS:
            a, b = d3["0.1"][str(nx)]["delta_D"], d3["0.001"][str(nx)]["delta_D"]
            if a > 1e-9 and b > 1e-9:
                lin = dict(ratio=b / a, pass_=bool(0.89 <= b / a <= 1.39))
            else:
                lin = dict(ratio=None, pass_=bool(a <= 1e-9 and b <= 1e-9))
            d3.setdefault("D3b", {})[str(nx)] = lin
        d3["D3c"] = {}
        for r in ("0.1", "0.001"):
            f400, f200 = d3[r]["400"]["delta_D"], d3[r]["200"]["delta_D"]
            d3["D3c"][r] = dict(ratio=f400 / f200 if f200 else None,
                                pass_=bool(f200 and 0.5 <= f400 / f200 <= 2.0))
        exact_all = all(all(m["exact_checks"].values()) for r in rows for m in rows[r])
        acc_all = all(v["consistent"] and v["order_ok"] for r in data["scores"]
                      for k, v in data["scores"][r].items() if k in m19.FLOORS)
        d2_all = all(g["pass_"] for r in data["D2"].values() for g in r.values())
        d3_all = (all(v["D3a"] for r in ("0.1", "0.001") for v in d3[r].values())
                  and all(v["pass_"] for v in d3["D3b"].values()) and all(v["pass_"] for v in d3["D3c"].values()))
        data["gate_summary"] = dict(D1=data["D1"]["pass"], reference=data["reference"]["pass"], exact=exact_all,
                                    accuracy=acc_all, D2=d2_all, D3=d3_all)
        data["decision_runs"] = "PASS" if all(data["gate_summary"].values()) else "FAIL"
    except (TimeoutError, RuntimeError) as exc:
        data["stopped"] = str(exc)
        data["decision_runs"] = "STOPPED"
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["cpu_seconds"] = process_time() - start
        save()
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpu-cap", type=float, required=True)
    ap.add_argument("--amendment", choices=("A", "B", "C", "D", "E"), default="A")
    a = ap.parse_args()
    if a.amendment in ("C", "D", "E"):          # Stage 2 (Amendments C, D and E) lives in m20_stage2.py
        from .m20_stage2 import main as main_c
        d = main_c(a.cpu_cap, a.amendment)
    else:
        d = main(a.cpu_cap, a.amendment)
    print(json.dumps({k: d.get(k) for k in ("D1", "pilot", "gate_summary", "decision_runs", "stopped", "cpu_seconds",
                                            "warnings")}, indent=1, default=str))
