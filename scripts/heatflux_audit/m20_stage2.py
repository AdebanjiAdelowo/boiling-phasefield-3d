"""M20 Stage 2 under Amendment C: open-outlet momentum projection with the discrete continuity source.

    .venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap 1600 --amendment C

Gates per MILESTONE_20_PROTOCOL.md, Amendment C (execution order C7):

1. P6 (golden test and blob hashes, committed before any Stage 2 code; re-checked here).
2. P1, P2, P3', P4', P5 on `src.open_projection` (stand-alone).
3. C3 static interface, r = 1e-3, 3 grids x 2 normals (SI1-SI3).
4. Pilot (400 steps, N = 400, r = 1e-3) and budget check.
5. Ratio-1 base runs (Stage 1 harness, 5 grids; needed by D2', D3 and P10), then P10 at N = 200.
6. Coupled runs per ratio and grid: Stage 2 legacy (primary), Stage 2 bounded (counterfactual),
   Stage 1' legacy (needed by S1). Gates T1', T2-T8, P7', P8', C5, D2', S1, C4a-C4c per run.
7. Scoring: T9-T12, P9', D3a-D3c. The suite runs outside this harness.

The step loop is `m20.run` (the M19 route plus advection of phi) with the prescribed velocity
replaced by the projected one: after the phase update of a step, S_M = -(rho^{n+1} - rho^n)/dt is
projected (C1), and u = w / rho_f advects phi in the next step. Audit harness only.
"""
import importlib.util
import json
import math
import os
import signal
import subprocess
import warnings
from pathlib import Path
from time import process_time

import numpy as np

from . import m19, m20
from ._common import RESULTS, ROOT, provenance
from src import open_projection as opj
from src.cutcell_stefan import source_kernel
from src.stefan1d import phase_rhs_1d
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS) / "milestone_20_stage2.json"
U = 2.0 ** -53
T0, GRIDS, HORIZON, RECORDS = m20.T0, m20.GRIDS, m20.HORIZON, m20.RECORDS
STATIC_GRIDS = (100, 200, 400)
NORMALS = ("legacy", "bounded")
SI_FLOOR = 1e-12            # m/s, C3
C5_BOUND = 1e-4
P9_FLOOR = 1e-9             # m
SUITE_RESERVE = 200.0


class GateStop(RuntimeError):
    pass


class Diverged(GateStop):
    """The projected source became non-finite or exceeded 1e30 (recorded as a gate failure, not a crash)."""


# ------------------------------------------------------------------------------ P-series stand-alone
def _tau(kappa, div_star, source):
    return 4 * U * kappa * (float(np.max(np.abs(div_star))) + float(np.max(np.abs(source))))


def p1():
    rng = np.random.default_rng(2001)
    out = {}
    shapes = [(n, n, 1.0 / n, 1.0 / n) for n in (32, 64, 128, 256)]
    q = m20.params(400, 1e-3)
    shapes.append((q.Ny, q.Nx, q.dx, q.dy))
    for ny, nx, dx, dy in shapes:
        psi = rng.standard_normal((ny, nx))
        kappa = opj.condition_number(nx, ny, dx, dy)
        err = float(np.max(np.abs(opj.solve(opj.apply_laplacian(psi, dx, dy), dx, dy) - psi)))
        bound = 4 * U * kappa * float(np.max(np.abs(psi)))
        out[f"{ny}x{nx}"] = dict(kappa=kappa, error=err, bound=bound, pass_=bool(err <= bound))
    out["pass"] = all(v["pass_"] for v in out.values())
    return out


def p2():
    ns = (32, 64, 128, 256)
    errs = []
    for n in ns:
        h = 1.0 / n
        c = (np.arange(n) + 0.5) * h
        X, Y = np.meshgrid(c, c)
        exact = np.cos(np.pi * X / 2) * (1 + 0.3 * np.sin(2 * np.pi * Y))
        lap = (-(np.pi / 2) ** 2 * exact
               + np.cos(np.pi * X / 2) * 0.3 * (-(2 * np.pi) ** 2) * np.sin(2 * np.pi * Y))
        errs.append(float(np.max(np.abs(opj.solve(lap, h, h) - exact))))
    h = 1.0 / np.array(ns)
    e = np.array(errs)
    bound = 2 * e[-1] * (h / h[-1]) ** 2 + 1e-12
    order = float(np.polyfit(np.log(h), np.log(e), 1)[0])
    return dict(N=list(ns), errors=errs, bounds=bound.tolist(), order=order,
                pass_=bool(np.all(e <= bound) and 1.8 <= order <= 2.2))


def _kernel_source(p, ratio, lateral):
    """Momentum-scaled logistic-kernel source at the t0 state (P3'(a)) or laterally modulated (P3'(b))."""
    ref = m20.reference(p)
    phi0, _ = m19.initial_state(p, ref)
    w = phi0 * (1 - phi0)
    sdot = float(ref.speed(T0))
    s = (p.rho_l - p.rho_v) * sdot * w / (p.dx * w.sum(axis=1, keepdims=True))
    if lateral:
        y = (np.arange(p.Ny) + 0.5) * p.dy
        s = s * (1 + 0.5 * np.cos(2 * np.pi * y / p.Ly))[:, None]
    return s


def p3_p4_p5():
    rng = np.random.default_rng(2003)
    out = {}
    for nx in GRIDS:
        p = m20.params(nx, 1e-3)
        kappa = opj.condition_number(p.Nx, p.Ny, p.dx, p.dy)
        for lateral in (False, True):
            S = _kernel_source(p, 1e-3, lateral)
            for star in ("zero", "random"):
                wx_s = np.zeros((p.Ny, p.Nx + 1))
                wy_s = np.zeros((p.Ny, p.Nx))
                if star == "random":
                    wx_s[:, 1:] = float(np.max(np.abs(S))) * p.dx * rng.standard_normal((p.Ny, p.Nx))
                    wy_s[:] = float(np.max(np.abs(S))) * p.dx * rng.standard_normal((p.Ny, p.Nx))
                div_star = opj.divergence(wx_s, wy_s, p.dx, p.dy)
                wx, wy, _ = opj.project(wx_s, wy_s, S, p.dx, p.dy)
                tau = _tau(kappa, div_star, S)
                r3 = float(np.max(np.abs(opj.divergence(wx, wy, p.dx, p.dy) - S)))
                r4 = abs(float(np.sum(wx[:, -1]) * p.dy) - float(np.sum(S) * p.dx * p.dy))
                key = f"{nx}/{'b' if lateral else 'a'}/{star}"
                out[key] = dict(kappa=kappa, tau=tau, P3=r3, P3_pass=bool(r3 <= tau),
                                P4=r4, P4_bound=tau * p.Lx * p.Ly, P4_pass=bool(r4 <= tau * p.Lx * p.Ly),
                                P5_wall_zero=bool(np.all(wx[:, 0] == 0.0)))
    out["P3_pass"] = all(v["P3_pass"] for v in out.values())
    out["P4_pass"] = all(v["P4_pass"] for k, v in out.items() if isinstance(v, dict))
    out["P5_pass"] = all(v["P5_wall_zero"] for k, v in out.items() if isinstance(v, dict))
    return out


def p6():
    blobs = {}
    spec = importlib.util.spec_from_file_location("golden", Path(ROOT) / "tests" / "test_m20_stage2_golden.py")
    golden = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(golden)
    for path, want in golden.BLOBS.items():
        got = subprocess.check_output(["git", "hash-object", path], cwd=ROOT, text=True).strip()
        blobs[path] = dict(blob=got, pass_=got == want)
    outs = golden._outputs()
    gold = {k: dict(digest=outs[k], pass_=outs[k] == v) for k, v in golden.GOLDEN.items()}
    return dict(blobs=blobs, golden=gold,
                pass_=all(v["pass_"] for v in blobs.values()) and all(v["pass_"] for v in gold.values()))


# ------------------------------------------------------------------------------------ the step loop
def run_c(p, phi0, T0f, ref, record_times, phase_normal="legacy", static=False, gated=True, scheme="C"):
    """m20.run with the projected velocity of Amendment C1 (scheme="C") or Amendment D1 (scheme="D").

    D1: A' = phase_rhs_1d for every row, S_D = (1 - r) A', project D u = S_D in the same step, then
    advect phi with that u (Stage 1 face fluxes) and run the thermal update.

    static=True is the C3 case: no phase source, no thermal update, u^0 = 0.
    gated=True raises GateStop at the first P7' or P8' violation (C8)."""
    ratio = p.rho_v / p.rho_l
    ny, nx = phi0.shape
    dx, dy, dt = p.dx, p.dy, p.dt
    latent = p.rho_v * p.h_lv
    cap = (p.rho_v * p.Cp_v, p.rho_l * p.Cp_l)
    op = TwoSidedStefan1D(nx, dx, (p.k_v, p.k_l), cap, latent)
    gamma = p.gamma
    walls = (p.T_wall - p.T_sat, 0.0)
    kappa = opj.condition_number(nx, ny, dx, dy)
    drho = p.rho_v - p.rho_l

    phi = phi0.copy()
    s = dx * phi.sum(axis=1)
    E = np.zeros((ny, 2, nx))
    E[:, 0, :] = cap[0] * dx * (T0f - p.T_sat)
    faces = dx * np.arange(nx + 1)
    centres = (np.arange(nx) + 0.5) * dx
    E0, s0, m0 = E.copy(), s.copy(), phi.sum(axis=1).copy()
    rho_now = p.rho_l + drho * phi
    M0 = dx * rho_now.sum(axis=1)

    n_steps = int(round(p.t_end / dt))
    record = {int(round(t / dt)): float(t) for t in record_times}
    wall_heat = np.zeros(ny)
    impulse = np.zeros(ny)
    injected = np.zeros(ny)
    outflow = np.zeros(ny)
    mass_out = np.zeros(ny)
    vol_out = np.zeros(ny)
    tmin, tmax = float((T0f - p.T_sat).min()), float((T0f - p.T_sat).max())
    reversals, regroup, records = [], [], []
    j_prev = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
    trace_q = np.empty(n_steps)
    trace_s = np.empty(n_steps + 1)
    trace_s[0] = s[0]
    trace_out = np.zeros(n_steps + 1)
    trace_V = np.zeros(n_steps + 1)
    trace_uout = np.zeros(n_steps)
    speeds = (1.0 - ratio) * ref.speed(T0 + np.arange(n_steps) * dt)      # exact U(t^n), for D3 and reporting
    liquid_nonzero = None
    u_tail = 0.0
    max_energy = max_mass = max_impulse = 0.0
    max_energy_B = max_impulse_B = 0.0
    p7 = dict(max_ratio=0.0, max_residual=0.0)
    p8 = dict(step_max_ratio=0.0, ledger_max_ratio=0.0, ledger_max=0.0)
    tau_sum = 0.0
    e3 = dict(max_L=0.0, integral_L=0.0, max_C=0.0)
    static_peak = dict(u_vapour=0.0, u_liquid=0.0, w_vapour=0.0, w_liquid=0.0)

    u = np.zeros((ny, nx + 1))
    if scheme == "C" and not static and speeds[0] != 0.0:     # C1 lag: u^0 is the A1 profile at t0
        for r in range(ny):
            w = source_kernel(phi[r], "logistic")
            u[r] = speeds[0] * (np.concatenate(([0.0], np.cumsum(w))) / w.sum())
    wx = np.zeros((ny, nx + 1))
    zx, zy = np.zeros((ny, nx + 1)), np.zeros((ny, nx))
    for step in range(n_steps):
        phi_old = phi.copy()
        s_old = s.copy()
        if scheme in ("D", "E"):                               # D1/E1 steps 1-2: A', source, same-step projection
            A = np.empty((ny, nx))
            MD = np.zeros((ny, nx))
            sd = np.zeros(ny)
            for r in range(ny):
                if static:
                    mdot_vol = np.zeros(nx)
                else:
                    pre = op.advance(E[r], s[r], s[r], dt, walls)
                    sd[r] = (pre.interface_flux[0] - pre.interface_flux[1]) / latent
                    w = source_kernel(phi[r], "logistic")
                    mdot_vol = p.rho_v * sd[r] * w / (dx * w.sum())
                A[r] = phase_rhs_1d(phi[r], mdot_vol, gamma, p, phase_normal)
                MD[r] = mdot_vol
            if scheme == "D":
                S = (1.0 - ratio) * A
            else:                                              # E1: source-only volume constraint S_V
                S = (1.0 / p.rho_v - 1.0 / p.rho_l) * MD
                Cac = A - MD / p.rho_v                         # Allen-Cahn part of A'
                normC = float(np.max(np.abs(Cac)))
                e3["max_C"] = max(e3["max_C"], normC)
            normS = float(np.max(np.abs(S)))
            if not np.isfinite(normS) or normS > 1e30:
                raise Diverged(f"projection source diverged at step {step} (t - t0 = {(step + 1) * dt:.6g} s), "
                               f"max|S_{scheme}| = {normS:.3g}")
            wx, wy, _ = opj.project(zx, zy, S, dx, dy)
            u = wx
            rho_f = opj.face_density_x(rho_now)
        for r in range(ny):
            if scheme in ("D", "E"):
                sdot = sd[r]
                rhs = A[r]
            else:
                if static:
                    mdot_vol = np.zeros(nx)
                    sdot = 0.0
                else:
                    pre = op.advance(E[r], s[r], s[r], dt, walls)
                    sdot = (pre.interface_flux[0] - pre.interface_flux[1]) / latent
                    w = source_kernel(phi[r], "logistic")
                    mdot_vol = p.rho_v * sdot * w / (dx * w.sum())
                rhs = phase_rhs_1d(phi[r], mdot_vol, gamma, p, phase_normal)
            uf = u[r]
            if np.any(uf):                                     # r = 1: never taken, as in m20.run
                F = np.empty(nx + 1)
                F[0] = 0.0
                F[1:-1] = 0.5 * (phi[r][:-1] + phi[r][1:]) * uf[1:-1]
                F[-1] = phi[r][-1] * uf[-1]
                rhs = rhs - (F[1:] - F[:-1]) / dx
                outflow[r] += dt * F[-1]
                if r == 0:
                    tail = (faces < s[0] - 6 * p.eps)
                    if tail.any():
                        u_tail = max(u_tail, float(np.max(np.abs(uf[tail]))))
            phi[r] = phi[r] + dt * rhs
            s_new = dx * phi[r].sum()
            if not static:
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
        rho_new = p.rho_l + drho * phi
        S_M = -(rho_new - rho_now) / dt
        if scheme == "C":
            # ---- projection (C1) ----
            S = S_M
            normS = float(np.max(np.abs(S)))
            if not np.isfinite(normS) or normS > 1e30:
                raise Diverged(f"projection source diverged at step {step} (t - t0 = {(step + 1) * dt:.6g} s), "
                               f"max|S_M| = {normS:.3g}")
            wx, wy, _ = opj.project(zx, zy, S, dx, dy)
            u = wx / opj.face_density_x(rho_new)
            mflux = wx[:, -1]
        else:
            mflux = rho_f[:, -1] * u[:, -1]                      # (rho_f u)_out with rho_f at time n
        rho_now = rho_new
        # P7'/P7'', P8'/P8''
        tau = 4 * U * kappa * normS
        res7 = float(np.max(np.abs(opj.divergence(wx, wy, dx, dy) - S)))
        r7 = 0.0 if res7 == 0.0 else (np.inf if tau == 0.0 else res7 / tau)
        p7["max_ratio"] = max(p7["max_ratio"], r7)
        p7["max_residual"] = max(p7["max_residual"], res7)
        step_res = np.abs(mflux - (p.rho_l - p.rho_v) * (s - s_old) / dt)
        c_round = (p.rho_l - p.rho_v) * 4 * nx * U * normC * p.Lx if scheme == "E" else 0.0
        if scheme == "C":
            sb = tau * p.Lx
        else:
            sb = p.rho_l * tau * p.Lx + 4 * nx * U * p.rho_l * p.Lx / dt + c_round
        r8 = 0.0 if not np.any(step_res) else (np.inf if sb == 0.0 else float(np.max(step_res)) / sb)
        p8["step_max_ratio"] = max(p8["step_max_ratio"], r8)
        mass_out += dt * mflux
        vol_out += dt * u[:, -1]
        ledger = np.abs(dx * rho_new.sum(axis=1) - M0 + mass_out)
        tau_sum += dt * (p.rho_l * tau * p.Lx + c_round)
        lb = 4 * (step + 1) * nx * U * p.rho_l * p.Lx
        if scheme in ("D", "E"):
            lb += tau_sum
        if scheme == "E":                                      # E3: local continuity residual, row 0
            Fm = rho_f[0] * u[0]
            Rloc = -S_M[0] + (Fm[1:] - Fm[:-1]) / dx
            Lnow = 0.5 * float(np.sum(np.abs(Rloc)) * dx)
            e3["max_L"] = max(e3["max_L"], Lnow)
            e3["integral_L"] += dt * Lnow
        p8["ledger_max"] = max(p8["ledger_max"], float(np.max(ledger)))
        p8["ledger_max_ratio"] = max(p8["ledger_max_ratio"], float(np.max(ledger)) / lb)
        if gated and not static and (r7 > 1.0 or r8 > 1.0 or p8["ledger_max_ratio"] > 1.0):
            raise GateStop(f"P7/P8 ({scheme}) violated at step {step}: P7 ratio {r7:.3g}, P8 step ratio {r8:.3g}, "
                           f"ledger ratio {p8['ledger_max_ratio']:.3g} (C8)")
        trace_V[step + 1] = vol_out[0]
        trace_uout[step] = u[0, -1]
        if static:
            vap = faces < s[0]
            wfield = wx if scheme == "C" else rho_f * u
            static_peak["u_vapour"] = max(static_peak["u_vapour"], float(np.max(np.abs(u[:, vap]), initial=0.0)))
            static_peak["u_liquid"] = max(static_peak["u_liquid"], float(np.max(np.abs(u[:, ~vap]), initial=0.0)))
            static_peak["w_vapour"] = max(static_peak["w_vapour"], float(np.max(np.abs(wfield[:, vap]), initial=0.0)))
            static_peak["w_liquid"] = max(static_peak["w_liquid"], float(np.max(np.abs(wfield[:, ~vap]), initial=0.0)))
        # ---- bookkeeping as m20.run ----
        trace_s[step + 1] = s[0]
        if liquid_nonzero is None and np.any(E[:, 1, :] != 0):
            liquid_nonzero = dict(step=step, max_abs=float(np.max(np.abs(E[:, 1, :]))))
        j_now = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
        if j_now != j_prev:
            uu = s[0] / dx
            regroup.append(dict(step=step, time=(step + 1) * dt, front=float(s[0]),
                                face_distance=float(abs(uu - round(uu))), groups_before=list(j_prev),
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
            half = None if i is None else float(centres[i] + dx * (phi[0, i] - 0.5) / (phi[0, i] - phi[0, i + 1]))
            far = centres >= s[0] + 20 * p.eps
            den = abs(float(np.sum(S[0]) * dx))
            num = abs(float(np.sum(S[0][far]) * dx))
            vap = faces < s[0]
            records.append(dict(time=(step + 1) * dt, requested=record[step + 1], front=float(s[0]), half_height=half,
                                crossings=crossings,
                                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                                wall_heat=float(wall_heat[0]), latent=float(latent * (s[0] - s0[0])),
                                sensible=float(E[0].sum() - E0[0].sum()), tmin=tmin, tmax=tmax,
                                distortion=float(np.max(np.abs(phi[0] - m20.logistic_averages(p, float(s[0]))))),
                                phi_min=float(phi.min()), phi_max=float(phi.max()),
                                far_phi=float(np.max(phi[0][far], initial=0.0)),
                                far_source_ratio=(num / den) if den > 0 else (0.0 if num == 0 else np.inf),
                                far_source_ratio_SM=_far_ratio(S_M[0], far, dx),
                                L=(Lnow if scheme == "E" else None),
                                L_rel=((Lnow / ((p.rho_l - p.rho_v) * float(ref.speed(T0 + (step + 1) * dt))))
                                       if scheme == "E" and p.rho_l != p.rho_v else None),
                                V=float(vol_out[0]), u_out=float(u[0, -1]),
                                u_vapour_now=float(np.max(np.abs(u[0][vap]), initial=0.0)),
                                u_liquid_now=float(np.max(np.abs(u[0][~vap]), initial=0.0)),
                                E_row0=E[0].copy()))
    T = p.T_sat + E[:, 0, :] / (cap[0] * dx)
    diag = dict(steps=n_steps, gamma=gamma, records=records, regroupings=regroup, reversals=reversals,
                temperature_min_superheat=tmin, temperature_max_superheat=tmax,
                max_energy_residual=max_energy, max_mass_closure=max_mass, max_impulse=max_impulse,
                energy_scale=float(np.max(np.abs(E0.sum(axis=(1, 2)) + latent * s0)) + np.max(np.abs(wall_heat))),
                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                trace_interface_flux=trace_q, trace_front=trace_s, initial_front=float(s0[0]),
                liquid_nonzero=liquid_nonzero, outlet_phase_outflow=float(outflow[0]),
                u_max=float(np.max(speeds)), u_vapour_tail_max=u_tail,
                max_energy_residual_B=max_energy_B, max_impulse_B=max_impulse_B, trace_outflow=trace_out,
                trace_V=trace_V, trace_u_out=trace_uout, P7=p7, P8=p8, kappa=kappa, static_peak=static_peak,
                w_final_zero=bool(not np.any(wx)), E3=e3)
    return dict(phi=phi, T=T, planar_cutcell=diag)


def _far_ratio(src, far, dx):
    den = abs(float(np.sum(src) * dx))
    num = abs(float(np.sum(src[far]) * dx))
    return (num / den) if den > 0 else (0.0 if num == 0 else float("inf"))


def setup(nx, ratio, t_end=HORIZON):
    p = m20.params(nx, ratio, t_end)
    ref = m20.reference(p)
    phi0, T0f = m19.initial_state(p, ref)
    return p, ref, phi0, T0f


# ------------------------------------------------------------------------------------ gates
def p9_error(p, ref, res):
    ratio = p.rho_v / p.rho_l
    s_ex0 = float(ref.delta(T0))
    return max(abs(r["V"] - (1 - ratio) * (float(ref.delta(T0 + r["time"])) - s_ex0))
               for r in res["planar_cutcell"]["records"])


def u_out_pointwise(p, ref, res):
    d = res["planar_cutcell"]
    n = d["steps"]
    ex = (1 - p.rho_v / p.rho_l) * ref.speed(T0 + np.arange(n) * p.dt)
    rel = np.abs(d["trace_u_out"] - ex) / ex
    return dict(max_rel=float(rel.max()), rms_rel=float(np.sqrt(np.mean(rel ** 2))),
                max_rel_after_first_step=float(rel[1:].max()))


def s1_gate(p, ref, stage1, stage2, front_err):
    """S1 with the B2 rule: fronts compared after adding back each run's outlet phase outflow."""
    g = m20.d2(p, ref, stage1, stage2, front_err)
    a, b = stage1["planar_cutcell"], stage2["planar_cutcell"]
    ds = b["trace_front"] - a["trace_front"]
    g["max_front_diff_plus_outflow"] = float(np.max(np.abs(ds + b["trace_outflow"] - a["trace_outflow"])))
    G0 = p.rho_v * p.h_lv * float(ref.speed(T0)) / p.k_v
    g["G0"] = G0
    g["bound_T"] = g["bound_T"] + 2 * G0 * float(np.max(np.abs(ds)))
    g["primary"] = bool(g["same_regroup_steps"] and g["max_front_diff_plus_outflow"] <= g["bound_s"]
                        and g["max_T_diff"] <= g["bound_T"])
    g["pass_"] = bool(g["primary"] or g["fallback"])
    return g


def score_one(rows, key, floor):
    rows = sorted(rows, key=lambda r: -r["dx"])
    h = np.array([r["dx"] for r in rows])
    e = np.array([r[key] for r in rows])
    bound = 2 * e[-1] * (h / h[-1]) ** 2 + floor
    all_floor = bool(np.all(e <= floor))
    ft = None if all_floor else m19.fit(h, e)
    return dict(errors=e.tolist(), bounds=bound.tolist(), consistent=bool(np.all(e <= bound)), fit=ft,
                order_ok=bool(all_floor or m19.ORDER_WINDOW[0] <= ft["order"] <= m19.ORDER_WINDOW[1]),
                floor=floor, passes_by_floor=all_floor)


def static_case(nx, normal, scheme="C"):
    p, ref, phi0, T0f = setup(nx, 1e-3)
    try:
        with np.errstate(all="ignore"):
            res = run_c(p, phi0, T0f, ref, RECORDS, normal, static=True, gated=False, scheme=scheme)
    except (Diverged, ValueError, FloatingPointError) as exc:
        return dict(nx=nx, dx=p.dx, normal=normal, peak_u=float("inf"), peak_w=float("inf"), diverged=str(exc))
    d = res["planar_cutcell"]
    pk = d["static_peak"]
    return dict(nx=nx, dx=p.dx, normal=normal, peak_u=max(pk["u_vapour"], pk["u_liquid"]),
                peak_w=max(pk["w_vapour"], pk["w_liquid"]), split=pk,
                history=[dict(t=r["requested"], u_vapour=r["u_vapour_now"], u_liquid=r["u_liquid_now"],
                              front=r["front"], far_phi=r["far_phi"]) for r in d["records"]],
                front_drift=float(np.max(np.abs(d["trace_front"] - d["trace_front"][0]))))


# ------------------------------------------------------------------------------------ main
def main(cap, scheme="C"):
    out_path = OUT if scheme == "C" else OUT.with_name(f"milestone_20_stage2_{scheme}.json")
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("CPU ceiling reached")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance(), protocol=f"MILESTONE_20_PROTOCOL.md Amendment {scheme}, Stage 2", scheme=scheme,
                grids=GRIDS, ratios=[0.1, 1e-3], normals=NORMALS, cpu_ceiling=cap, ledger=[])

    def save():
        tmp = out_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
        os.replace(tmp, out_path)

    def ledger(item, t0):
        data["ledger"].append(dict(item=item, cpu_seconds=process_time() - t0))
        save()

    def strip(m):
        return {k: v for k, v in m.items() if k not in ("record_values",)}
    m19data = json.loads((Path(RESULTS) / "milestone_19.json").read_text())
    s1p = json.loads((Path(RESULTS) / "milestone_20_stage1prime.json").read_text())
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            # ---- C7.1-2: P-series stand-alone ---------------------------------------------------
            tick = process_time()
            P = dict(P6=p6(), P1=p1(), P2=p2())
            P["P345"] = p3_p4_p5()
            P["pass"] = bool(P["P6"]["pass_"] and P["P1"]["pass"] and P["P2"]["pass_"] and P["P345"]["P3_pass"]
                             and P["P345"]["P4_pass"] and P["P345"]["P5_pass"])
            data["P_standalone"] = P
            ledger("P1-P6 stand-alone", tick)
            print("P-series", P["pass"], flush=True)
            if not P["pass"]:
                raise GateStop("Stand-alone projection gate failed; no coupled run (section 7.4)")
            # ---- C7.3: static interface -----------------------------------------------------------
            tick = process_time()
            U_min = (1 - 1e-3) * float(m20.reference(m20.params(100, 1e-3)).speed(T0 + HORIZON))
            st = {normal: {} for normal in NORMALS}
            for nx in STATIC_GRIDS:
                for normal in NORMALS:
                    st[normal][str(nx)] = static_case(nx, normal, scheme)
                    data["C3"] = dict(U_min=U_min, bound=1e-2 * U_min, runs=st)
                    save()
                    print("static", nx, normal, st[normal][str(nx)]["peak_u"], flush=True)
            si1 = {f"{n}/{nx}": dict(peak=v["peak_u"], pass_=bool(v["peak_u"] <= 1e-2 * U_min))
                   for n in NORMALS for nx, v in st[n].items()}
            si2 = {}
            for n in NORMALS:
                pk = [st[n][str(nx)]["peak_u"] for nx in STATIC_GRIDS]
                hh = [st[n][str(nx)]["dx"] for nx in STATIC_GRIDS]
                all_floor = all(x <= SI_FLOOR for x in pk)
                finite = all(math.isfinite(x) for x in pk)
                order = (None if all_floor or not finite or min(pk) <= 0
                         else float(np.polyfit(np.log(hh), np.log(pk), 1)[0]))
                si2[n] = dict(peaks=pk, order=order, passes_by_floor=all_floor,
                              pass_=bool(all_floor or (finite and pk[-1] <= pk[0])))
            si3 = {}
            for nx in STATIC_GRIDS:
                a, b = st["legacy"][str(nx)]["peak_u"], st["bounded"][str(nx)]["peak_u"]
                both_floor = a <= SI_FLOOR and b <= SI_FLOOR
                ratio_ab = (b / a) if a > 0 else None
                si3[str(nx)] = dict(legacy=a, bounded=b, ratio=ratio_ab, both_below_floor=both_floor,
                                    pass_=bool(both_floor or (ratio_ab is not None and 0.5 <= ratio_ab <= 2.0)))
            data["C3"].update(SI1=si1, SI2=si2, SI3=si3,
                              pass_=bool(all(v["pass_"] for v in si1.values()) and all(v["pass_"] for v in si2.values())
                                         and all(v["pass_"] for v in si3.values())))
            if scheme == "E":                                   # E2: static velocity must be identically zero
                nonzero = {f"{n}/{nx}": v["peak_u"] for n in NORMALS for nx, v in st[n].items() if v["peak_u"] != 0.0}
                data["C3"]["E_identically_zero"] = not nonzero
                if nonzero:
                    ledger("C3 static interface (3 grids x 2 normals)", tick)
                    raise GateStop(f"E2: nonzero static velocity (harness defect): {nonzero}")
            ledger("C3 static interface (3 grids x 2 normals)", tick)
            print("C3", data["C3"]["pass_"], flush=True)
            if not data["C3"]["pass_"]:
                raise GateStop("Static-interface gate failed; no coupled run (C3)")
            # ---- C7.4: pilot ---------------------------------------------------------------------
            tick = process_time()
            rates = {}
            p, ref, phi0, T0f = setup(400, 1e-3, t_end=400 * m19.dt_for(400))
            for normal in NORMALS:
                t1 = process_time()
                run_c(p, phi0, T0f, ref, (), normal, scheme=scheme)
                rates[normal] = (process_time() - t1) / 400
            t1 = process_time()
            m20.run(p, phi0, T0f, ref, ())
            rates["stage1"] = (process_time() - t1) / 400
            steps = {nx: math.ceil(HORIZON / m19.dt_for(nx)) for nx in GRIDS}
            total = sum(steps.values())
            work = (rates["legacy"] * steps[200]                                   # P10
                    + rates["stage1"] * total                                       # ratio-1 base runs
                    + 2 * (rates["legacy"] + rates["bounded"] + rates["stage1"]) * total)
            proj = 1.5 * work
            spent = process_time() - start
            data["pilot"] = dict(cpu_per_step_N400=rates, projection=proj, spent=spent, suite_reserve=SUITE_RESERVE,
                                 cap=cap)
            ledger("Pilot (400 steps, N = 400, r = 1e-3; both normals and Stage 1')", tick)
            if spent + proj + SUITE_RESERVE > cap:
                raise TimeoutError("Pilot projection exceeds the ceiling; stopping before coupled runs (C9)")
            # ---- C7.5: ratio-1 base runs and P10 ---------------------------------------------------
            tick = process_time()
            base = {}
            data["base_ratio1"] = {}
            for nx in GRIDS:
                p, ref, phi0, T0f = setup(nx, 1.0)
                res = m20.run(p, phi0, T0f, ref, RECORDS)
                met = m19.metrics(p, ref, res)
                stored = next(r for r in m19data["refinement"] if r["nx"] == nx)
                mine = m20.roundtrip({k: met[k] for k in m20.D1_KEYS})
                diff = [k for k in m20.D1_KEYS if mine[k] != stored[k]]
                base[nx] = (p, ref, res, met)
                data["base_ratio1"][str(nx)] = dict(m19_metric_mismatches=diff)
                save()
                if diff:
                    raise GateStop(f"Ratio-1 base run does not reproduce M19 at Nx = {nx}: {diff}")
            ledger("Ratio-1 base runs (Stage 1 harness, 5 grids)", tick)
            tick = process_time()
            p, ref, phi0, T0f = setup(200, 1.0)
            r10 = run_c(p, phi0, T0f, ref, RECORDS, "legacy", scheme=scheme)
            b = base[200][2]
            d10, db = r10["planar_cutcell"], b["planar_cutcell"]
            p10 = dict(w_zero_final=d10["w_final_zero"], P7=d10["P7"], P8=d10["P8"],
                       phi=bool(np.array_equal(r10["phi"], b["phi"])), T=bool(np.array_equal(r10["T"], b["T"])),
                       trace_front=bool(np.array_equal(d10["trace_front"], db["trace_front"])),
                       trace_interface_flux=bool(np.array_equal(d10["trace_interface_flux"], db["trace_interface_flux"])),
                       outflow_zero=bool(d10["outlet_phase_outflow"] == 0.0 and not np.any(d10["trace_V"])))
            p10["pass_"] = bool(all(v for k, v in p10.items() if isinstance(v, bool)))
            data["P10"] = p10
            ledger("P10 (r = 1, Nx = 200)", tick)
            print("P10", p10["pass_"], flush=True)
            if not p10["pass_"]:
                raise GateStop("P10 failed: ratio 1 is not bitwise the Stage 1 / M19 run (C2)")
            del r10
            # ---- C7.6: coupled paired runs -----------------------------------------------------------
            rows = {}
            data["runs"] = {}
            data["gates"] = {}
            for ratio in (0.1, 1e-3):
                tick = process_time()
                rows[ratio] = []
                for nx in GRIDS:
                    p, ref, phi0, T0f = setup(nx, ratio)
                    out = {}
                    mets = {}
                    for normal in NORMALS:
                        try:
                            res = run_c(p, phi0, T0f, ref, RECORDS, normal, scheme=scheme)
                        except ValueError as exc:                 # D6: thermal-operator exception is a failure
                            raise GateStop(f"Operator exception at r = {ratio}, Nx = {nx}, {normal}: {exc}") from exc
                        met = m19.metrics(p, ref, res)
                        met["exact_checks"] = m20.thermal_exact_B(p, ref, res, met)
                        d = res["planar_cutcell"]
                        met["P7"], met["P8"], met["kappa"] = d["P7"], d["P8"], d["kappa"]
                        met["outflow"] = p9_error(p, ref, res)
                        met["u_out_pointwise"] = u_out_pointwise(p, ref, res)
                        met["far_phi_max"] = max(r["far_phi"] for r in d["records"])
                        met["C5_max"] = max(r["far_source_ratio"] for r in d["records"])
                        met["C5_SM_max_reported"] = max(r["far_source_ratio_SM"] for r in d["records"])
                        if scheme == "E":
                            met["E3"] = dict(d["E3"], time_avg_L=d["E3"]["integral_L"] / (d["steps"] * p.dt),
                                             L_records=[r["L"] for r in d["records"]],
                                             L_rel_records=[r["L_rel"] for r in d["records"]],
                                             L_rel_max=max(r["L_rel"] for r in d["records"]),
                                             L_at_end=d["records"][-1]["L"], L_rel_at_end=d["records"][-1]["L_rel"])
                        met["u_vapour_tail_max"] = d["u_vapour_tail_max"]
                        met["outlet_phase_outflow"] = d["outlet_phase_outflow"]
                        met["distortion_max"] = max(r["distortion"] for r in d["records"])
                        met["phi_range"] = [min(r["phi_min"] for r in d["records"]),
                                            max(r["phi_max"] for r in d["records"])]
                        met["half_height_offset_max"] = max(abs(r["half_height"] - r["front"]) for r in d["records"]
                                                            if r["half_height"] is not None)
                        met["V_records"] = [r["V"] for r in d["records"]]
                        out[normal], mets[normal] = res, met
                        ok = all(met["exact_checks"].values())
                        print("run", ratio, nx, normal, "exact", ok, "C5", met["C5_max"], flush=True)
                        if not ok:
                            raise GateStop(f"Exact check failed: r = {ratio}, Nx = {nx}, {normal} (section 7.3 / C4c)")
                        if met["C5_max"] > C5_BOUND:
                            raise GateStop(f"C5 failed: r = {ratio}, Nx = {nx}, {normal}, F = {met['C5_max']:.3g}")
                    prim, cf = out["legacy"], out["bounded"]
                    mp = mets["legacy"]
                    # Stage 1' rerun for S1
                    s1run = m20.run(p, phi0, T0f, ref, RECORDS)
                    s1met = m19.metrics(p, ref, s1run)
                    stored = next(r for r in s1p["runs"][str(ratio)] if r["nx"] == nx)
                    s1_repro = [k for k in ("front", "wall_heat", "latent", "sensible", "max_energy_residual",
                                            "max_impulse", "max_mass_closure", "n_regroupings")
                                if m20.roundtrip(s1met[k]) != stored[k]]
                    g = dict(
                        D2=m20.d2_B(p, ref, base[nx][2], prim, mp["front"]),
                        S1=s1_gate(p, ref, s1run, prim, mp["front"]),
                        D3=dict(delta_D=m20.distortion(base[nx][2], prim), bound=prim["planar_cutcell"]["u_max"] / p.gamma),
                        stage1prime_reproduced=dict(mismatches=s1_repro),
                        C4a=None, C4b=None)
                    g["D3"]["D3a"] = bool(g["D3"]["delta_D"] <= g["D3"]["bound"])
                    va, vb = np.array(mp["V_records"]), np.array(mets["bounded"]["V_records"])
                    c4a_b = 0.1 * max(mp["outflow"], P9_FLOOR)
                    g["C4a"] = dict(max_diff=float(np.max(np.abs(va - vb))), bound=c4a_b,
                                    pass_=bool(np.max(np.abs(va - vb)) <= c4a_b))
                    dsf = float(np.max(np.abs(prim["planar_cutcell"]["trace_front"] - cf["planar_cutcell"]["trace_front"])))
                    c4b_b = 0.1 * max(mp["front"], 1e-9)
                    g["C4b"] = dict(max_diff=dsf, bound=c4b_b, pass_=bool(dsf <= c4b_b))
                    rows[ratio].append(mp)
                    data["runs"].setdefault(str(ratio), {}).setdefault("legacy", []).append(strip(mp))
                    data["runs"][str(ratio)].setdefault("bounded", []).append(strip(mets["bounded"]))
                    data["gates"].setdefault(str(ratio), {})[str(nx)] = g
                    save()
                    print("gates", ratio, nx, "D2", g["D2"]["pass_"], "S1", g["S1"]["pass_"], "C4a", g["C4a"]["pass_"],
                          "C4b", g["C4b"]["pass_"], "D3a", g["D3"]["D3a"], flush=True)
                    for name in ("D2", "S1"):
                        if not g[name]["pass_"]:
                            raise GateStop(f"{name} failed at r = {ratio}, Nx = {nx} (section 7.5)")
                    for name in ("C4a", "C4b"):
                        if not g[name]["pass_"]:
                            raise GateStop(f"{name} failed at r = {ratio}, Nx = {nx} (C8)")
                    del out, prim, cf, s1run
                ledger(f"Coupled runs r = {ratio} (legacy, bounded, Stage 1')", tick)
        data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message)[:120]}"
                                                                  for w in caught}))
        # ---- scoring -------------------------------------------------------------------------------
        sc = {}
        for r in rows:
            s = m19.score(rows[r])
            s["outflow_P9"] = score_one(rows[r], "outflow", P9_FLOOR)
            sc[str(r)] = s
        data["scores"] = sc
        gt = data["gates"]
        d3b, d3c = {}, {}
        for nx in GRIDS:
            a, b = gt["0.1"][str(nx)]["D3"]["delta_D"], gt["0.001"][str(nx)]["D3"]["delta_D"]
            if a > 1e-9 and b > 1e-9:
                d3b[str(nx)] = dict(ratio=b / a, pass_=bool(0.89 <= b / a <= 1.39))
            else:
                d3b[str(nx)] = dict(ratio=None, pass_=bool(a <= 1e-9 and b <= 1e-9))
        for r in ("0.1", "0.001"):
            f400, f200 = gt[r]["400"]["D3"]["delta_D"], gt[r]["200"]["D3"]["delta_D"]
            d3c[r] = dict(ratio=f400 / f200 if f200 else None, pass_=bool(f200 and 0.5 <= f400 / f200 <= 2.0))
        data["D3bc"] = dict(D3b=d3b, D3c=d3c)
        allg = [g for r in gt.values() for g in r.values()]
        data["gate_summary"] = dict(
            P_standalone=P["pass"], C3=data["C3"]["pass_"], P10=data["P10"]["pass_"],
            exact=all(all(m["exact_checks"].values()) for r in data["runs"].values() for n in r.values() for m in n),
            P7_P8=all(m["P7"]["max_ratio"] <= 1 and m["P8"]["step_max_ratio"] <= 1 and m["P8"]["ledger_max_ratio"] <= 1
                      for r in data["runs"].values() for n in r.values() for m in n),
            C5=all(m["C5_max"] <= C5_BOUND for r in data["runs"].values() for n in r.values() for m in n),
            accuracy_T9_T12=all(v["consistent"] and v["order_ok"] for s in sc.values()
                                for k, v in s.items() if k in m19.FLOORS),
            P9=all(s["outflow_P9"]["consistent"] and s["outflow_P9"]["order_ok"] for s in sc.values()),
            D2=all(g["D2"]["pass_"] for g in allg), S1=all(g["S1"]["pass_"] for g in allg),
            D3=bool(all(g["D3"]["D3a"] for g in allg) and all(v["pass_"] for v in d3b.values())
                    and all(v["pass_"] for v in d3c.values())),
            C4=all(g["C4a"]["pass_"] and g["C4b"]["pass_"] for g in allg))
        data["decision_runs"] = "PASS" if all(data["gate_summary"].values()) else "FAIL"
    except (TimeoutError, GateStop) as exc:
        data["stopped"] = str(exc)
        data["decision_runs"] = "STOPPED"
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["cpu_seconds"] = process_time() - start
        save()
    return data
