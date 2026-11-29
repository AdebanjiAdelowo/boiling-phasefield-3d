"""M18a: isolated cylindrical two-sided cut-cell operator with prescribed motion.

    .venv/bin/python -m scripts.heatflux_audit.m18 A --cpu-cap 60    # reference and static gates
    .venv/bin/python -m scripts.heatflux_audit.m18 B --cpu-cap <cap> # prescribed-motion campaign
"""
import argparse
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad

from ._common import RESULTS, provenance
from .radial_reference import ALPHA, C, CONFIGS, K, R_IN, R_OUT
from src.radial_stefan import RadialTwoSidedStefan
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS) / "milestone_18a.json"
GRIDS = (32, 33, 35, 64, 66, 70, 128, 132, 140)
BASE = (32, 64, 128)


def finite(x):
    if isinstance(x, dict):
        return {k: finite(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [finite(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else str(float(x))
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def save(data):
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(finite(data), indent=1, allow_nan=False) + "\n")
    os.replace(tmp, OUT)


def operator(grid, latent):
    return RadialTwoSidedStefan(R_IN, R_OUT, grid, K, C, latent)


def step_count(cfg, grid):
    dr = (R_OUT - R_IN) / grid
    return math.ceil(cfg.horizon * max(ALPHA) / (0.075 * dr * dr))


def phase_bounds(faces, s):
    return ((np.minimum(faces[:-1], s), np.minimum(faces[1:], s)),
            (np.maximum(faces[:-1], s), np.maximum(faces[1:], s)))


def quad_inventories(faces, s, profiles):
    """Independent cell integrals C * int theta r dr by adaptive quadrature."""
    out = np.zeros((2, len(faces) - 1))
    for j, (lo, hi) in enumerate(phase_bounds(faces, s)):
        for i in range(len(faces) - 1):
            if hi[i] > lo[i]:
                out[j, i] = C[j] * quad(lambda r: profiles[j](r) * r, lo[i], hi[i], epsabs=1e-16, epsrel=1e-14)[0]
    return out


# ── Stage A static gates ────────────────────────────────────────────────────
def static_identity():
    """Interface-flow error equals -k (beta M2 + gamma M3)/M1 for theta = a l + beta l^2 + gamma l^3, l = ln(r/s)."""
    worst = worst_lin = 0.0
    rows = []
    for grid in (32, 64):
        dr = (R_OUT - R_IN) / grid
        for s0 in (0.25, 0.6):
            for frac in np.linspace(0, 1, 9)[:-1]:
                s = s0 + frac * dr
                op = operator(grid, 4.0)
                for coef in ((-3.0, 0.0, 0.0), (-3.0, 1.2, 0.0), (-2.0, -0.7, 2.5)):
                    a, b, g = coef
                    prof = [lambda r, sg=sg: sg * (a * np.log(r / s) + b * np.log(r / s)**2 + g * np.log(r / s)**3)
                            for sg in (1.0, 0.6)]
                    E = quad_inventories(op.faces, s, prof)
                    walls = (prof[0](R_IN), prof[1](R_OUT))
                    st = op.advance(E, s, s, 1e-9, walls)
                    j0, j1 = st.groups
                    for ph, (lo, hi) in enumerate(((op.faces[j0], s), (s, op.faces[j1]))):
                        w = quad(lambda r: r, lo, hi)[0]
                        M = [quad(lambda r: np.log(r / s)**n * r, lo, hi, epsabs=1e-16, epsrel=1e-14)[0] / w
                             for n in (1, 2, 3)]
                        sg = (1.0, 0.6)[ph]
                        exact = -K[ph] * sg * a
                        pred = -K[ph] * sg * (b * M[1] + g * M[2]) / M[0]
                        err = st.interface_flow[ph] - exact
                        if b == 0 and g == 0:
                            worst_lin = max(worst_lin, abs(err) / abs(exact))
                        else:
                            worst = max(worst, abs(err - pred) / max(abs(pred), 1e-300))
                        rows.append(dict(grid=grid, s=s, phase=ph, coef=list(coef), error=err, predicted=pred,
                                         volume_cells=(hi - lo) / dr))
    return dict(cases=len(rows), max_relative_identity_residual=worst, max_relative_steady_error=worst_lin,
                sample=rows[::23], passed=bool(worst <= 1e-9 and worst_lin <= 1e-12))


def planar_formula_comparison():
    """Error of the planar q = 2 k theta_G / V applied to steady ln r profiles, against kappa V / 6."""
    rows = []
    for grid in (32, 64, 128):
        dr = (R_OUT - R_IN) / grid
        for s0 in (0.25, 0.6):
            for frac in (0.0, 0.25, 0.5, 0.75):
                s = s0 + frac * dr
                op = operator(grid, 4.0)
                prof = [lambda r: -0.5 * np.log(r / s), lambda r: -0.25 * np.log(r / s)]
                E = quad_inventories(op.faces, s, prof)
                j0, j1 = op.groups(s)
                for ph, (lo, hi, cells) in enumerate(((op.faces[j0], s, slice(j0, None)),
                                                      (s, op.faces[j1], slice(None, j1)))):
                    V = hi - lo
                    area = (hi * hi - lo * lo) / 2
                    theta_g = E[ph, cells].sum() / (C[ph] * area)
                    q_planar = (1 if ph == 0 else -1) * 2 * K[ph] * theta_g / V
                    q_exact = K[ph] * (0.5 if ph == 0 else 0.25) / s
                    rel = (q_planar - q_exact) / q_exact
                    rows.append(dict(grid=grid, s=s, phase=ph, kappa_V=V / s, relative_error=rel,
                                     ratio_to_kappaV_over_6=rel / ((1 if ph == 0 else -1) * V / (6 * s))))
    ratio = [r["ratio_to_kappaV_over_6"] for r in rows]
    return dict(rows=rows, ratio_range=[min(ratio), max(ratio)],
                max_abs_relative_error=max(abs(r["relative_error"]) for r in rows))


def steady_and_invariance():
    out = {}
    grid, latent, F = 32, 4.0, 0.7
    op = operator(grid, latent)
    s = 0.5 + 0.3 * op.dr
    prof = [lambda r: -F / K[0] * np.log(r / s), lambda r: -F / K[1] * np.log(r / s)]
    E0 = E = quad_inventories(op.faces, s, prof)
    walls = (prof[0](R_IN), prof[1](R_OUT))
    dt = 0.075 * op.dr**2 / max(ALPHA)
    flows = []
    for _ in range(1000):
        st = op.advance(E, s, s, dt, walls)
        E = st.sensible
        flows.append([*st.wall_flow, *st.interface_flow])
    out["steady_relative_change"] = float(np.max(abs(E - E0)) / np.max(abs(E0)))
    out["steady_flow_error"] = float(np.max(abs(np.array(flows) - F)) / F)
    # Saturated field under arbitrary prescribed motion.
    rng = np.random.default_rng(18)
    Z = np.zeros((2, grid))
    ss, worst = 0.5, 0.0
    for _ in range(500):
        s2 = ss + (rng.random() - 0.5) * 0.8 * op.dr
        st = op.advance(Z, ss, s2, dt, (0.0, 0.0))
        worst = max(worst, float(np.max(abs(st.sensible))), abs(sum(st.wall_flow)), abs(sum(st.interface_flow)))
        Z, ss = st.sensible, s2
    out["saturated_invariance_max"] = worst
    # Random positive/negative data with random motion: energy identity and sign preservation.
    E = E0 * (1 + 0.5 * rng.random((2, grid)))
    ss, total = s, op.total_energy(E0 * 0 + E, s)
    wall = imp = 0.0
    resid = 0.0
    sign_ok = True
    for _ in range(3000):
        s2 = ss + (rng.random() - 0.5) * 0.6 * op.dr
        st = op.advance(E, ss, s2, dt, walls)
        wall += dt * (st.wall_flow[0] - st.wall_flow[1])
        imp += st.motion_mismatch
        E, ss = st.sensible, s2
        resid = max(resid, abs(op.total_energy(E, ss) - total - wall - imp))
        sign_ok &= bool(E[0].min() >= -1e-15 and E[1].max() <= 1e-15)
    out["random_energy_residual_relative"] = resid / abs(total)
    out["random_sign_preserved"] = sign_ok
    out["passed"] = bool(out["steady_relative_change"] <= 1e-12 and out["steady_flow_error"] <= 1e-12
                         and worst == 0.0 and out["random_energy_residual_relative"] <= 1e-13 and sign_ok)
    return out


def planar_limit():
    """At R_in = 1e4 the radial interface flux q = F/s must match the planar operator on the same profile."""
    n = 32
    R = 1e4
    rop = RadialTwoSidedStefan(R, R + 1, n, K, C, 4.0)
    pop = TwoSidedStefan1D(n, 1 / n, K, C, 4.0)
    x_s = 0.5 + 0.3 / n
    th = [Polynomial([0, -3.0, 0.75]), Polynomial([0, -1.0, 0.2])]    # in y = x - x_s
    xf = np.arange(n + 1) / n
    rad, pla = np.zeros((2, n)), np.zeros((2, n))
    for j, (lo, hi) in enumerate(phase_bounds(xf, x_s)):
        prim_p = (th[j] * C[j]).integ()
        prim_r = (th[j] * Polynomial([R + x_s, 1]) * C[j]).integ()
        pla[j] = prim_p(hi - x_s) - prim_p(lo - x_s)
        rad[j] = prim_r(hi - x_s) - prim_r(lo - x_s)
    walls = (th[0](-x_s), th[1](1 - x_s))
    r = rop.advance(rad, R + x_s, R + x_s, 1e-6, walls)
    p = pop.advance(pla, x_s, x_s, 1e-6, walls)
    diff = max(abs(r.interface_flux[j] - p.interface_flux[j]) / abs(p.interface_flux[j]) for j in (0, 1))
    return dict(radial=list(r.interface_flux), planar=list(p.interface_flux), max_relative_difference=diff,
                passed=bool(diff <= 1e-4))


def limit_margin():
    rows = []
    ok = True
    for name, cfg in CONFIGS.items():
        for grid in GRIDS:
            op = operator(grid, cfg.latent)
            dt = cfg.horizon / step_count(cfg, grid)
            ss = np.linspace(cfg.s_start, cfg.s_end, 41)
            lim = min(op.step_limit(x) for x in ss)
            rows.append(dict(config=name, grid=grid, dt=dt, worst_limit=lim, ratio=dt / lim))
            ok &= dt <= lim
    return dict(rows=rows, max_ratio=max(r["ratio"] for r in rows), passed=bool(ok))


# ── Stage B prescribed motion ───────────────────────────────────────────────
def run(cfg, grid, limit=None):
    op = operator(grid, cfg.latent)
    f = op.faces
    n = step_count(cfg, grid)
    dt = cfg.horizon / n
    count = n if limit is None else limit
    time = np.arange(count + 1) * (cfg.horizon / n)
    s_ref = cfg.position(time)
    F = cfg.flows
    E = E0 = cfg.inventories(f, 0.0)
    walls = cfg.walls(time)
    heat = np.zeros(2)
    wall_heat = np.zeros(2)
    imp = 0.0
    peak = np.zeros(3)
    eres = pres = lres = 0.0
    margin = np.inf
    raw = int(np.floor((s_ref[0] - R_IN) / op.dr))
    raw_moves = [0, 0]
    groups = op.groups(s_ref[0])
    switches, jumps = [0, 0], []
    prev = None
    sign_ok = True
    env = max(abs(walls).max(), max(abs(cfg.temperature(j, r, 0)).max()
                                    for j, r in ((0, np.linspace(R_IN, cfg.s_start, 200)),
                                                 (1, np.linspace(cfg.s_start, R_OUT, 200)))))
    tmax = 0.0
    sign0, sign1 = np.sign(F[0]), -np.sign(F[1])
    e_first = None
    mid = count // 2
    profile_mid = None
    for i in range(count):
        st = op.advance(E, s_ref[i], s_ref[i + 1], dt, walls[:, i])
        err = np.array([st.interface_flow[0] - F[0], st.interface_flow[1] - F[1],
                        (st.interface_flow[0] - st.interface_flow[1]) - (F[0] - F[1])])
        if e_first is None:
            e_first = err.copy()
        peak = np.maximum(peak, abs(err) / np.array([abs(F[0]), abs(F[1]), abs(F[0] - F[1])]))
        if st.groups != groups:
            for j in (0, 1):
                switches[j] += abs(st.groups[j] - groups[j])
            if prev is not None:
                jumps.append(float(np.max(abs(err[:2] - prev[:2]))))
            groups = st.groups
        prev = err
        E = st.sensible
        heat += dt * np.array(st.interface_flow)
        wall_heat += dt * np.array(st.wall_flow)
        imp += st.motion_mismatch
        s1 = s_ref[i + 1]
        new_raw = int(np.floor((s1 - R_IN) / op.dr))
        if new_raw > raw:
            raw_moves[0] += new_raw - raw
        elif new_raw < raw:
            raw_moves[1] += raw - new_raw
        raw = new_raw
        d = E - E0
        eres = max(eres, abs(op.total_energy(E, s1) - op.total_energy(E0, s_ref[0]) - (wall_heat[0] - wall_heat[1]) - imp))
        pres = max(pres, abs(d[0].sum() - (wall_heat[0] - heat[0])), abs(d[1].sum() - (heat[1] - wall_heat[1])))
        lres = max(lres, st.local_residual)
        margin = min(margin, st.positivity_margin)
        if i % 50 == 0 or i == count - 1:
            lo, hi = phase_bounds(f, s1)[0]
            area0 = (hi - lo) * (hi + lo) / 2
            lo1, hi1 = phase_bounds(f, s1)[1]
            area1 = (hi1 - lo1) * (hi1 + lo1) / 2
            t0 = np.divide(E[0], C[0] * area0, out=np.zeros(grid), where=area0 > 0)
            t1 = np.divide(E[1], C[1] * area1, out=np.zeros(grid), where=area1 > 0)
            sign_ok &= bool((sign0 * t0).min() >= -1e-12 and (sign1 * t1).min() >= -1e-12)
            tmax = max(tmax, abs(t0).max(), abs(t1).max())
        if i + 1 == mid:
            ex = cfg.inventories(f, time[mid])
            profile_mid = (abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()
        if not np.isfinite(E).all() or max(eres, pres) > 1e-6:
            raise RuntimeError("Nonfinite state or gross imbalance")
    if limit is not None:
        return None
    T = cfg.horizon
    ex = cfg.inventories(f, T)
    profile = (abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()
    sensible = ((E - E0).sum(axis=1) - (ex - E0).sum(axis=1)) / abs(ex).sum(axis=1)
    heat_exact = F * T
    wall_exact = cfg.wall_heat(T)
    heat_err = (heat - heat_exact) / abs(heat_exact)
    wall_err = (wall_heat - wall_exact) / abs(wall_exact)
    # Leading-order prediction of the initial interface-flow error: -k beta M2/M1, beta = lambda^2 F / k.
    s0 = cfg.s_start
    j0, j1 = op.groups(s0)
    pred = []
    for ph, (lo, hi) in enumerate(((f[j0], s0), (s0, f[j1]))):
        w = quad(lambda r: r, lo, hi)[0]
        m1 = quad(lambda r: np.log(r / s0) * r, lo, hi)[0] / w
        m2 = quad(lambda r: np.log(r / s0)**2 * r, lo, hi)[0] / w
        pred.append(-cfg.lams[ph]**2 * F[ph] * m2 / m1)
    direction = 0 if cfg.s_end > cfg.s_start else 1
    checks = dict(flux=bool(peak[0] <= 0.05 and peak[1] <= 0.05 and peak[2] <= 0.10),
                  integrated=bool(max(abs(heat_err)) <= 0.005 and max(abs(wall_err)) <= 0.005),
                  energy=bool(max(eres, pres, lres) <= 1e-11),
                  profile=bool(max(profile) <= 0.01 and max(profile_mid) <= 0.01),
                  sensible=bool(max(abs(sensible)) <= 0.01),
                  bounded=bool(sign_ok and tmax <= env + 1e-12),
                  crossing=bool(raw_moves[direction] >= 1 and raw_moves[1 - direction] == 0),
                  positivity=bool(margin >= 0),
                  topology=bool(max(jumps, default=0.0) <= 0.05 * min(abs(F))))
    return dict(config=cfg.name, grid=grid, dr=op.dr, steps=n, dt=dt, checks=checks,
                peak_relative_errors=peak.tolist(), initial_error=e_first.tolist(),
                predicted_initial_error=pred, interface_heat_error=heat_err.tolist(),
                wall_heat_error=wall_err.tolist(), profile_error=profile, profile_error_mid=profile_mid,
                sensible_error=sensible.tolist(), max_energy_residual=eres, max_phase_residual=pres,
                max_local_residual=lres, motion_impulse=imp, min_positivity_margin=margin,
                raw_face_moves=raw_moves, group_switches=switches, max_switch_jump=max(jumps, default=0.0),
                start_face_distance=abs((cfg.s_start - R_IN) / op.dr - round((cfg.s_start - R_IN) / op.dr)),
                temperature_max=tmax, envelope=env)


def fit(rows, key):
    dr = np.array([r["dr"] for r in rows])
    e = np.array([key(r) for r in rows])
    return float(np.polyfit(np.log(dr), np.log(e), 1)[0])


def campaign(stage, cap):
    data = dict(provenance=provenance()) if stage == "A" else json.loads(OUT.read_text())
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage CPU cap reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        data[f"stage_{stage}_provenance"] = provenance()
        if stage == "A":
            data["references"] = {n: dict(c.describe(), audit=c.audit()) for n, c in CONFIGS.items()}
            data["static_identity"] = static_identity()
            data["steady_and_invariance"] = steady_and_invariance()
            data["planar_limit"] = planar_limit()
            data["limit_margin"] = limit_margin()
            data["planar_formula_comparison"] = planar_formula_comparison()
            data["stage_A_pass"] = bool(all(r["audit"]["passed"] for r in data["references"].values())
                                        and all(data[k]["passed"] for k in
                                                ("static_identity", "steady_and_invariance", "planar_limit",
                                                 "limit_margin")))
            return
        if not data.get("stage_A_pass"):
            raise RuntimeError("Stage A gate closed")
        big = max(CONFIGS.values(), key=lambda c: step_count(c, 140))
        tick = process_time()
        run(big, 140, limit=400)
        rate = (process_time() - tick) / 400
        total_steps = sum(step_count(c, g) for c in CONFIGS.values() for g in GRIDS)
        data["pilot_B"] = dict(cpu_per_step=rate, projection_cpu_seconds=1.5 * rate * total_steps, cap=cap)
        if 1.5 * rate * total_steps > cap - (process_time() - start):
            raise TimeoutError("Pilot projection exceeds the stage cap")
        rows = data["stage_B"] = []
        for cfg in CONFIGS.values():
            for grid in GRIDS:
                row = run(cfg, grid)
                rows.append(row)
                save(data)
                print(cfg.name, grid, all(row["checks"].values()), flush=True)
        ref = {}
        for name in CONFIGS:
            g = sorted((r for r in rows if r["config"] == name), key=lambda r: -r["dr"])
            base = [r for r in g if r["grid"] in BASE]
            mono = all(a["peak_relative_errors"][j] > b["peak_relative_errors"][j]
                       for a, b in zip(base, base[1:]) for j in (0, 1)) and all(
                max(map(abs, a["interface_heat_error"])) > max(map(abs, b["interface_heat_error"]))
                for a, b in zip(base, base[1:]))
            ref[name] = dict(monotone_base=bool(mono),
                             order_peak_flux=[fit(g, lambda r, j=j: r["peak_relative_errors"][j]) for j in (0, 1)],
                             order_net=fit(g, lambda r: r["peak_relative_errors"][2]),
                             order_heat=fit(g, lambda r: max(map(abs, r["interface_heat_error"]))),
                             order_profile=fit(g, lambda r: max(r["profile_error"])),
                             alignment_spread_peak_flux=[float(np.ptp([r["peak_relative_errors"][0] for r in g
                                                                        if r["grid"] in lv])) for lv in
                                                         ((32, 33, 35), (64, 66, 70), (128, 132, 140))])
        data["refinement_B"] = ref
        data["stage_B_pass"] = bool(len(rows) == len(CONFIGS) * len(GRIDS)
                                    and all(all(r["checks"].values()) for r in rows)
                                    and all(v["monotone_base"] for v in ref.values()))
    except (RuntimeError, TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data[f"stage_{stage}_cpu"] = process_time() - start
        save(data)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("A", "B"))
    ap.add_argument("--cpu-cap", type=float, required=True)
    a = ap.parse_args()
    campaign(a.stage, a.cpu_cap)
