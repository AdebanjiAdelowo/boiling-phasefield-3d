"""M18b: independent forward cylindrical reference and wall-driven prescribed-motion verification.

    .venv/bin/python -m scripts.heatflux_audit.m18b A --cpu-cap 120  # reference qualification, analytic recovery,
                                                                     # planar limit, quadrature investigation
    .venv/bin/python -m scripts.heatflux_audit.m18b C --cpu-cap <c>  # prescribed-motion operator comparison
Warnings are recorded, never suppressed.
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

from ._common import RESULTS, provenance
from . import m18b_reference as R
from . import m18b_quadrature
from .m14 import ZeroEvents
from src.radial_stefan import RadialTwoSidedStefan

OUT = Path(RESULTS) / "milestone_18b.json"
PRINCIPAL_GRIDS = (32, 33, 35, 64, 66, 70, 128, 132, 140)
SECONDARY_GRIDS = (32, 64, 128)
BASE = (32, 64, 128)
CASES = [(R.PRINCIPAL, g) for g in PRINCIPAL_GRIDS] + [(R.SECONDARY, g) for g in SECONDARY_GRIDS]
WINDOW = R.TURN_WINDOW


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


def step_count(cfg, grid):
    dr = (cfg.r_out - cfg.r_in) / grid
    return math.ceil(cfg.horizon * max(R.ALPHA) / (0.075 * dr * dr))


def face_distance(x, r_in, dr):
    u = (x - r_in) / dr
    return abs(u - round(u))


def run(cfg, ref, turns, grid, limit=None):
    op = RadialTwoSidedStefan(cfg.r_in, cfg.r_out, grid, R.K, R.C, cfg.latent)
    f, dr = op.faces, op.dr
    n = step_count(cfg, grid)
    dt = cfg.horizon / n
    count = n if limit is None else limit
    time = np.arange(count + 1) * (cfg.horizon / n)
    h = ref.history(time)
    s_ref = h["position"]
    F = np.vstack((h["f0"], h["f1"]))
    heat_ref = h["interface_heat"]
    wall_ref = h["wall_heat"]
    walls = cfg.wall_temperature(time)
    E = E0 = cfg.initial_inventories(f)
    rt = [e["time"] for e in turns]
    Fmax = float(np.max(abs(F)))
    heat_scale = float(max(np.max(abs(heat_ref)), np.max(abs(wall_ref))))
    zeros = ZeroEvents()
    heat = np.zeros(2)
    wheat = np.zeros(2)
    imp = planar_latent_gap = 0.0
    peak_rel = np.zeros(2)
    peak_net = 0.0
    near = np.zeros(len(rt))
    sign_ok = True
    eres = pres = lres = 0.0
    margin = np.inf
    iheat = np.zeros(3)
    wheat_err = 0.0
    raw = int(np.floor((s_ref[0] - cfg.r_in) / dr))
    last_interior = None if face_distance(s_ref[0], cfg.r_in, dr) == 0 else raw
    strict = [0, 0]
    groups = op.groups(s_ref[0])
    switches = []
    prev = None
    t_e = 10 * dr * dr / min(R.ALPHA)
    early_max = post_max = 0.0
    e0 = None
    env = max(float(abs(cfg.wall_temperature(np.linspace(0, cfg.horizon, 4001))).max()),
              float(max(abs(cfg.initial_temperature(j, r)).max() for j, r in
                        ((0, np.linspace(cfg.r_in, cfg.start, 400)), (1, np.linspace(cfg.start, cfg.r_out, 400))))))
    tmax = 0.0
    turn_steps = {round(t / dt): t for t in rt}
    prof_marks = dict(turn_steps)
    prof_marks[count // 2] = time[count // 2]
    profiles = []
    for i in range(count):
        st = op.advance(E, s_ref[i], s_ref[i + 1], dt, walls[:, i])
        err = np.array(st.interface_flow) - F[:, i]
        net_err = err[0] - err[1]
        if e0 is None:
            e0 = err.copy()
        rel = abs(err) / abs(F[:, i])
        peak_rel = np.maximum(peak_rel, rel)
        peak_net = max(peak_net, abs(net_err))
        (early_max, post_max) = (max(early_max, rel.max()), post_max) if time[i] <= t_e else (early_max, max(post_max, rel.max()))
        jump = st.interface_flow[0] - st.interface_flow[1]
        exact_jump = F[0, i] - F[1, i]
        if rt:
            d = [abs(time[i] - t) for t in rt]
            k = int(np.argmin(d))
            if d[k] <= WINDOW:
                near[k] = max(near[k], abs(net_err))
            else:
                sign_ok &= bool(jump * exact_jump > 0)
        zeros.observe(time[i], jump, s_ref[i])
        if st.groups != groups and prev is not None:
            switches.append(dict(time=float(time[i]), radius=float(s_ref[i]),
                                 face_distance=face_distance(s_ref[i], cfg.r_in, dr),
                                 velocity=float((s_ref[i + 1] - s_ref[i]) / dt), groups_before=list(groups),
                                 groups_after=list(st.groups), error_before=prev.tolist(), error_after=err.tolist(),
                                 jump=float(np.max(abs(err - prev))), margin=float(st.positivity_margin),
                                 energy_residual=float(eres), near_turn=bool(rt and min(abs(time[i] - t) for t in rt) <= WINDOW)))
        groups = st.groups
        prev = err
        E = st.sensible
        heat += dt * np.array(st.interface_flow)
        wheat += dt * np.array(st.wall_flow)
        imp += st.motion_mismatch
        s0_, s1 = s_ref[i], s_ref[i + 1]
        planar_latent_gap += cfg.latent * (s1 * s1 - s0_ * s0_) / 2 - cfg.latent * s0_ * (s1 - s0_)
        hd = heat - heat_ref[:, i + 1]
        iheat = np.maximum(iheat, abs(np.array([hd[0], hd[1], hd[0] - hd[1]])))
        wheat_err = max(wheat_err, float(np.max(abs(wheat - wall_ref[:, i + 1]))))
        eres = max(eres, abs(op.total_energy(E, s1) - op.total_energy(E0, s_ref[0]) - (wheat[0] - wheat[1]) - imp))
        dd = E - E0
        pres = max(pres, abs(dd[0].sum() - (wheat[0] - heat[0])), abs(dd[1].sum() - (heat[1] - wheat[1])))
        lres = max(lres, st.local_residual)
        margin = min(margin, st.positivity_margin)
        new_raw = int(np.floor((s1 - cfg.r_in) / dr))
        if face_distance(s1, cfg.r_in, dr) != 0:
            if last_interior is not None:
                delta = new_raw - last_interior
                strict[0] += max(delta, 0)
                strict[1] += max(-delta, 0)
            last_interior = new_raw
        if i % 50 == 0 or i == count - 1:
            lo0, hi0 = np.minimum(f[:-1], s1), np.minimum(f[1:], s1)
            lo1, hi1 = np.maximum(f[:-1], s1), np.maximum(f[1:], s1)
            a0, a1 = (hi0 - lo0) * (hi0 + lo0) / 2, (hi1 - lo1) * (hi1 + lo1) / 2
            th0 = np.divide(E[0], R.C[0] * a0, out=np.zeros(grid), where=a0 > 0)
            th1 = np.divide(E[1], R.C[1] * a1, out=np.zeros(grid), where=a1 > 0)
            sign_ok &= bool(E[0].min() >= 0 and E[1].max() <= 0)
            tmax = max(tmax, abs(th0).max(), abs(th1).max())
        if i + 1 in prof_marks:
            ex = ref.inventories(f, time[i + 1])
            profiles.append(dict(time=float(time[i + 1]), error=(abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()))
        if not np.isfinite(E).all() or max(eres, pres) > 1e-6:
            raise RuntimeError("Nonfinite state or gross imbalance")
    if limit is not None:
        return None
    ex = ref.inventories(f, cfg.horizon)
    terminal = (abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()
    sensible = (((E - E0).sum(axis=1) - (ex - E0).sum(axis=1)) / abs(ex).sum(axis=1)).tolist()
    signs = [(e["sign_before"], e["sign_after"]) for e in zeros.turns]
    want = [(e["sign_before"], e["sign_after"]) for e in turns]
    ok_turns = signs == want
    rev_err = [z["time"] - t for z, t in zip(zeros.turns, rt)] if ok_turns else []
    for z in zeros.turns:
        z["face_distance"] = face_distance(z["position"], cfg.r_in, dr)
    traj = ref.history(np.linspace(0, cfg.horizon, 4001))["position"]
    cells = np.floor((traj - cfg.r_in) / dr)
    interior = np.array([face_distance(x, cfg.r_in, dr) > 0 for x in traj])
    mv = np.diff(cells[interior])
    need = bool((mv > 0).any() and (mv < 0).any())
    max_prof = max(max(p["error"]) for p in profiles + [dict(error=terminal)])
    max_jump = max((sw["jump"] for sw in switches), default=0.0)
    checks = dict(flux=bool(peak_rel.max() <= 0.05 and peak_net <= 0.05 * Fmax and max(near, default=0) <= 0.02 * Fmax),
                  signs=bool(ok_turns and sign_ok), reversal=bool(ok_turns and max(map(abs, rev_err), default=0) <= 0.025),
                  integrated=bool(iheat.max() <= 0.005 * heat_scale and wheat_err <= 0.005 * heat_scale),
                  energy=bool(max(eres, pres, lres) <= 1e-11), profile=bool(max_prof <= 0.01),
                  sensible=bool(max(map(abs, sensible)) <= 0.01), bounded=bool(sign_ok and tmax <= env + 1e-12),
                  positivity=bool(margin >= 0), crossing=bool(min(strict) >= 1 or not need),
                  topology=bool(max_jump <= 0.05 * float(np.min(abs(F)))))
    return dict(config=cfg.name, grid=grid, dr=dr, steps=n, dt=dt, checks=checks,
                curvature_cell=[float(dr / traj.min()), float(dr / traj.max())],
                peak_relative_flow_error=peak_rel.tolist(), peak_net_abs_error=peak_net, near_turn_net_abs_error=near.tolist(),
                net_tolerance=0.05 * Fmax, initial_error=e0.tolist(), max_early_relative=early_max,
                max_post_relative=post_max, early_window=t_e, reference_turns=turns, turns=zeros.turns,
                reversal_error_s=rev_err, zero_contacts=zeros.contacts, max_interface_heat_error=iheat.tolist(),
                max_wall_heat_error=wheat_err, heat_scale=heat_scale, profile_errors=profiles, terminal_profile=terminal,
                sensible_error=sensible, max_energy_residual=eres, max_phase_residual=pres, max_local_residual=lres,
                motion_impulse=imp, planar_latent_gap=planar_latent_gap, min_positivity_margin=margin,
                strict_crossings=strict, reference_traverses_both_ways=need, switches=switches,
                max_switch_jump=max_jump, temperature_max=tmax, envelope=env)


def geometric_conservation():
    """Isolated operator: exact annular latent accounting and conservative remap under hard motions."""
    grid, latent = 32, 4.0
    op = RadialTwoSidedStefan(0.2, 1.2, grid, R.K, R.C, latent)
    dr = op.dr
    f = op.faces
    face = f[13]
    dt = 0.075 * dr * dr / max(R.ALPHA)
    n = 400
    tt = np.arange(n + 1) / n
    motions = {
        "advancing": 0.6 + 2.5 * dr * tt,
        "receding": 0.6 - 2.5 * dr * tt,
        "reversal_through_zero_speed": 0.6 + 2.5 * dr * np.sin(np.pi * tt),
        "face_crossings_both_ways": face + 1.7 * dr * np.sin(2 * np.pi * tt),
        "thin_cut_cells": np.where(np.arange(n + 1) % 2 == 0, face - 1e-15 * face, face + 4e-16 * face)
                          + 0.0 * tt,
    }
    rng = np.random.default_rng(1818)
    out = {}
    ok = True
    for name, path in motions.items():
        zero = np.zeros((2, grid))
        zmax = 0.0
        E = np.abs(rng.random((2, grid))) * np.array([[1.0], [-1.0]]) * (np.arange(grid) * dr + 0.2)
        s0 = path[0]
        E[0, f[:-1] >= s0] = 0
        E[1, f[1:] <= s0] = 0
        E0 = E.copy()
        wall = imp = gap = resid = 0.0
        signs = True
        for i in range(n):
            st0 = op.advance(zero, path[i], path[i + 1], dt, (0.0, 0.0))
            zero = st0.sensible
            zmax = max(zmax, float(np.max(abs(zero))))
            st = op.advance(E, path[i], path[i + 1], dt, (0.3, -0.2))
            wall += dt * (st.wall_flow[0] - st.wall_flow[1])
            imp += st.motion_mismatch
            gap += latent * (path[i + 1]**2 - path[i]**2) / 2 - latent * path[i] * (path[i + 1] - path[i])
            E = st.sensible
            signs &= bool(E[0].min() >= 0 and E[1].max() <= 0)
            resid = max(resid, abs(op.total_energy(E, path[i + 1]) - op.total_energy(E0, s0) - wall - imp))
        scale = abs(op.total_energy(E0, s0))
        out[name] = dict(saturated_max=zmax, energy_identity_relative=resid / scale, signs_preserved=signs,
                         planar_latent_approximation_gap=gap,
                         passed=bool(zmax == 0.0 and resid / scale <= 1e-13 and signs))
        ok &= out[name]["passed"]
    out["passed"] = bool(ok)
    return out


def fit(rows, key):
    dr = np.array([r["dr"] for r in rows])
    e = np.array([key(r) for r in rows], float)
    return float(np.polyfit(np.log(dr), np.log(e), 1)[0]) if (e > 0).all() else None


def campaign(stage, cap):
    data = dict(provenance=provenance()) if stage == "A" else json.loads(OUT.read_text())
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage CPU cap reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data[f"stage_{stage}_provenance"] = provenance()
            if stage == "A":
                data["analytical_recovery"] = R.analytical_recovery()
                data["steady_log"] = R.steady_log()
                data["planar_limit"] = R.planar_limit()
                data["quadrature_investigation"] = m18b_quadrature.run()
                data["wall_driven"] = {}
                for cfg, grids in ((R.PRINCIPAL, PRINCIPAL_GRIDS), (R.SECONDARY, SECONDARY_GRIDS)):
                    _, q = R.qualify(cfg, grids)
                    data["wall_driven"][cfg.name] = q
                data["stage_A_pass"] = bool(all(v["passed"] for v in data["analytical_recovery"].values())
                                            and data["steady_log"]["passed"] and data["planar_limit"]["passed"]
                                            and data["wall_driven"][R.PRINCIPAL.name]["passed"])
                data["secondary_reference_pass"] = bool(data["wall_driven"][R.SECONDARY.name]["passed"])
            else:
                if not data.get("stage_A_pass"):
                    raise RuntimeError("Reference gate closed")
                refs = {}
                for cfg in (R.PRINCIPAL, R.SECONDARY):
                    if cfg is R.SECONDARY and not data.get("secondary_reference_pass"):
                        continue
                    ref = R.solve(cfg)
                    turns = ref.turns()
                    stored = data["wall_driven"][cfg.name]["physical"]["turns"]
                    if len(turns) != len(stored) or any(abs(a["time"] - b["time"]) > 1e-12 for a, b in zip(turns, stored)):
                        raise RuntimeError(f"Reference {cfg.name} did not reproduce Stage A")
                    refs[cfg.name] = (ref, turns)
                data["geometric_conservation"] = geometric_conservation()
                if not data["geometric_conservation"]["passed"]:
                    raise RuntimeError("Geometric conservation gate failed")
                big = R.PRINCIPAL
                tick = process_time()
                run(big, refs[big.name][0], refs[big.name][1], 140, limit=400)
                rate = (process_time() - tick) / 400
                cases = [(c, g) for c, g in CASES if c.name in refs]
                proj = 1.5 * rate * sum(step_count(c, g) for c, g in cases)
                data["pilot_C"] = dict(cpu_per_step=rate, projection_cpu_seconds=proj, cap=cap)
                rows = data["stage_C"] = []
                unexecuted = []
                for cfg, grid in cases:
                    need = 1.5 * rate * step_count(cfg, grid)
                    if need > cap - (process_time() - start):
                        unexecuted.append([cfg.name, grid, "budget"])
                        continue
                    row = run(cfg, *refs[cfg.name], grid)
                    rows.append(row)
                    save(data)
                    print(cfg.name, grid, all(row["checks"].values()), flush=True)
                unexecuted += [[c.name, g, "secondary reference not qualified"] for c, g in CASES if c.name not in refs]
                data["unexecuted_C"] = unexecuted
                ref_summary = {}
                for name in refs:
                    g = sorted((r for r in rows if r["config"] == name), key=lambda r: -r["dr"])
                    base = [r for r in g if r["grid"] in BASE]
                    mono = len(base) == 3 and all(
                        max(a["peak_relative_flow_error"]) > max(b["peak_relative_flow_error"])
                        and max(a["max_interface_heat_error"]) > max(b["max_interface_heat_error"])
                        and max(map(abs, a["reversal_error_s"])) > max(map(abs, b["reversal_error_s"]))
                        for a, b in zip(base, base[1:]))
                    ref_summary[name] = dict(
                        monotone_base=bool(mono),
                        order_initial=fit(g, lambda r: max(map(abs, r["initial_error"]))),
                        order_post=fit(g, lambda r: r["max_post_relative"]),
                        order_peak=fit(g, lambda r: max(r["peak_relative_flow_error"])),
                        order_heat=fit(g, lambda r: max(r["max_interface_heat_error"])),
                        order_reversal=fit(g, lambda r: max(map(abs, r["reversal_error_s"]))),
                        order_profile=fit(g, lambda r: max(r["terminal_profile"])),
                        order_energy=fit(g, lambda r: max(r["max_energy_residual"], 1e-300)),
                        alignment_spread_reversal=[float(np.ptp([max(map(abs, r["reversal_error_s"])) for r in g
                                                                 if r["grid"] in lv])) for lv in
                                                   ((32, 33, 35), (64, 66, 70), (128, 132, 140))
                                                   if sum(r["grid"] in lv for r in g) > 1])
                data["refinement_C"] = ref_summary
                principal = [r for r in rows if r["config"] == R.PRINCIPAL.name]
                data["stage_C_principal_pass"] = bool(len(principal) == len(PRINCIPAL_GRIDS)
                                                      and all(all(r["checks"].values()) for r in principal)
                                                      and ref_summary[R.PRINCIPAL.name]["monotone_base"])
                data["stage_C_pass"] = bool(not unexecuted and data["geometric_conservation"]["passed"] and all(all(r["checks"].values()) for r in rows)
                                            and all(v["monotone_base"] for v in ref_summary.values()))
        data.setdefault("warnings", {})[stage] = dict(count=len(caught), kinds=sorted({
            f"{w.category.__name__}: {str(w.message).splitlines()[0][:120]}" for w in caught}))
    except (RuntimeError, TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data[f"stage_{stage}_cpu"] = process_time() - start
        save(data)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("A", "C"))
    ap.add_argument("--cpu-cap", type=float, required=True)
    a = ap.parse_args()
    campaign(a.stage, a.cpu_cap)
