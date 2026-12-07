"""M18c: radial phase-field transport (phase-only first), then coupling to the M18a/M18b flux operator.

    .venv/bin/python -m scripts.heatflux_audit.m18c S --cpu-cap 60    # offset law, normalisation tests
    .venv/bin/python -m scripts.heatflux_audit.m18c D --cpu-cap 120   # curvature drift (no source)
    .venv/bin/python -m scripts.heatflux_audit.m18c P --cpu-cap 150   # phase-only, prescribed reference rate
    .venv/bin/python -m scripts.heatflux_audit.m18c C --cpu-cap <c>   # coupled (only if S, D, P gates pass)
Tolerances are defined in TOLERANCES and documented in MILESTONE_18C_PROTOCOL.md. Warnings are recorded.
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

from ._common import RESULTS, provenance
from . import m18b
from . import m18b_reference as R
from .m14 import ZeroEvents
from .radial_phasefield import RadialPhase, offset_exact, offset_quadrature
from src.radial_stefan import RadialTwoSidedStefan

OUT = Path(RESULTS) / "milestone_18c.json"
GRIDS = (32, 45, 64, 90, 128)
CONFIGS = {"W1": R.PRINCIPAL, "W2": R.SECONDARY}
U = 2.0 ** -53
WINDOW = R.TURN_WINDOW
EPS_FACTOR = 1.5


def gamma_of(cfg):
    return abs(cfg.speed0)


def roundoff(n_ops, scale):
    """Deterministic bound 4 n u X for accumulating n rounded operations on quantities of size X."""
    return 4.0 * n_ops * U * scale


# Asymptotic-consistency tolerances: e(h) <= K e(h_min) (h / h_min)^p, with p from the derivation.
TOLERANCES = dict(
    pointwise_flux=dict(p=1, K=3.0, why="first order (k u'' V/3); V/h in [1/2, 3/2) by alignment, a factor 3"),
    near_turn_net=dict(p=1, K=3.0, why="as pointwise flux; the leading term is proportional to |ds/dt| and vanishes at turns"),
    accumulated_heat=dict(p=2, K=2.0, why="second order; M18b/W3 fits deviate from a power law by at most 1.3x"),
    reversal_timing=dict(p=2, K=2.0, why="second order (M18b fits 1.88-2.01); factor 2 covers the alignment scatter"),
    profile=dict(p=2, K=2.0, why="second order (M18b fits 2.00-2.03)"),
    mass_front=dict(p=2, K=2.0, why="phase mass is exact; s_V error is the thermal second-order error plus O(dt) quadrature"),
)
ORDER_MARGIN = 0.3   # fitted order must be >= p - 0.3 (M18b/W3 fits were within 0.15-0.25 of theory)


# ── Stage S: offset law and normalisation ───────────────────────────────────
def offset_law():
    rows = []
    for ke in (0.005, 0.01, 0.02, 0.05, 0.1):
        c = 0.6
        eps = ke * c
        q = offset_quadrature(c, eps)
        pred = np.pi ** 2 * eps ** 2 / (6 * c)
        rows.append(dict(kappa_eps=ke, offset_quadrature=q, offset_exact=float(offset_exact(c, eps)),
                         leading=pred, relative_residual=(q - pred) / pred,
                         predicted_residual=-(np.pi ** 2 / 12) * ke ** 2))
    x = np.log([r["kappa_eps"] for r in rows])
    y = np.log([abs(r["relative_residual"]) for r in rows])
    slope = float(stats.linregress(x, y).slope)
    # Truncating the logistic at the axis removes eps^2 exp(-c/eps) of mass, i.e. a relative offset change of
    # (6/pi^2) exp(-1/(kappa eps)) (derived in MILESTONE_18C_PROTOCOL.md); the closed form is untruncated.
    for r in rows:
        r["axis_truncation_bound"] = 1.1 * 6 / np.pi ** 2 * np.exp(-1 / r["kappa_eps"]) + 1e-9
        r["quadrature_vs_closed_form"] = abs(r["offset_quadrature"] - r["offset_exact"]) / r["leading"]
    worst_exact = max(r["quadrature_vs_closed_form"] for r in rows)
    trunc_ok = all(r["quadrature_vs_closed_form"] <= r["axis_truncation_bound"] for r in rows)
    ratio = [r["relative_residual"] / r["predicted_residual"] for r in rows]
    # Finite annulus offsets at the production grids (inner tail included), for the record.
    finite = []
    for name, cfg in CONFIGS.items():
        for g in GRIDS:
            faces = np.linspace(cfg.r_in, cfg.r_out, g + 1)
            ph = RadialPhase(faces, EPS_FACTOR * (faces[1] - faces[0]), gamma_of(cfg))
            phi, c = ph.initial(cfg.start)
            sv, half, lg, _ = ph.fronts(phi)
            finite.append(dict(config=name, grid=g, kappa_eps=ph.eps / cfg.start, kappa_h=ph.dr / cfg.start,
                               centre=c, offset_true=cfg.start - c, offset_leading=np.pi ** 2 * ph.eps ** 2 / (6 * cfg.start),
                               half_height_minus_sv=half - sv, logit_minus_sv=lg - sv))
    return dict(rows=rows, residual_slope=slope, residual_ratio_range=[min(ratio), max(ratio)],
                max_quadrature_vs_closed_form=worst_exact, finite_annulus=finite,
                passed=bool(abs(slope - 2) <= 0.1 and all(0.9 <= x <= 1.1 for x in ratio) and trunc_ok))


def normalisation_tests():
    """Planar normalisation fails in cylinders; area normalisation conserves phase mass and energy to round-off."""
    out = {}
    cfg = R.PRINCIPAL
    grid = 32
    faces = np.linspace(cfg.r_in, cfg.r_out, grid + 1)
    dr = faces[1] - faces[0]
    dt = cfg.horizon / m18b.step_count(cfg, grid)
    # (a) phase-only constant mass rate.
    rate = 0.1
    for norm in ("area", "planar"):
        ph = RadialPhase(faces, EPS_FACTOR * dr, gamma_of(cfg))
        phi, _ = ph.initial(cfg.start)
        m0 = ph.mass(phi)
        n = 2000
        worst = 0.0
        for i in range(n):
            s = ph.s_v(phi)
            phi = phi + dt * (ph.transport(phi) + ph.source(phi, rate, s, norm))
            worst = max(worst, abs(ph.mass(phi) - m0 - (i + 1) * dt * rate))
        out[f"phase_mass_{norm}"] = dict(max_mass_error=worst, bound=roundoff(n * grid, m0),
                                         relative_to_injected=worst / (n * dt * rate))
    # (b) coupled energy with each normalisation (W1 physics, 2000 steps).
    ref = R.solve(cfg)
    for norm in ("area", "planar"):
        row = run_coupled(cfg, ref, ref.turns(), grid, limit=2000, normalisation=norm)
        out[f"coupled_energy_{norm}"] = row
    a, p = out["phase_mass_area"], out["phase_mass_planar"]
    ea, ep = out["coupled_energy_area"], out["coupled_energy_planar"]
    out["passed"] = bool(a["max_mass_error"] <= a["bound"] and p["max_mass_error"] > 1e3 * p["bound"]
                         and ea["max_energy_residual"] <= ea["energy_bound"]
                         and ep["max_energy_residual"] > 1e3 * ep["energy_bound"])
    return out


# ── Stage D: curvature drift without a source ───────────────────────────────
def drift(cfg, grid, eps_factor, horizon=1.0):
    faces = np.linspace(cfg.r_in, cfg.r_out, grid + 1)
    dr = faces[1] - faces[0]
    ph = RadialPhase(faces, eps_factor * dr, gamma_of(cfg))
    phi, c0 = ph.initial(cfg.start)
    dt = 0.075 * dr * dr / max(R.ALPHA)
    n = math.ceil(horizon / dt)
    dt = horizon / n
    m0 = ph.mass(phi)
    s0, h0, l0, _ = ph.fronts(phi)
    hist = []
    worst_mass = 0.0
    lo_phi, hi_phi = phi.min(), phi.max()
    crossings_ok = True
    for i in range(n):
        phi = phi + dt * ph.transport(phi)
        worst_mass = max(worst_mass, abs(ph.mass(phi) - m0))
        lo_phi, hi_phi = min(lo_phi, phi.min()), max(hi_phi, phi.max())
        if i % 200 == 0 or i == n - 1:
            sv, hh, lg, k = ph.fronts(phi)
            crossings_ok &= k == 1
            hist.append(((i + 1) * dt, hh, lg))
    t = np.array([x[0] for x in hist])
    hh = np.array([x[1] for x in hist])
    lg = np.array([x[2] for x in hist])
    late = t >= horizon / 2
    rate_hh = float(np.polyfit(t[late], hh[late], 1)[0])
    rate_lg = float(np.polyfit(t[late], lg[late], 1)[0])
    kappa = 1 / cfg.start
    return dict(config=cfg.name, grid=grid, eps_factor=eps_factor, kappa_eps=kappa * ph.eps, kappa_h=kappa * dr,
                relaxation_times=horizon * ph.gamma / ph.eps, steps=n,
                half_height_drift_total=float(hh[-1] - h0), logit_drift_total=float(lg[-1] - l0),
                half_height_late_rate=rate_hh, logit_late_rate=rate_lg,
                final_half_minus_sv=float(hh[-1] - s0), final_logit_minus_sv=float(lg[-1] - s0),
                continuum_offset=-float(offset_exact(cfg.start, ph.eps)),
                shape_deviation=ph.shape_deviation(phi), max_mass_error=worst_mass,
                mass_bound=roundoff(n * grid, m0), phase_range=[float(lo_phi), float(hi_phi)],
                single_crossing=bool(crossings_ok),
                passed=bool(worst_mass <= roundoff(n * grid, m0) and crossings_ok
                            and lo_phi >= -roundoff(n, 1.0) and hi_phi <= 1 + roundoff(n, 1.0)))


# ── Stage P: phase-only with the reference rate ─────────────────────────────
def run_phase_only(cfg, ref, grid):
    faces = np.linspace(cfg.r_in, cfg.r_out, grid + 1)
    dr = faces[1] - faces[0]
    n = m18b.step_count(cfg, grid)
    dt = cfg.horizon / n
    time = np.arange(n + 1) * dt
    h = ref.history(time)
    rate = (h["f0"] - h["f1"]) / cfg.latent         # reference s ds/dt per radian
    s_ref = h["position"]
    ph = RadialPhase(faces, EPS_FACTOR * dr, gamma_of(cfg))
    phi, _ = ph.initial(cfg.start)
    m0 = ph.mass(phi)
    injected = 0.0
    worst_mass = worst_left = worst_sv = worst_hh = worst_lg = worst_hh_corr = 0.0
    lo_phi, hi_phi = phi.min(), phi.max()
    ok_cross = True
    for i in range(n):
        phi = phi + dt * (ph.transport(phi) + ph.source(phi, rate[i]))
        injected += dt * rate[i]
        m = ph.mass(phi)
        worst_mass = max(worst_mass, abs(m - m0 - injected))
        lo_phi, hi_phi = min(lo_phi, phi.min()), max(hi_phi, phi.max())
        if i % 20 == 0 or i == n - 1:
            sv, hh, lg, k = ph.fronts(phi)
            ok_cross &= k == 1
            s_left = math.sqrt(cfg.r_in ** 2 + 2 * (m0 + injected))
            worst_left = max(worst_left, abs(sv - s_left))
            worst_sv = max(worst_sv, abs(sv - s_ref[i + 1]))
            if hh is not None:
                worst_hh = max(worst_hh, abs(hh - s_ref[i + 1]))
                worst_lg = max(worst_lg, abs(lg - s_ref[i + 1]))
                worst_hh_corr = max(worst_hh_corr, abs(hh + offset_exact(sv, ph.eps) - s_ref[i + 1]))
    return dict(config=cfg.name, grid=grid, dr=dr, steps=n, kappa_eps=ph.eps / cfg.start,
                max_mass_error=worst_mass, mass_bound=roundoff(n * grid, m0 + abs(injected)),
                max_sv_minus_left_rule=worst_left, max_sv_error=worst_sv, max_half_height_error=worst_hh,
                max_logit_error=worst_lg, max_half_height_error_offset_corrected=worst_hh_corr,
                phase_range=[float(lo_phi), float(hi_phi)], single_crossing=bool(ok_cross))


# ── Stage C: coupled ────────────────────────────────────────────────────────
def run_coupled(cfg, ref, turns, grid, limit=None, normalisation="area"):
    op = RadialTwoSidedStefan(cfg.r_in, cfg.r_out, grid, R.K, R.C, cfg.latent)
    f, dr = op.faces, op.dr
    n = m18b.step_count(cfg, grid)
    dt = cfg.horizon / n
    count = n if limit is None else limit
    time = np.arange(count + 1) * (cfg.horizon / n)
    h = ref.history(time)
    s_ref, F = h["position"], np.vstack((h["f0"], h["f1"]))
    heat_ref = h["interface_heat"]
    walls = cfg.wall_temperature(time)
    ph = RadialPhase(f, EPS_FACTOR * dr, gamma_of(cfg))
    phi, _ = ph.initial(cfg.start)
    E = E0 = cfg.initial_inventories(f)
    s = cfg.start
    m0 = ph.mass(phi)
    injected = 0.0
    rt = [e["time"] for e in turns]
    zeros = ZeroEvents()
    heat = np.zeros(2)
    wheat = np.zeros(2)
    imp = 0.0
    peak_rel = np.zeros(2)
    near = np.zeros(len(rt))
    sign_ok = True
    eres = pres = lres = mass_err = 0.0
    margin = np.inf
    iheat = np.zeros(3)
    e_sv = e_hh = e_lg = 0.0
    lo_phi, hi_phi = phi.min(), phi.max()
    ok_cross = True
    groups = op.groups(s)
    switches = []
    prev = None
    motion = []
    last_s = s
    prof_marks = {round(t / dt): t for t in rt}
    prof_marks[count // 2] = time[count // 2]
    profiles = []
    energy_scale = abs(op.total_energy(E0, s))
    for i in range(count):
        pre = op.advance(E, s, s, dt, walls[:, i])        # read the jump at the current geometry
        rate = (pre.interface_flow[0] - pre.interface_flow[1]) / cfg.latent
        phi = phi + dt * (ph.transport(phi) + ph.source(phi, rate, s, normalisation))
        injected += dt * rate
        s_new = ph.s_v(phi)
        st = op.advance(E, s, s_new, dt, walls[:, i])
        err = np.array(st.interface_flow) - F[:, i]
        peak_rel = np.maximum(peak_rel, abs(err) / abs(F[:, i]))
        jump = st.interface_flow[0] - st.interface_flow[1]
        exact_jump = F[0, i] - F[1, i]
        if rt:
            d = [abs(time[i] - t) for t in rt]
            k = int(np.argmin(d))
            if d[k] <= WINDOW:
                near[k] = max(near[k], abs(err[0] - err[1]))
            else:
                sign_ok &= bool(jump * exact_jump > 0)
        zeros.observe(time[i], jump, s)
        if st.groups != groups and prev is not None:
            switches.append(dict(time=float(time[i]), radius=float(s), face_distance=m18b.face_distance(s, cfg.r_in, dr),
                                 velocity=float((s_new - s) / dt), error_before=prev.tolist(), error_after=err.tolist(),
                                 jump=float(np.max(abs(err - prev))), margin=float(st.positivity_margin),
                                 energy_residual=float(eres),
                                 near_turn=bool(rt and min(abs(time[i] - t) for t in rt) <= WINDOW)))
        groups = st.groups
        prev = err
        E = st.sensible
        heat += dt * np.array(st.interface_flow)
        wheat += dt * np.array(st.wall_flow)
        imp += st.motion_mismatch
        if abs(s_new - last_s) > 1e-14:
            dirn = 1 if s_new > last_s else -1
            if not motion or motion[-1] != dirn:
                motion.append(dirn)
            last_s = s_new
        s = s_new
        hd = heat - heat_ref[:, i + 1]
        iheat = np.maximum(iheat, abs(np.array([hd[0], hd[1], hd[0] - hd[1]])))
        # Coupled energy: no impulse term is subtracted; it must vanish identically.
        eres = max(eres, abs(op.total_energy(E, s) - op.total_energy(E0, cfg.start) - (wheat[0] - wheat[1])))
        dd = E - E0
        pres = max(pres, abs(dd[0].sum() - (wheat[0] - heat[0])), abs(dd[1].sum() - (heat[1] - wheat[1])))
        lres = max(lres, st.local_residual)
        margin = min(margin, st.positivity_margin)
        mass_err = max(mass_err, abs(ph.mass(phi) - m0 - injected))
        lo_phi, hi_phi = min(lo_phi, phi.min()), max(hi_phi, phi.max())
        if i % 20 == 0 or i == count - 1:
            sv, hh, lg, kk = ph.fronts(phi)
            ok_cross &= kk == 1
            e_sv = max(e_sv, abs(sv - s_ref[i + 1]))
            if hh is not None:
                e_hh = max(e_hh, abs(hh - s_ref[i + 1]))
                e_lg = max(e_lg, abs(lg - s_ref[i + 1]))
            if i % 50 == 0:
                sign_ok &= bool(E[0].min() >= 0 and E[1].max() <= 0)
        if i + 1 in prof_marks and limit is None:
            ex = ref.inventories(f, time[i + 1])
            profiles.append(dict(time=float(time[i + 1]), error=(abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()))
        if not np.isfinite(E).all():
            raise RuntimeError("Nonfinite state")
    energy_bound = roundoff(4 * count * grid, energy_scale + abs(wheat).sum())
    if limit is not None:
        return dict(normalisation=normalisation, steps=count, max_energy_residual=eres, energy_bound=energy_bound,
                    motion_impulse=imp, max_mass_error=mass_err)
    ex = ref.inventories(f, cfg.horizon)
    terminal = (abs(E - ex).sum(axis=1) / abs(ex).sum(axis=1)).tolist()
    signs = [(z["sign_before"], z["sign_after"]) for z in zeros.turns]
    want = [(z["sign_before"], z["sign_after"]) for z in turns]
    ok_turns = signs == want
    rev = [z["time"] - t for z, t in zip(zeros.turns, rt)] if ok_turns else []
    for z in zeros.turns:
        z["face_distance"] = m18b.face_distance(z["position"], cfg.r_in, dr)
    expected_motion = [1]
    for _ in turns:
        expected_motion.append(-expected_motion[-1])
    exact_checks = dict(
        reversals=bool(ok_turns and not zeros.contacts), signs=bool(sign_ok), motion=motion == expected_motion,
        energy=bool(eres <= energy_bound and pres <= energy_bound), local=bool(lres <= energy_bound),
        impulse=bool(abs(imp) <= energy_bound), mass=bool(mass_err <= roundoff(count * grid, m0 + abs(injected))),
        positivity=bool(margin >= 0), single_crossing=bool(ok_cross),
        phase_bounds=bool(lo_phi >= -roundoff(count, 1.0) and hi_phi <= 1 + roundoff(count, 1.0)))
    return dict(config=cfg.name, grid=grid, dr=dr, steps=n, dt=dt, kappa_h=[dr / s_ref.max(), dr / s_ref.min()],
                kappa_eps=[EPS_FACTOR * dr / s_ref.max(), EPS_FACTOR * dr / s_ref.min()],
                exact_checks=exact_checks, reference_turns=turns, turns=zeros.turns, reversal_error_s=rev,
                pointwise_flux=float(peak_rel.max()), peak_relative_flow_error=peak_rel.tolist(),
                near_turn_net=float(max(near, default=0.0)), near_turn_net_each=near.tolist(),
                accumulated_heat=float(iheat.max()), interface_heat_errors=iheat.tolist(),
                reversal_timing=float(max(map(abs, rev))) if rev else float("inf"),
                profile=float(max(max(p["error"]) for p in profiles + [dict(error=terminal)])),
                profile_errors=profiles, terminal_profile=terminal,
                mass_front=e_sv, half_height_front=e_hh, logit_front=e_lg,
                max_energy_residual=eres, max_phase_residual=pres, max_local_residual=lres, energy_bound=energy_bound,
                motion_impulse=imp, max_mass_error=mass_err, min_positivity_margin=margin,
                phase_range=[float(lo_phi), float(hi_phi)], motion_signs=motion, switches=switches,
                max_switch_jump=max((x["jump"] for x in switches), default=0.0))


# ── scoring relative to the grid-converged error ────────────────────────────
def score(rows, keys):
    rows = sorted(rows, key=lambda r: -r["dr"])
    fine = rows[-1]
    out = {}
    for k in keys:
        tol = TOLERANCES[k]
        h = np.array([r["dr"] for r in rows])
        e = np.array([r[k] for r in rows])
        bound = tol["K"] * fine[k] * (h / fine["dr"]) ** tol["p"]
        res = stats.linregress(np.log(h), np.log(e))
        t = stats.t.ppf(0.975, len(h) - 2)
        out[k] = dict(errors=e.tolist(), bounds=bound.tolist(), consistent=bool(np.all(e <= bound)),
                      order=float(res.slope), ci95=[float(res.slope - t * res.stderr), float(res.slope + t * res.stderr)],
                      r2=float(res.rvalue ** 2), order_ok=bool(res.slope >= tol["p"] - ORDER_MARGIN),
                      p=tol["p"], K=tol["K"], why=tol["why"], h_range=[float(h.min()), float(h.max())])
    return out


def campaign(stage, cap):
    data = json.loads(OUT.read_text()) if OUT.exists() else dict(provenance=provenance())
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("Stage CPU cap reached")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data[f"stage_{stage}_provenance"] = provenance()
            if stage == "S":
                data["offset_law"] = offset_law()
                data["normalisation"] = normalisation_tests()
                data["stage_S_pass"] = bool(data["offset_law"]["passed"] and data["normalisation"]["passed"])
            elif stage == "D":
                rows = [drift(cfg, g, ef) for cfg in CONFIGS.values() for g in (32, 64, 128) for ef in (1.5, 3.0)]
                data["drift"] = rows
                data["stage_D_pass"] = bool(all(r["passed"] for r in rows))
            elif stage == "P":
                if not (data.get("stage_S_pass") and data.get("stage_D_pass")):
                    raise RuntimeError("Stage S or D gate closed")
                rows = []
                for cfg in CONFIGS.values():
                    ref = R.solve(cfg)
                    for g in GRIDS:
                        rows.append(run_phase_only(cfg, ref, g))
                        print("P", cfg.name, g, flush=True)
                data["phase_only"] = rows
                sc = {}
                for name in CONFIGS:
                    sub = [r for r in rows if r["config"] == name]
                    sc[name] = score([dict(r, mass_front=r["max_sv_error"]) for r in sub], ["mass_front"])
                data["phase_only_scores"] = sc
                data["stage_P_pass"] = bool(
                    all(r["max_mass_error"] <= r["mass_bound"] and r["single_crossing"]
                        and r["max_sv_minus_left_rule"] <= 10 * r["mass_bound"]
                        and r["phase_range"][0] >= -roundoff(r["steps"], 1.0) and r["phase_range"][1] <= 1 + roundoff(r["steps"], 1.0)
                        for r in rows)
                    and all(v["mass_front"]["consistent"] and v["mass_front"]["order_ok"] for v in sc.values()))
            else:
                if not data.get("stage_P_pass"):
                    raise RuntimeError("Phase-only gates not passed; coupling not started")
                refs = {n: R.solve(c) for n, c in CONFIGS.items()}
                tick = process_time()
                run_coupled(R.PRINCIPAL, refs["W1"], refs["W1"].turns(), 128, limit=400)
                rate = (process_time() - tick) / 400
                proj = 1.5 * rate * sum(m18b.step_count(c, g) for c in CONFIGS.values() for g in GRIDS)
                data["pilot_C"] = dict(cpu_per_step=rate, projection=proj, cap=cap)
                if proj > cap - (process_time() - start):
                    raise TimeoutError("Projection exceeds cap")
                rows = []
                for name, cfg in CONFIGS.items():
                    for g in GRIDS:
                        rows.append(run_coupled(cfg, refs[name], refs[name].turns(), g))
                        data["coupled"] = rows
                        save(data)
                        print("C", name, g, all(rows[-1]["exact_checks"].values()), flush=True)
                keys = ["pointwise_flux", "near_turn_net", "accumulated_heat", "reversal_timing", "profile", "mass_front"]
                sc = {n: score([r for r in rows if r["config"] == n], keys) for n in CONFIGS}
                data["coupled_scores"] = sc
                data["stage_C_pass"] = bool(all(all(r["exact_checks"].values()) for r in rows)
                                            and all(v["consistent"] and v["order_ok"] for s in sc.values() for v in s.values()))
        data.setdefault("warnings", {})[stage] = dict(count=len(caught), kinds=sorted({
            f"{w.category.__name__}: {str(w.message).splitlines()[0][:120]}" for w in caught}))
    except (RuntimeError, TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data[f"stage_{stage}_cpu"] = process_time() - start
        save(data)


def save(data):
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(m18b.finite(data), indent=1, allow_nan=False) + "\n")
    os.replace(tmp, OUT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("S", "D", "P", "C"))
    ap.add_argument("--cpu-cap", type=float, required=True)
    a = ap.parse_args()
    campaign(a.stage, a.cpu_cap)
