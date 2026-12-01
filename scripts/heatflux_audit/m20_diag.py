"""M20 DIAGNOSTICS (labelled, not gates), written after the Stage 1 stop.

    .venv/bin/python -m scripts.heatflux_audit.m20_diag

1. D2 cause. At r = 0.1, Nx = 100 (the stopped run), compare against r = 1:
   (a) the front difference s_r - s_1 against the accumulated outlet phase outflow O_r(t), step by step;
   (b) the temperature difference against the interface-gradient estimate G * max|s_r - s_1|, with
       G = rho_v h_lv sdot(t) / k_v the exact interface temperature gradient;
   (c) a counterfactual run with zero outlet phase flux (diagnostic only; option (a) is NOT adopted):
       if the outflow is the whole cause, its front and temperature differences fall within the
       Stage 1 round-off bounds.

2. Far-field phi growth in the UNCHANGED M19 route (`run_2d(..., planar_cutcell=...)`, matched
   density), Nx in {100, 200}, from t0 = 24.7 s for 60 s of elapsed time (to t = 84.7 s), sampled
   every 0.5 s. Recorded: max phi over the far liquid x >= s + 20 eps, phi in the outlet cell, and
   the first cell beyond the front where |phi_x| < 1e-7 1/m (where the regularised normal
   sqrt(phi_x^2 + 1e-14) switches sharpening off).
   Classification, fixed before running, from the far-liquid max m(t):
     - saturating   if m grows by less than 5 % over the last 20 s;
     - exponential  otherwise, if a straight-line fit of ln m against t over the last 30 s has
                    R^2 >= 0.99 and higher R^2 than ln m against ln t;
     - algebraic    otherwise, if the fit of ln m against ln t has R^2 >= 0.99;
     - unclassified otherwise.
   Both fits (rate or exponent, R^2) are reported regardless.

3. Mechanism check. The M20 harness at r = 1, Nx = 100, over 15.3 s, with `phase_rhs_1d` replaced
   in the harness namespace only by a copy whose regularisation is 1e-60 instead of 1e-14. If the
   far-field growth disappears, the regularisation is the mechanism. src/ is not modified.

4. `mechanism_long()` (added after 1-3 had run, because item 3 ends before the exponential phase):
   the unchanged route at Nx = 100 over 60 s with the regularisation as shipped and with 1e-60,
   substituted in memory in the route module only. Run separately; stored in the same JSON under
   `mechanism_long_nx100_60s`.
"""
import json
from time import process_time

import numpy as np
from scipy import stats

from . import m19, m20
from ._common import patched, save
from src.planar_heatflux import PlanarCutCellOptions
from src.solver import run_2d

U = 2.0 ** -53


def d2_cause():
    out = {}
    base = m20.case(100, 1.0)
    p, ref, _, _, b = base
    db = b["planar_cutcell"]
    n = db["steps"]
    bound_s = 4 * n * p.Nx * U * float(ref.delta(m20.T0))
    bound_T = 4 * n * U * (p.T_wall - p.T_sat)
    for label, flux in (("with_outlet_flux", True), ("zero_outlet_flux_counterfactual", False)):
        q = m20.params(100, 0.1)
        phi0, T0f = m19.initial_state(q, m20.reference(q))
        res = m20.run(q, phi0, T0f, m20.reference(q), m20.RECORDS, outlet_flux=flux)
        d = res["planar_cutcell"]
        ds = d["trace_front"] - db["trace_front"]
        O = d["trace_outflow"]
        dT_rec = [float(np.max(np.abs(ra["E_row0"][0] - rb["E_row0"][0]))) / (q.rho_v * q.Cp_v * q.dx)
                  for ra, rb in zip(d["records"], db["records"])]
        dT_final = np.abs(res["T"][0] - b["T"][0])
        i_max = int(np.argmax(dT_final))
        times = m20.T0 + np.arange(n + 1) * q.dt
        G = q.rho_v * q.h_lv * ref.speed(times[1:]) / q.k_v
        G_dsmax = float(np.max(G * np.abs(ds[1:])))
        out[label] = dict(
            max_abs_front_diff=float(np.max(np.abs(ds))), final_outflow=float(O[-1]),
            max_abs_front_diff_plus_outflow=float(np.max(np.abs(ds + O))),
            max_T_diff_records=max(dT_rec), max_T_diff_final=float(dT_final.max()),
            T_diff_cell_minus_front_cell=i_max - int(d["records"][-1]["front"] // q.dx),
            G_times_front_diff_max=G_dsmax,
            ratio_T_diff_to_G_ds=max(max(dT_rec), float(dT_final.max())) / G_dsmax if G_dsmax else None,
            within_stage1_bounds=bool(np.max(np.abs(ds)) <= bound_s and max(max(dT_rec), float(dT_final.max())) <= bound_T),
            max_energy_residual=d["max_energy_residual"], max_energy_residual_B=d["max_energy_residual_B"],
            max_impulse=d["max_impulse"], max_impulse_B=d["max_impulse_B"],
            same_regroup_steps=[g["step"] for g in d["regroupings"]] == [g["step"] for g in db["regroupings"]])
    out["bounds"] = dict(front=bound_s, temperature=bound_T)
    return out


def far_field(nx, elapsed=60.0):
    p = m19.params(nx, elapsed)
    ref = m20.reference(p)
    phi0, T0f = m19.initial_state(p, ref)
    every = int(round(0.5 / p.dt))
    p.save_every = every
    rows = []

    def cb(step, t, f):
        ph = f["phi"][0]
        s = p.dx * ph.sum()
        x = (np.arange(nx) + 0.5) * p.dx
        far = ph[x >= s + 20 * p.eps]
        dphi = np.abs(np.diff(ph)) / p.dx
        beyond = np.flatnonzero((x[:-1] > s) & (dphi < 1e-7))
        k = int(beyond[0]) if beyond.size else None
        rows.append(dict(t=m20.T0 + t, front=s, far_max=float(far.max()), outlet=float(ph[-1]),
                         switch_cell=k, switch_x_minus_front=None if k is None else float(x[k] - s),
                         phi_at_switch=None if k is None else float(ph[k])))
    run_2d(p, phi0, T0=T0f, planar_cutcell=PlanarCutCellOptions(), callback=cb)
    t = np.array([r["t"] for r in rows])
    m = np.array([r["far_max"] for r in rows])
    last20 = t >= t[-1] - 20.0
    growth_last20 = float(m[-1] / m[last20][0] - 1.0)
    win = (t >= t[-1] - 30.0) & (m > 0)
    fe = stats.linregress(t[win], np.log(m[win]))
    fa = stats.linregress(np.log(t[win] - m20.T0), np.log(m[win]))
    if growth_last20 < 0.05:
        kind = "saturating"
    elif fe.rvalue ** 2 >= 0.99 and fe.rvalue ** 2 > fa.rvalue ** 2:
        kind = "exponential"
    elif fa.rvalue ** 2 >= 0.99:
        kind = "algebraic"
    else:
        kind = "unclassified"
    # local log-log slope per 10 s window, to show the trend
    slopes = []
    for a in np.arange(t[0] + 5.0, t[-1] - 9.99, 10.0):
        w = (t >= a) & (t < a + 10.0) & (m > 0)
        if w.sum() > 3:
            slopes.append(dict(window=[float(a), float(a + 10)],
                               dlnm_dlnt=float(stats.linregress(np.log(t[w] - m20.T0), np.log(m[w])).slope),
                               dlnm_dt=float(stats.linregress(t[w], np.log(m[w])).slope)))
    return dict(nx=nx, eps=p.eps, regularisation_switch_phi_estimate=1e-7 * p.eps, samples=rows[::4],
                growth_last_20s=growth_last20, classification=kind,
                exponential_fit=dict(rate_per_s=float(fe.slope), r2=float(fe.rvalue ** 2)),
                algebraic_fit=dict(exponent=float(fa.slope), r2=float(fa.rvalue ** 2)),
                local_slopes=slopes, final=rows[-1])


def mechanism():
    def phase_rhs_tiny_reg(phi, mdot_vol, gamma, p):
        dx, eps = p.dx, p.eps
        dphi_f = (phi[1:] - phi[:-1]) / dx
        phi_f = 0.5 * (phi[1:] + phi[:-1])
        mag_f = np.sqrt(dphi_f ** 2 + 1e-60)
        J_f = gamma * (eps * dphi_f - phi_f * (1.0 - phi_f) / mag_f * dphi_f)
        rhs = np.zeros_like(phi)
        rhs[:-1] += J_f / dx
        rhs[1:] -= J_f / dx
        return rhs + mdot_vol / p.rho_v
    out = {}
    for label, ctx in (("regularisation_1e-14 (route)", None), ("regularisation_1e-60", phase_rhs_tiny_reg)):
        if ctx is None:
            res = m20.case(100, 1.0)[-1]
        else:
            with patched(m20, phase_rhs_1d=ctx):
                res = m20.case(100, 1.0)[-1]
        recs = res["planar_cutcell"]["records"]
        out[label] = dict(far_phi=[(r["time"], r["far_phi"]) for r in recs[::6]] + [(recs[-1]["time"], recs[-1]["far_phi"])],
                          final_outlet=float(res["phi"][0, -1]))
    return out


def main():
    t0 = process_time()
    data = dict(label="M20 diagnostics, not gates")
    tick = process_time()
    data["d2_cause"] = d2_cause()
    data["cpu_d2_cause"] = process_time() - tick
    print(json.dumps(data["d2_cause"], indent=1), flush=True)
    tick = process_time()
    data["mechanism"] = mechanism()
    data["cpu_mechanism"] = process_time() - tick
    print(json.dumps(data["mechanism"], indent=1), flush=True)
    for nx in (100, 200):
        tick = process_time()
        data[f"far_field_{nx}"] = far_field(nx)
        data[f"cpu_far_field_{nx}"] = process_time() - tick
        f = data[f"far_field_{nx}"]
        print(nx, f["classification"], f["growth_last_20s"], f["exponential_fit"], f["algebraic_fit"], f["final"], flush=True)
    data["cpu_total"] = process_time() - t0
    save("milestone_20_diagnostics.json", data)
    return data


if __name__ == "__main__":
    main()


def mechanism_long(nx=100, elapsed=60.0):
    """Unchanged route over 60 s, with the regularisation as shipped (1e-14) and, as an in-memory
    substitution of `phase_rhs_1d` in the route module only (no file in src/ changed), 1e-60."""
    import src.planar_heatflux as route

    def variant(reg):
        def f(phi, mdot_vol, gamma, p):
            dx, eps = p.dx, p.eps
            dphi_f = (phi[1:] - phi[:-1]) / dx
            phi_f = 0.5 * (phi[1:] + phi[:-1])
            J_f = gamma * (eps * dphi_f - phi_f * (1.0 - phi_f) / np.sqrt(dphi_f ** 2 + reg) * dphi_f)
            rhs = np.zeros_like(phi)
            rhs[:-1] += J_f / dx
            rhs[1:] -= J_f / dx
            return rhs + mdot_vol / p.rho_v
        return f
    out = {}
    for reg in (1e-14, 1e-60):
        p = m19.params(nx, elapsed)
        phi0, T0f = m19.initial_state(p, m20.reference(p))
        with patched(route, phase_rhs_1d=variant(reg)):
            res = run_2d(p, phi0, T0=T0f, planar_cutcell=PlanarCutCellOptions())
        ph = res["phi"][0]
        s = p.dx * ph.sum()
        x = (np.arange(nx) + 0.5) * p.dx
        far = x >= s + 20 * p.eps
        liq = ph[far]
        interior_max = np.flatnonzero((liq[1:-1] > liq[:-2]) & (liq[1:-1] > liq[2:])) + 1
        out[str(reg)] = dict(far_max=float(liq.max()), far_argmax_x=float(x[far][liq.argmax()]), front=float(s),
                             outlet=float(ph[-1]), local_maxima_in_far_liquid=int(interior_max.size),
                             far_profile_every_10_cells=[float(v) for v in liq[::10]])
    return out
