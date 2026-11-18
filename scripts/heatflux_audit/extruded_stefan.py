"""D2: the extruded 1-D Stefan problem through the general library path run_2d(mode='heat_flux').

Reconstructs the undocumented exploratory run quoted in the README (5.7 % at t = 28 s,
24 % at t = 40 s, T undershoot to -0.97 K; no script was committed).  The grid is
inferred, not known: the dedicated solver gives the quoted comparison figures (0.42 %,
0.76 %) only at dx = 1 mm, so N = 200, L = 0.2 m (Roccon Sec. 3.2) is used, extruded
over Ny = 4 periodic rows, dt = 5e-4 s, started from the similarity state at t0 = 24.7 s.

Then applies ONE change at a time (and a few combinations), each by patching names in
the src.solver namespace, never by editing src/:

  baseline   : committed code, SimParams defaults (gamma = 0.1 m/s inherited from mdot_surf)
  no_St      : latent-heat source S_t removed from the energy RHS (Roccon's saturation argument)
  wall       : T = T_wall re-imposed on column 0 after every step (the periodic wrap of the
               nested stencil is still present; this is a partial wall condition only)
  gamma_v    : gamma = 3e-4 m/s, the order of the Stefan front speed (2.4e-4 .. 3.1e-4 m/s here)
  closure_x6 : closure output multiplied by 4 eps / dx (= 6), the factor by which closure_unit.py
               shows the library closure under-produces vapour.  A DIAGNOSTIC SCALING ONLY, not a
               proposed fix: it tests whether the deficit explains the stall.
  combos     : as labelled

Errors: phi = 0.5 crossing nearest the analytic front on row 0, and the mass-based position
int(phi) dx restricted to x < L/2 (excludes material created at the periodic wrap).

Run:  python scripts/heatflux_audit/extruded_stefan.py  [--t-end 60]
"""
import argparse
import time

import numpy as np

from _common import patched, save, stefan_params  # noqa: I001  (sets sys.path for src)
import src.solver as solver
from src.energy import energy_rhs_2d, mdot_from_heatflux_2d
from src.stefan1d import StefanReference

T0 = 24.7


def run_case(name, t_end, gamma=None, no_st=False, wall=False, closure_scale=1.0, nx=200, lx=0.2,
             report_times=(28.0, 40.0, 60.0)):
    kw = {} if gamma is None else dict(gamma=gamma)
    p = stefan_params(nx, lx=lx, ny=4, t_end=t_end - T0, save_every=1, **kw)
    ref = StefanReference(p)
    x = np.arange(nx) * p.dx
    d0 = float(ref.delta(T0))
    phi0 = np.repeat((0.5 * (1 - np.tanh((x - d0) / (2 * p.eps))))[None, :], p.Ny, axis=0)
    T0f = np.repeat(np.asarray(ref.temperature(x, T0), float)[None, :], p.Ny, axis=0)

    def energy(T, phi, ux, uy, A, p_):
        return energy_rhs_2d(T, phi, ux, uy, np.zeros_like(A) if no_st else A, p_)

    def closure(T, phi, p_):
        return closure_scale * mdot_from_heatflux_2d(T, phi, p_)

    want = {int(round((t - T0) / p.dt)) - 1: t for t in report_times if t <= t_end + 1e-9}
    rec = dict(Tmin=np.inf, Tmax=-np.inf, phimin=np.inf, phimax=-np.inf)
    out = []

    def cb(step, t, st):
        T = st["T"]
        if wall:
            T[:, 0] = p.T_wall                     # in place: run_2d uses this array next step
        rec["Tmin"] = min(rec["Tmin"], T.min()); rec["Tmax"] = max(rec["Tmax"], T.max())
        if step in want:
            phi = st["phi"][0]
            tt = want[step]
            da = float(ref.delta(tt))
            f = phi - 0.5
            idx = np.where(np.diff(np.sign(f)) != 0)[0]
            xs = [x[i] - f[i] * (x[i + 1] - x[i]) / (f[i + 1] - f[i]) for i in idx]
            xf = min(xs, key=lambda s: abs(s - da)) if xs else np.nan
            half = x < lx / 2
            dm = float(np.sum(phi[half]) * p.dx)
            out.append(dict(t=tt, delta_ana=da, delta_half=xf, err_half=(xf - da) / da,
                            delta_mass=dm, err_mass=(dm - da) / da, n_cross=len(xs),
                            Tmin_so_far=float(rec["Tmin"]), Tmax_so_far=float(rec["Tmax"]),
                            phi_min=float(st["phi"].min()), phi_max=float(st["phi"].max()),
                            T_wall_node=float(T[0, 0])))

    t_wall0 = time.process_time()
    with patched(solver, energy_rhs_2d=energy, mdot_from_heatflux_2d=closure):
        solver.run_2d(p, phi0, T0=T0f, callback=cb)
    cpu = time.process_time() - t_wall0
    print(f"\n[{name}] gamma = {p.gamma:.3g} m/s, eps = {p.eps * 1e3:.2f} mm, dx = {p.dx * 1e3:.2f} mm, cpu {cpu:.1f} s")
    print("     t   delta_ana[mm]  delta_0.5[mm]  err_0.5     err_mass  crossings   min T so far   max T so far   T(x=0)")
    for r in out:
        print(f"  {r['t']:5.1f}  {r['delta_ana'] * 1e3:12.3f}  {r['delta_half'] * 1e3:12.3f}  {r['err_half'] * 100:+8.2f}%"
              f"  {r['err_mass'] * 100:+8.2f}%  {r['n_cross']:6d}   {r['Tmin_so_far']:+11.3f}   {r['Tmax_so_far']:+11.3f}  {r['T_wall_node']:7.3f}")
    return dict(name=name, gamma=p.gamma, eps=p.eps, dx=p.dx, dt=p.dt, Nx=nx, Ny=p.Ny, Lx=lx, no_St=no_st,
                wall=wall, closure_scale=closure_scale, cpu_s=cpu, records=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--t-end", type=float, default=60.0)
    a = ap.parse_args()
    g = 3e-4
    cases = [
        ("baseline", {}),
        ("no_St", dict(no_st=True)),
        ("wall", dict(wall=True)),
        ("gamma_v", dict(gamma=g)),
        ("closure_x6", dict(closure_scale=6.0)),
        ("no_St+wall", dict(no_st=True, wall=True)),
        ("no_St+wall+gamma_v", dict(no_st=True, wall=True, gamma=g)),
        ("no_St+wall+gamma_v+closure_x6", dict(no_st=True, wall=True, gamma=g, closure_scale=6.0)),
    ]
    results = [run_case(n, a.t_end, **kw) for n, kw in cases]
    save("extruded_stefan.json", dict(description=__doc__, t0=T0, t_end=a.t_end, cases=results))


if __name__ == "__main__":
    main()
