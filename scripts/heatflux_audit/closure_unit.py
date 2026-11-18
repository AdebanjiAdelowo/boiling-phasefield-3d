"""D1: does the library closure integrate to the exact vaporisation rate?

Evaluates `src.energy.mdot_from_heatflux_2d` on EXACT fields (similarity temperature,
equilibrium tanh phase field at the exact front) and compares the vapour volume
production rate per unit area, integral(mdot_vol) dx / rho_v, with the exact front
speed d(delta)/dt.  No time stepping is involved, so any discrepancy belongs to the
closure itself (gradient estimate x localisation kernel), not to the coupled dynamics.

Two temperature fields are tested:
  'clamped'   : T = T_sat where phi < 0.5 (what run_2d actually feeds the closure)
  'unclamped' : the similarity profile with T = T_sat for x >= delta (sharp kink)
and two kernels for the surface-to-volume conversion:
  'eq'   : phi(1 - phi)/eps   (what the library uses, Roccon Eq. 2 approximation)
  'grad' : |grad phi|          (Eq. 2 exact form; used by src/stefan1d.py)
The integral is restricted to |x - delta| < min(10 eps, delta/2) so the periodic wrap (vapour at
x = 0 against liquid at x = L) is excluded; the wrap contribution is reported separately.
The front position is swept over 16 sub-cell offsets because the closure is grid-point.

Run:  python scripts/heatflux_audit/closure_unit.py
"""
import numpy as np

from _common import save, stefan_params
from src.energy import mdot_from_heatflux_2d
from src.operators import grad_x_2d
from src.stefan1d import StefanReference


def evaluate(nx, t, offset, clamp, lx=0.2, eps_over_dx=1.5):
    p = stefan_params(nx, lx=lx, ny=1, eps=eps_over_dx * lx / nx)
    ref = StefanReference(p)
    dx = p.dx
    x = np.arange(nx) * dx
    d = float(ref.delta(t))
    d = (np.floor(d / dx) + offset) * dx                 # place the front at a chosen sub-cell offset
    t_eff = (d / (2 * ref.xi)) ** 2 / ref.alpha           # time at which the exact front is at d
    phi = 0.5 * (1 - np.tanh((x - d) / (2 * p.eps)))
    T = np.asarray(ref.temperature(x, t_eff), float)
    if clamp:
        T = np.where(phi < 0.5, p.T_sat, T)
    phi2, T2 = phi[None, :], T[None, :]
    mvol = mdot_from_heatflux_2d(T2, phi2, p)[0]
    msurf = np.zeros_like(mvol)
    w = phi * (1 - phi) / p.eps
    nz = w > 0
    msurf[nz] = mvol[nz] / w[nz]                           # recover the surface rate the closure computed
    gradk = np.abs(grad_x_2d(phi2, dx)[0])
    near = np.abs(x - d) < min(10 * p.eps, 0.5 * d)        # never reaches the wrap at x = 0 / L
    exact = float(ref.speed(t_eff))                         # rho_v = 1, so speed = mdot / rho_v
    return dict(
        eq=float(np.sum(mvol[near]) * dx / p.rho_v / exact),
        grad=float(np.sum((msurf * gradk)[near]) * dx / p.rho_v / exact),
        wrap=float(np.sum(mvol[~near]) * dx / p.rho_v / exact),
        nodes_nonzero=int(np.sum(np.abs(msurf[near]) > 1e-3 * np.abs(msurf).max())),
    )


def main():
    rows = []
    print("ratio = integral(mdot_vol)dx / (rho_v * exact speed); 1.0 is correct. mean [min, max] over 16 offsets")
    print(f"{'N':>5} {'dx[mm]':>7} {'T':>9} {'kernel eq (library)':>28} {'kernel |grad phi|':>26} {'wrap':>8} {'nodes':>5}")
    for clamp in (True, False):
        for nx in (50, 100, 200, 400, 800):
            vals = [evaluate(nx, 30.0, off, clamp) for off in np.linspace(0, 1, 16, endpoint=False)]
            eq = np.array([v["eq"] for v in vals]); gr = np.array([v["grad"] for v in vals])
            wr = np.array([v["wrap"] for v in vals]); nn = max(v["nodes_nonzero"] for v in vals)
            tag = "clamped" if clamp else "unclamped"
            print(f"{nx:5d} {0.2 / nx * 1e3:7.3f} {tag:>9}   {eq.mean():.4f} [{eq.min():.4f}, {eq.max():.4f}]"
                  f"   {gr.mean():.4f} [{gr.min():.4f}, {gr.max():.4f}]  {wr.mean():8.4f} {nn:5d}")
            rows.append(dict(N=nx, dx=0.2 / nx, T=tag, eq_mean=eq.mean(), eq_min=eq.min(), eq_max=eq.max(),
                             grad_mean=gr.mean(), grad_min=gr.min(), grad_max=gr.max(), wrap_mean=wr.mean(),
                             nodes_nonzero=nn))
    print("\nInterface-thickness sweep (clamped, N = 400): predicted ratio dx/(4 eps) if the surface rate is node-localised")
    sweep = []
    for r in (1.0, 1.5, 2.0, 3.0, 4.0):
        vals = [evaluate(400, 30.0, off, True, eps_over_dx=r) for off in np.linspace(0, 1, 16, endpoint=False)]
        eq = np.array([v["eq"] for v in vals])
        print(f"  eps/dx = {r:3.1f}:  ratio {eq.mean():.4f} [{eq.min():.4f}, {eq.max():.4f}]   dx/(4 eps) = {1 / (4 * r):.4f}")
        sweep.append(dict(eps_over_dx=r, eq_mean=eq.mean(), eq_min=eq.min(), eq_max=eq.max(), predicted=1 / (4 * r)))
    save("closure_unit.json", dict(description=__doc__, t_nominal=30.0, eps_over_dx=1.5, rows=rows, eps_sweep=sweep))


if __name__ == "__main__":
    main()
