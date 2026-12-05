"""KD-3 EXPOSURE CHECK in 2-D (labelled diagnostic, not a gate). Nothing in src/ is changed.

    .venv/bin/python -m scripts.heatflux_audit.kd3_bubble_2d

Code reading (recorded before running): `ac_rhs_2d` and `ac_rhs_3d` in src/phase_field.py use
|grad phi| = sqrt(phi_x^2 + phi_y^2 [+ phi_z^2] + 1e-14), the same absolute regularisation (in 1/m^2)
as `stefan1d.phase_rhs_1d`, so sharpening is attenuated wherever |grad phi| < ~1e-7 1/m.

Case: the existing 2-D prescribed-growth bubble exactly as in `examples/bubble_2d.py` and the golden
test in `tests/test_bubble_convergence.py` (Lx = Ly = 0.01 m, dt = 5e-6 s, t_end = 0.008 s,
rho_l = 1000, rho_v = 1, mu = 1e-3, sigma = 0, mdot = 0.1, R0 = 1 mm, defaults for eps and gamma),
on N = 32 and N = 64 (the two golden grids). One run per grid, over the README run length.

Recorded every 20 steps (0.1 ms), from the callback state (phi after the [0, 1] clip):
  - far-field region F(t) = { r >= R_ana(t) + 2.5 mm }, R_ana = R0 + (mdot/rho_v) t, r measured
    from the domain centre (fixed physical offset, so the region exists on both grids);
  - m(t) = max phi over F, phi at the corner cell (largest r), and the sum of phi*dA over F;
  - the ratio of m(t) to the translated initial profile 0.5(1 - tanh((r - R_ana)/(2 eps))) at the
    same cell ("excess over the translated tail");
  - the number of interior local maxima of phi along the diagonal from the centre to the corner;
  - the fraction of F where |grad phi| < 1e-7 1/m (where the regularisation dominates);
  - the final bubble radius, checked against the golden value (confirms the route is unchanged).

Classification of m(t), fixed before running, over the second half of the record (4-8 ms):
  - decaying     if m(8 ms) < m(4 ms);
  - saturating   otherwise, if m grows by less than 5 % over the last 2 ms;
  - exponential  otherwise, if ln m against t has R^2 >= 0.99 and a higher R^2 than ln m against ln t;
  - algebraic    otherwise, if ln m against ln t has R^2 >= 0.99;
  - unclassified otherwise.
The exponential rate and algebraic exponent (with R^2) are reported regardless. This run does not
attribute the far-field level to the regularisation (no counterfactual is run); the
regularisation-active fraction is reported as context only.
"""
import json
from pathlib import Path
from time import process_time

import numpy as np
from scipy import stats

from src.diagnostics import bubble_radius_2d
from src.operators import grad_x_2d, grad_y_2d
from src.params import SimParams
from src.solver import run_2d

GOLDEN_R_NUM = {32: 0.001986348189872809, 64: 0.0018500297037241154}
OFFSET = 2.5e-3
R0 = 1e-3
OUT = Path(__file__).parent / "results" / "kd3_bubble_2d.json"


def _fits(t, m):
    t, m = np.asarray(t), np.asarray(m)
    half = t >= t[-1] / 2
    lt, lm, ltt = t[half], np.log(m[half]), np.log(t[half])
    e = stats.linregress(lt, lm)
    a = stats.linregress(ltt, lm)
    m_half, m_end = m[half][0], m[-1]
    last2 = t >= t[-1] - 2e-3
    growth_last2 = m[-1] / m[last2][0]
    if m_end < m_half:
        cls = "decaying"
    elif growth_last2 < 1.05:
        cls = "saturating"
    elif e.rvalue ** 2 >= 0.99 and e.rvalue ** 2 > a.rvalue ** 2:
        cls = "exponential"
    elif a.rvalue ** 2 >= 0.99:
        cls = "algebraic"
    else:
        cls = "unclassified"
    return dict(classification=cls, exp_rate_per_s=e.slope, exp_r2=e.rvalue ** 2,
                alg_exponent=a.slope, alg_r2=a.rvalue ** 2,
                growth_over_second_half=float(m_end / m_half), growth_last_2ms=float(growth_last2))


def run(N):
    p = SimParams(Nx=N, Ny=N, Lx=0.01, Ly=0.01, dt=5e-6, t_end=0.008, save_every=20,
                  rho_l=1000.0, rho_v=1.0, mu_l=1e-3, mu_v=1e-3, sigma=0.0,
                  mode="prescribed", mdot_surf=0.1)
    x = np.linspace(0, p.Lx, p.Nx, endpoint=False)
    y = np.linspace(0, p.Ly, p.Ny, endpoint=False)
    X, Y = np.meshgrid(x, y)
    r = np.sqrt((X - p.Lx / 2) ** 2 + (Y - p.Ly / 2) ** 2)
    phi0 = 0.5 * (1 - np.tanh((r - R0) / (2 * p.eps)))
    corner = np.unravel_index(np.argmax(r), r.shape)
    c = N // 2
    diag = [(c - k, c - k) for k in range(c + 1)]  # centre (c, c) to corner (0, 0) = largest r
    dA = p.dx * p.dy
    rec = []

    def record(step, t, phi):
        R_ana = R0 + p.mdot_surf / p.rho_v * t
        F = r >= R_ana + OFFSET
        tail = 0.5 * (1 - np.tanh((r - R_ana) / (2 * p.eps)))
        g = np.sqrt(grad_x_2d(phi, p.dx) ** 2 + grad_y_2d(phi, p.dy) ** 2)
        idx = np.argmax(np.where(F, phi, -1.0))
        line = np.array([phi[i, j] for i, j in diag])
        nmax = int(np.sum((line[1:-1] > line[:-2]) & (line[1:-1] > line[2:])))
        rec.append(dict(step=int(step), t=float(t), far_max=float(phi.flat[idx]),
                        far_max_r=float(r.flat[idx]),
                        far_max_over_translated_tail=float(phi.flat[idx] / tail.flat[idx]),
                        corner_phi=float(phi[corner]), corner_translated_tail=float(tail[corner]),
                        far_integral=float(np.sum(phi[F]) * dA), far_cells=int(F.sum()),
                        far_min=float(phi[F].min()),
                        diagonal_local_maxima=nmax,
                        far_frac_grad_below_1e7=float(np.mean(g[F] < 1e-7))))

    record(0, 0.0, phi0)
    t0 = process_time()
    res = run_2d(p, phi0, callback=lambda s, t, st: record(s + 1, (s + 1) * p.dt, st["phi"]))
    cpu = process_time() - t0
    if rec[-1]["step"] != int(round(p.t_end / p.dt)):
        record(int(round(p.t_end / p.dt)), res["t"], res["phi"])
    R_num = bubble_radius_2d(res["phi"], p.dx, p.dy)
    ts = [q["t"] for q in rec if q["t"] > 0]
    ms = [q["far_max"] for q in rec if q["t"] > 0]
    return dict(N=N, eps=p.eps, gamma=p.gamma, dx=p.dx, cpu_s=cpu,
                R_num=R_num, golden=GOLDEN_R_NUM[N], golden_match=bool(R_num == GOLDEN_R_NUM[N]),
                golden_rel_diff=abs(R_num - GOLDEN_R_NUM[N]) / GOLDEN_R_NUM[N],
                fits=_fits(ts, ms), records=rec)


def main():
    out = dict(description=__doc__.strip().splitlines()[0],
               regularisation_check=dict(ac_rhs_2d="sqrt(phi_x^2 + phi_y^2 + 1e-14)",
                                         ac_rhs_3d="sqrt(phi_x^2 + phi_y^2 + phi_z^2 + 1e-14)",
                                         phase_rhs_1d="sqrt(phi_f^2 + 1e-14)", same_absolute=True),
               far_field_offset_m=OFFSET, runs={})
    for N in (32, 64):
        out["runs"][str(N)] = run(N)
        q = out["runs"][str(N)]
        print(N, q["fits"], q["records"][0]["far_max"], q["records"][-1]["far_max"], q["cpu_s"])
    OUT.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
