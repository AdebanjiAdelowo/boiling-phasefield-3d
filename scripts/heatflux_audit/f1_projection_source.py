"""F1 DIAGNOSTIC (not a gate): integrated expansion source of the existing projection.

    .venv/bin/python -m scripts.heatflux_audit.f1_projection_source

Roccon (2025) Sec. 3.2 configuration (vapour at rest at the hot wall, liquid displaced towards an
outlet) at rho_v/rho_l = 0.1, with Roccon's own choice rho_l = 1, rho_v = 0.1. It evaluates, using
the existing library code unchanged:

1. the integral over x of the code's Eq. 2 volumetric rate `mdot_volumetric` (must equal m'');
2. the integral of the Eq. 3 / Eq. 18 source `mdot_vol * (1 - rho_v / rho_l)` exactly as in
   `flow.ns_step_2d`, against the exact jump of rho*u across the interface for this configuration,
   rho_l u_l (Roccon Eq. 28), and against the jump of rho*u for Roccon's Sec. 3.1 configuration
   (liquid at rest, vapour outflow), rho_v u_v;
3. one `flow.ns_step_2d` call from rest (sigma = 0, so w* = 0): the jump of w = rho*u across the
   interface that the existing periodic projection actually produces, and the domain integral of
   its source after the FFT zero-mode removal.

src/ is not modified. Nothing here is a verification gate.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf, expit

from ._common import save, stefan_params
from src.flow import ns_step_2d, rho
from src.operators import div_2d
from src.phase_field import mdot_volumetric


def main(r=0.1, t=0.5, nx=200):
    p = stefan_params(nx, rho_l=1.0, rho_v=r)               # Roccon 3.2: rho_l = 1, rho_v varied
    alpha = p.k_v / (p.rho_v * p.Cp_v)
    st = p.Cp_v * (p.T_wall - p.T_sat) / p.h_lv
    xi = brentq(lambda s: s * np.exp(s * s) * erf(s) - st / np.sqrt(np.pi), 1e-6, 2.0)
    delta = 2 * xi * np.sqrt(alpha * t)
    sdot = xi * np.sqrt(alpha / t)
    m2 = p.rho_v * sdot                                      # m'' [kg/m^2/s], vapour at rest
    u_l = (1 - p.rho_v / p.rho_l) * sdot                     # Roccon Eq. 28

    x = (np.arange(nx) + 0.5) * p.dx
    phi1 = expit((delta - x) / p.eps)                        # phi = 1 vapour (wall side), 0 liquid
    phi = np.repeat(phi1[None, :], p.Ny, axis=0)
    mdot = mdot_volumetric(phi, m2, p.eps)
    src = mdot * (1.0 - p.rho_v / p.rho_l)                   # verbatim from flow.ns_step_2d

    int_mdot = float(mdot[0].sum() * p.dx)
    int_src = float(src[0].sum() * p.dx)
    exact_32 = p.rho_l * u_l                                  # jump of rho*u, vapour at rest (3.2)
    exact_31 = m2 * (1 - p.rho_v / p.rho_l)                   # rho_v u_v with m'' = rho_l |V| (3.1)

    zero = np.zeros_like(phi)
    ux, uy, pres = ns_step_2d(phi, phi, zero, zero, mdot, p)
    w = rho(phi, p) * ux
    i_v = int(np.searchsorted(x, delta - 12 * p.eps))         # well inside the vapour
    i_l = int(np.searchsorted(x, delta + 12 * p.eps))         # well inside the liquid
    jump_w = float(w[0, i_l] - w[0, i_v])
    out = dict(
        label="F1 diagnostic, not a gate", rho_v=p.rho_v, rho_l=p.rho_l, ratio=r, t=t, nx=nx,
        eps=p.eps, xi=xi, delta=delta, sdot=sdot, m_flux=m2, u_l_exact=u_l,
        integral_mdot_vol=int_mdot, integral_mdot_over_m_flux=int_mdot / m2,
        integral_code_source=int_src,
        exact_rho_u_jump_sec32=exact_32, code_over_exact_sec32=int_src / exact_32,
        exact_rho_u_jump_sec31=exact_31, code_over_exact_sec31=int_src / exact_31,
        ns_step_jump_w=jump_w, ns_step_jump_w_over_exact_sec32=jump_w / exact_32,
        implied_u_l_from_ns_step=jump_w / p.rho_l, implied_u_l_over_exact=jump_w / p.rho_l / u_l,
        domain_integral_div_w=float(div_2d(rho(phi, p) * ux, rho(phi, p) * uy, p.dx, p.dy).sum() * p.dx * p.dy),
        domain_integral_source=float(src.sum() * p.dx * p.dy),
    )
    for k, v in out.items():
        print(f"{k:34s} {v}")
    save("f1_projection_source.json", dict(result=out))
    return out


if __name__ == "__main__":
    main()
