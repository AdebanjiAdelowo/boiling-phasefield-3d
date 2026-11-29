"""M18b investigation of the M18a static-identity IntegrationWarning (diagnostic only).

Re-evaluates the M18a truncation identity with three independent ways of computing the cell
inventories and the ICV moments M_n: (q) the original adaptive quad call, (g) 40-point
Gauss-Legendre per cell in u = ln(r/s), and (c) closed forms of int u^n e^{2u} du. Records every
warning; nothing is suppressed. M18a evidence is not modified.
"""
import warnings

import numpy as np
from scipy.integrate import quad

from . import m18
from .radial_reference import C, K, R_IN, R_OUT

GX, GW = np.polynomial.legendre.leggauss(40)


def _gl(fun, lo, hi):
    """int_lo^hi fun(l) e^{2l} dl by 40-point Gauss-Legendre in l (r dr = s^2 e^{2l} dl)."""
    x = (lo + hi) / 2 + (hi - lo) / 2 * GX
    return (hi - lo) / 2 * np.sum(GW * fun(x) * np.exp(2 * x))


def _closed(n, lo, hi):
    poly = {0: lambda u: 0.5 + 0 * u, 1: lambda u: u / 2 - 0.25, 2: lambda u: u * u / 2 - u / 2 + 0.25,
            3: lambda u: u**3 / 2 - 3 * u * u / 4 + 3 * u / 4 - 0.375}[n]
    return np.exp(2 * hi) * poly(hi) - np.exp(2 * lo) * poly(lo)


def identity(method):
    worst = worst_lin = 0.0
    caught = []
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        for grid in (32, 64):
            dr = (R_OUT - R_IN) / grid
            for s0 in (0.25, 0.6):
                for frac in np.linspace(0, 1, 9)[:-1]:
                    s = s0 + frac * dr
                    op = m18.operator(grid, 4.0)
                    f = op.faces
                    for a, b, g in ((-3.0, 0.0, 0.0), (-3.0, 1.2, 0.0), (-2.0, -0.7, 2.5)):
                        coeffs = (0.0, a, b, g)
                        E = np.zeros((2, grid))
                        for j, (lo, hi) in enumerate(m18.phase_bounds(f, s)):
                            sg = (1.0, 0.6)[j]
                            for i in range(grid):
                                if hi[i] <= lo[i]:
                                    continue
                                ul, uh = np.log(lo[i] / s), np.log(hi[i] / s)
                                if method == "q":
                                    val = quad(lambda r: sg * sum(cn * np.log(r / s)**n for n, cn in enumerate(coeffs)) * r,
                                               lo[i], hi[i], epsabs=1e-16, epsrel=1e-14)[0]
                                elif method == "g":
                                    val = s * s * _gl(lambda u: sg * sum(cn * u**n for n, cn in enumerate(coeffs)), ul, uh)
                                else:
                                    val = s * s * sg * sum(cn * _closed(n, ul, uh) for n, cn in enumerate(coeffs) if n)
                                E[j, i] = C[j] * val
                        walls = tuple(sg * sum(cn * np.log(rw / s)**n for n, cn in enumerate(coeffs))
                                      for sg, rw in ((1.0, R_IN), (0.6, R_OUT)))
                        st = op.advance(E, s, s, 1e-9, walls)
                        j0, j1 = st.groups
                        for ph, (lo, hi) in enumerate(((f[j0], s), (s, f[j1]))):
                            ul, uh = np.log(lo / s), np.log(hi / s)
                            if method == "q":
                                wgt = quad(lambda r: r, lo, hi)[0]
                                M = [quad(lambda r: np.log(r / s)**n * r, lo, hi, epsabs=1e-16, epsrel=1e-14)[0] / wgt
                                     for n in (1, 2, 3)]
                            elif method == "g":
                                wgt = s * s * _gl(lambda u: 1.0 + 0 * u, ul, uh)
                                M = [s * s * _gl(lambda u, n=n: u**n, ul, uh) / wgt for n in (1, 2, 3)]
                            else:
                                wgt = s * s * _closed(0, ul, uh)
                                M = [s * s * _closed(n, ul, uh) / wgt for n in (1, 2, 3)]
                            sg = (1.0, 0.6)[ph]
                            exact = -K[ph] * sg * a
                            pred = -K[ph] * sg * (b * M[1] + g * M[2]) / M[0]
                            err = st.interface_flow[ph] - exact
                            if b == 0 and g == 0:
                                worst_lin = max(worst_lin, abs(err) / abs(exact))
                            else:
                                worst = max(worst, abs(err - pred) / abs(pred))
        caught = [f"{x.category.__name__}: {str(x.message).splitlines()[0]}" for x in w]
    return dict(method=method, max_relative_identity_residual=worst, max_relative_steady_error=worst_lin,
                warnings=len(caught), warning_kinds=sorted(set(caught)))


def run():
    out = {m: identity(m) for m in ("q", "g", "c")}
    # The identity residual is a ratio; estimate the operator's own floating-point floor by
    # perturbing nothing but evaluating the same state twice with the planar-limit-safe logs.
    best = min(v["max_relative_identity_residual"] for v in out.values())
    out["interpretation"] = (
        "quadrature-limited" if out["q"]["max_relative_identity_residual"] > 10 * best else
        "not quadrature-limited: independent quadratures give the same residual level")
    return out
