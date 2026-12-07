"""M18c radial (cylindrical) conservative Allen-Cahn transport, audit-harness implementation.

Convention: phi = 1 in the inner phase, phi(r) = 1/2 [1 + tanh(d / (2 eps))] with d = c - r, i.e.
phi = 1 / (1 + exp((r - c) / eps)). Per radian and unit length, with cell areas A_i = (r_{i+1}^2 - r_i^2)/2:

    A_i dphi_i/dt = r_{i+1} J_{i+1} - r_i J_i + A_i S_i,   J = gamma (eps phi_r - phi (1 - phi) sign(phi_r)),

with J = 0 at both walls. This is the planar M5 conservative Allen-Cahn flux (`phase_rhs_batch`)
with face-area weights r_f. Phase mass M = sum phi_i A_i; mass-equivalent front s_V^2 = R_in^2 + 2 M.
Not a src/ module: M18c keeps src/ unchanged.
"""
import numpy as np
from scipy.special import expit, logit

GX, GW = np.polynomial.legendre.leggauss(32)


def logistic(r, c, eps):
    return expit((c - np.asarray(r, float)) / eps)


def cell_averages(faces, c, eps):
    """Exact (32-point Gauss-Legendre) area-weighted cell averages of the logistic profile."""
    a, b = faces[:-1, None], faces[1:, None]
    r = (a + b) / 2 + (b - a) / 2 * GX
    integral = ((b - a) / 2 * GW * logistic(r, c, eps) * r).sum(axis=1)
    return integral / ((faces[1:] ** 2 - faces[:-1] ** 2) / 2)


class RadialPhase:
    def __init__(self, faces, eps, gamma):
        self.f = np.asarray(faces, float)
        self.dr = self.f[1] - self.f[0]
        self.A = (self.f[1:] - self.f[:-1]) * (self.f[1:] + self.f[:-1]) / 2
        self.centres = (self.f[1:] + self.f[:-1]) / 2
        self.eps, self.gamma = eps, gamma
        self.r_in = self.f[0]

    def initial(self, s_v):
        """Logistic cell averages whose mass-equivalent front equals s_v exactly (centre by bisection)."""
        lo, hi = s_v - 0.5, s_v + 0.5
        target = (s_v * s_v - self.r_in ** 2) / 2
        for _ in range(200):
            c = (lo + hi) / 2
            m = (cell_averages(self.f, c, self.eps) * self.A).sum()
            lo, hi = (c, hi) if m < target else (lo, c)
        return cell_averages(self.f, (lo + hi) / 2, self.eps), (lo + hi) / 2

    def transport(self, phi):
        """Allen-Cahn part of dphi/dt (cell averages)."""
        dphi = (phi[1:] - phi[:-1]) / self.dr
        pf = (phi[1:] + phi[:-1]) / 2
        mag = np.sqrt(dphi ** 2 + 1e-14)
        J = self.gamma * (self.eps * dphi - pf * (1 - pf) / mag * dphi)
        flow = self.f[1:-1] * J
        out = np.zeros_like(phi)
        out[:-1] += flow
        out[1:] -= flow
        return out / self.A

    def source(self, phi, mass_rate, s_thermal=None, normalisation="area"):
        """Logistic-kernel source delivering d(sum phi A)/dt = mass_rate (= s ds/dt per radian).

        "area":   S = mass_rate * w / sum(w A)           (exact mass delivery in cylinders)
        "planar": S = (mass_rate / s) * w / (dr sum w)   (the planar M5-M16 rule with ds/dt = mass_rate/s)
        """
        w = phi * (1 - phi)
        if normalisation == "area":
            return mass_rate * w / (w * self.A).sum()
        return (mass_rate / s_thermal) * w / (self.dr * w.sum())

    def mass(self, phi):
        return float((phi * self.A).sum())

    def s_v(self, phi):
        return float(np.sqrt(self.r_in ** 2 + 2 * self.mass(phi)))

    def fronts(self, phi):
        """(mass-equivalent, half-height, local logit) fronts; None if the 1/2 crossing is not unique."""
        idx = np.flatnonzero(np.diff(phi >= 0.5))
        if len(idx) != 1:
            return self.s_v(phi), None, None, len(idx)
        i = idx[0]
        lo, up = phi[i], phi[i + 1]
        x = self.centres[i]
        half = x + self.dr * (lo - 0.5) / (lo - up)
        zl, zu = logit(np.clip([lo, up], 1e-300, 1 - 1e-16))
        lg = x + self.dr * zl / (zl - zu)
        return self.s_v(phi), float(half), float(lg), 1

    def shape_deviation(self, phi):
        """max |phi - mass-matched logistic averages| (profile deformation)."""
        ref, _ = self.initial(self.s_v(phi))
        return float(np.max(abs(phi - ref)))


def offset_exact(c, eps):
    """Continuum s_V - c for an untruncated logistic: s_V^2 = c^2 + pi^2 eps^2 / 3."""
    return np.sqrt(c * c + np.pi ** 2 * eps ** 2 / 3) - c


def offset_quadrature(c, eps, width=40.0, pieces=400):
    """Independent numerical s_V - c by composite Gauss-Legendre over [c - width eps, c + width eps]."""
    r_in, r_out = max(c - width * eps, 0.0), c + width * eps
    f = np.linspace(r_in, r_out, pieces + 1)
    a, b = f[:-1, None], f[1:, None]
    r = (a + b) / 2 + (b - a) / 2 * GX
    m = ((b - a) / 2 * GW * logistic(r, c, eps) * r).sum()
    return float(np.sqrt(r_in ** 2 + 2 * m) - c)
