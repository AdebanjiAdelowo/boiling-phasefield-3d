"""Opt-in two-sided cut-cell thermal operator for a cylindrical (radially symmetric) front.

EXPERIMENTAL, M18a. Verified only as an isolated operator with prescribed motion
(docs/audit/MILESTONE_18A_DERIVATION.md). Nothing else in the package uses it.

Annulus R_in <= r <= R_out with uniform cells of width dr. Phase 0 occupies
R_in < r < s and carries the signed volumetric latent heat H (inner minus outer
enthalpy); phase 1 occupies s < r < R_out. Inventories are sensible energies per
radian and unit length, E = C * integral((T - T_sat) r dr), on full cells. All heat
flows are F = r q per radian, positive along +r.

Distances are taken in l = ln r between area-weighted log-means, so every face
flow F = -k (theta_b - theta_a) / (lbar_b - lbar_a) is exact for the steady
profiles theta = A ln r + B. The interface control volume (ICV) merges a cut cell
thinner than alpha_min * dr with its wall-side neighbour, as in the planar M4
operator, and the ICV energy is re-shared after motion with the mean-preserving
profile proportional to |ln(r / s)|, which vanishes at the front.
"""
from dataclasses import dataclass

import numpy as np


def _offset(a, b):
    """Area-weighted mean of ln(r / a) over [a, b] (stable for b - a << a)."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    h = b - a
    return b * b * np.log1p(h / a) / (h * (2 * a + h)) - 0.5


def _dlog(x, y):
    """ln(y / x) computed stably."""
    return np.log1p((np.asarray(y, float) - x) / x)


def _area(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return (b - a) * (b + a) / 2


_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)


def _shares(a, b, s):
    """Integral over [a, b] of |ln(r / s)| r dr, with a <= b on one side of s.

    The integrand is nonnegative. Eight-point Gauss-Legendre quadrature of the
    log1p form keeps every share nonnegative and proportional to its width, even
    for round-off slivers next to the front (a difference of primitives would not).
    """
    a = np.asarray(a, float)[:, None]
    b = np.asarray(b, float)[:, None]
    r = (a + b) / 2 + (b - a) / 2 * _GL_X
    return ((b - a) / 2 * (_GL_W * r * np.abs(np.log1p((r - s) / s)))).sum(axis=1)


def _distribute(total, w):
    """Shares of `total` proportional to w, summing to `total` exactly up to one rounding."""
    out = total * w / w.sum()
    i = int(np.argmax(w))
    out[i] += total - out.sum()
    return out


@dataclass(frozen=True)
class RadialStep:
    sensible: np.ndarray          # (2, N) per radian per unit length
    wall_flow: tuple              # F at R_in and R_out, along +r
    interface_flow: tuple         # F at s- (phase 0) and s+ (phase 1), along +r
    interface_flux: tuple         # q = F / s
    velocity: float               # ds/dt = (F0 - F1) / (H s)
    motion_mismatch: float        # H (s'^2 - s^2)/2 - dt (F0 - F1)
    local_residual: float
    groups: tuple                 # first ICV cell of phase 0, last ICV cell + 1 of phase 1
    positivity_margin: float      # 1 - max explicit diagonal coefficient sum (>= 0 required)


class RadialTwoSidedStefan:
    def __init__(self, r_in, r_out, cells, conductivity, capacity, latent, alpha_min=0.5):
        params = (r_in, r_out - r_in, *conductivity, *capacity)
        if (cells < 4 or len(conductivity) != 2 or len(capacity) != 2
                or not all(np.isfinite(v) and v > 0 for v in params) or not np.isfinite(latent) or latent == 0
                or not 0 < alpha_min <= 1):
            raise ValueError("Expected 0 < r_in < r_out, positive properties and nonzero latent heat")
        self.r_in, self.r_out, self.cells = float(r_in), float(r_out), int(cells)
        self.faces = r_in + (r_out - r_in) * np.arange(cells + 1) / cells
        self.dr = (r_out - r_in) / cells
        self.k = tuple(map(float, conductivity))
        self.c = tuple(map(float, capacity))
        self.latent = float(latent)
        self.alpha_min = alpha_min
        a, b = self.faces[:-1], self.faces[1:]
        self.cell_area = _area(a, b)
        self.cell_offset = _offset(a, b)        # lbar_i - ln a_i

    # ── geometry ────────────────────────────────────────────────────────────
    def groups(self, s):
        """(j0, j1): phase-0 ICV is [faces[j0], s]; phase-1 ICV is [s, faces[j1]]."""
        j0 = int(np.floor((s - self.r_in) / self.dr - self.alpha_min))
        m = int(np.floor((self.r_out - s) / self.dr - self.alpha_min))
        if j0 < 1 or m < 1:
            raise ValueError("Interface control volume reached a wall cell")
        return j0, self.cells - m

    def _dist(self, xa, oa, xb, ob):
        """lbar_b - lbar_a for points/means anchored at xa, xb with log offsets oa, ob."""
        return _dlog(xa, xb) + ob - oa

    # ── step ────────────────────────────────────────────────────────────────
    def advance(self, sensible, s, s_new, dt, wall_temperature):
        if sensible.shape != (2, self.cells):
            raise ValueError("Expected two inventories on the radial grid")
        if not (self.r_in < s < self.r_out and self.r_in < s_new < self.r_out) or dt <= 0:
            raise ValueError("Interface must stay inside the annulus and dt must be positive")
        f, A, off = self.faces, self.cell_area, self.cell_offset
        j0, j1 = self.groups(s)
        out = np.zeros_like(sensible, dtype=float)
        coeff = []

        # Phase 0: wall at R_in, full cells 0..j0-1, ICV [f[j0], s].
        k, c = self.k[0], self.c[0]
        e = sensible[0]
        theta = e[:j0] / (c * A[:j0])
        aG = _area(f[j0], s)
        oG = _offset(f[j0], s)
        thG = e[j0:].sum() / (c * aG)
        flows = np.empty(j0 + 2)               # wall, j0-1 interior faces, F_in, F_interface
        flows[0] = -k * (theta[0] - wall_temperature[0]) / self._dist(f[0], 0.0, f[0], off[0])
        d_int = self._dist(f[:j0 - 1], off[:j0 - 1], f[1:j0], off[1:j0])
        flows[1:j0] = -k * (theta[1:] - theta[:-1]) / d_int
        d_in = self._dist(f[j0 - 1], off[j0 - 1], f[j0], oG)
        flows[j0] = -k * (thG - theta[-1]) / d_in
        d_g = self._dist(f[j0], oG, s, 0.0)
        flows[j0 + 1] = -k * (0.0 - thG) / d_g
        new0 = e.copy()
        new0[:j0] = e[:j0] + dt * (flows[:j0] - flows[1:j0 + 1])
        icv0 = e[j0:].sum() + dt * (flows[j0] - flows[j0 + 1])
        wall0, F0 = flows[0], flows[j0 + 1]
        # Explicit diagonal coefficients (positivity): cell i loses theta_i through both faces.
        dwall = self._dist(f[0], 0.0, f[0], off[0])
        inv_d = np.concatenate(([1 / dwall], 1 / d_int, [1 / d_in]))
        coeff.append(np.max(dt * k / (c * A[:j0]) * (inv_d[:-1] + inv_d[1:])))
        coeff.append(dt * k / (c * aG) * (1 / d_in + 1 / d_g))
        res0 = max(np.max(np.abs(new0[:j0] - e[:j0] - dt * (flows[:j0] - flows[1:j0 + 1])), initial=0.0),
                   abs(icv0 - e[j0:].sum() - dt * (flows[j0] - flows[j0 + 1])))

        # Phase 1: ICV [s, f[j1]], full cells j1..N-1, wall at R_out.
        k, c = self.k[1], self.c[1]
        e = sensible[1]
        n = self.cells
        theta = e[j1:] / (c * A[j1:])
        aH = _area(s, f[j1])
        oH = _offset(s, f[j1])
        thH = e[:j1].sum() / (c * aH)
        g = np.empty(n - j1 + 2)               # interface, F_out, interior faces, wall
        d_h = self._dist(s, 0.0, s, oH)
        g[0] = -k * (thH - 0.0) / d_h
        d_out = self._dist(s, oH, f[j1], off[j1])
        g[1] = -k * (theta[0] - thH) / d_out
        d_int1 = self._dist(f[j1:n - 1], off[j1:n - 1], f[j1 + 1:n], off[j1 + 1:n])
        g[2:n - j1 + 1] = -k * (theta[1:] - theta[:-1]) / d_int1
        dwall1 = self._dist(f[n - 1], off[n - 1], f[n], 0.0)
        g[n - j1 + 1] = -k * (wall_temperature[1] - theta[-1]) / dwall1
        new1 = e.copy()
        new1[j1:] = e[j1:] + dt * (g[1:n - j1 + 1] - g[2:])
        icv1 = e[:j1].sum() + dt * (g[0] - g[1])
        F1, wall1 = g[0], g[-1]
        inv_d1 = np.concatenate(([1 / d_out], 1 / d_int1, [1 / dwall1]))
        coeff.append(np.max(dt * k / (c * A[j1:]) * (inv_d1[:-1] + inv_d1[1:])))
        coeff.append(dt * k / (c * aH) * (1 / d_h + 1 / d_out))
        res1 = max(np.max(np.abs(new1[j1:] - e[j1:] - dt * (g[1:n - j1 + 1] - g[2:])), initial=0.0),
                   abs(icv1 - e[:j1].sum() - dt * (g[0] - g[1])))
        margin = 1.0 - max(coeff)
        if margin < -1e-12:
            raise ValueError("Time step exceeds the radial positivity limit")

        # Remap both ICVs onto the new geometry with |ln(r/s')| profiles.
        k0, k1 = self.groups(s_new)
        start = min(j0, k0)
        total = icv0 + new0[start:j0].sum()
        new0[start:] = 0.0
        hi = int(np.ceil((s_new - self.r_in) / self.dr))
        lo_f, hi_f = f[start:hi], np.minimum(f[start + 1:hi + 1], s_new)
        new0[start:hi] = _distribute(total, _shares(lo_f, hi_f, s_new))
        stop = max(j1, k1)
        total = icv1 + new1[j1:stop].sum()
        new1[:stop] = 0.0
        lo = int(np.floor((s_new - self.r_in) / self.dr))
        lo_f, hi_f = np.maximum(f[lo:stop], s_new), f[lo + 1:stop + 1]
        new1[lo:stop] = _distribute(total, _shares(lo_f, hi_f, s_new))
        out[0], out[1] = new0, new1

        jump = F0 - F1
        return RadialStep(out, (float(wall0), float(wall1)), (float(F0), float(F1)), (F0 / s, F1 / s),
                          jump / (self.latent * s), self.latent * (s_new**2 - s**2) / 2 - dt * jump,
                          float(max(res0, res1)), (j0, j1), float(margin))

    def step_limit(self, s, safety=1.0):
        """Largest dt with nonnegative explicit diagonal coefficients at geometry s (by bisection)."""
        zero = np.zeros((2, self.cells))
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            try:
                ok = self.advance(zero, s, s, mid, (0.0, 0.0)).positivity_margin >= 0
            except ValueError:
                ok = False
            lo, hi = (mid, hi) if ok else (lo, mid)
        return safety * lo

    def total_energy(self, sensible, s):
        return float(sensible.sum() + self.latent * s * s / 2)
