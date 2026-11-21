"""Experimental sharp-interface moving cut-cell thermal operator (M4).

SHARP-INTERFACE BENCHMARK OPERATOR. This is a conservative finite-volume
discretisation of the one-phase planar Stefan problem

    rho Cp d(theta)/dt = k d2(theta)/ds2   on 0 < s < delta(t),
    theta(0) = theta_w,  theta(delta) = 0,  rho h_lv d(delta)/dt = q_G = -k d(theta)/ds(delta-),

with saturated liquid beyond delta. It is not a discretisation of the
diffuse-interface temperature equations (9)-(11) of Roccon (2025); see
docs/audit/MILESTONE_4_DERIVATION.md for the derivation, the conservation
identity and the relation between the two models.

Representation, per unit wall area on one half-domain of uniform cells
[i dx, (i+1) dx]:

* ``theta[i]`` is the FULL-cell average superheat, so the sensible energy of
  cell i is rho Cp dx theta[i]. Liquid cells beyond the front hold zero.
* The interface control volume (ICV) is [j dx, delta] with
  j = floor(delta/dx - alpha_min), so its vapour volume V lies in
  [alpha_min dx, (1 + alpha_min) dx). This is conservative cell merging: a
  cut cell thinner than alpha_min dx is merged with its upstream neighbour.
* The ICV mean superheat is theta_G = dx sum_{m >= j} theta[m] / V and is
  located at the ICV centroid, V/2 from the interface.

Fluxes (W/m^2, positive away from the wall):

    q_w      = k (theta_w - theta[0]) / (dx/2)
    F_{m+1/2} = k (theta[m] - theta[m+1]) / dx            interior faces
    F_in     = k (theta[j-1] - theta_G) / ((dx + V)/2)     into the ICV
    q_G      = k theta_G / (V/2)                           Dirichlet theta=0 at delta

One explicit Euler step updates the interior energies with the face fluxes and
the ICV energy with F_in - q_G, advances delta by dt q_G/(rho h_lv), and
redistributes the ICV energy over its new cells using the mean-preserving
linear profile that vanishes at the interface. All steps are exact energy
transfers, so

    sum(rho Cp dx theta) + rho h_lv delta  changes by exactly dt q_w

up to round-off. No clipping or post-hoc correction is applied.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import erf


@dataclass
class CutCellFluxes:
    j: int
    volume: float
    theta_icv: float
    q_wall: float
    faces: np.ndarray        # length j + 1: q_w, interior faces, F_in
    q_interface: float


class CutCellStefan1D:
    """Moving cut-cell operator on one half-domain (wall at s = 0)."""

    def __init__(self, dx, k, rho_cp, rho_h, wall_superheat, alpha_min=0.5):
        if not 0 < alpha_min <= 1:
            raise ValueError("alpha_min must lie in (0, 1]")
        self.dx, self.k, self.rho_cp, self.rho_h = dx, k, rho_cp, rho_h
        self.theta_w = wall_superheat
        self.alpha_min = alpha_min

    # ── geometry ─────────────────────────────────────────────────────────────
    def control_volume(self, delta):
        """Index j of the first ICV cell and the ICV vapour volume."""
        j = int(np.floor(delta / self.dx - self.alpha_min))
        if j < 1:
            raise ValueError("Interface control volume reached the wall cell")
        return j, delta - j * self.dx

    def local_step_limit(self, volume=None):
        """Largest dt keeping the ICV update a convex combination (positivity)."""
        V = self.alpha_min * self.dx if volume is None else volume
        d = 0.5 * (self.dx + V)
        return self.rho_cp * V / (self.k * (1.0 / d + 2.0 / V))

    # ── fluxes ───────────────────────────────────────────────────────────────
    def fluxes(self, theta, delta):
        dx, k = self.dx, self.k
        j, V = self.control_volume(delta)
        theta_icv = dx * theta[j:].sum() / V
        inner = theta[:j]
        faces = np.empty(j + 1)
        faces[0] = k * (self.theta_w - inner[0]) / (0.5 * dx)
        faces[1:j] = k * (inner[:-1] - inner[1:]) / dx
        faces[j] = k * (inner[-1] - theta_icv) / (0.5 * (dx + V))
        q_interface = k * theta_icv / (0.5 * V)
        return CutCellFluxes(j, V, theta_icv, faces[0], faces, q_interface)

    # ── update ───────────────────────────────────────────────────────────────
    def advance(self, theta, delta, dt, delta_new=None, fluxes=None):
        """One conservative explicit step.

        ``delta_new`` lets a coupled caller supply the interface position
        (for example the conservative phase-field vapour volume). If omitted
        it is delta + dt q_G / (rho h_lv). Returns (theta_new, delta_new, fluxes,
        events) where events counts ICV splits and merges.
        """
        f = self.fluxes(theta, delta) if fluxes is None else fluxes
        dx, c = self.dx, self.rho_cp
        j = f.j
        if delta_new is None:
            delta_new = delta + dt * f.q_interface / self.rho_h
        energy = c * dx * theta                       # J/m^2 per cell
        new = np.zeros_like(theta)
        new[:j] = energy[:j] + dt * (f.faces[:-1] - f.faces[1:])
        icv_energy = energy[j:].sum() + dt * (f.faces[-1] - f.q_interface)

        j_new, _ = self.control_volume(delta_new)
        start = min(j, j_new)
        if j_new < j:                                  # retreat: merge upstream cells
            icv_energy += new[j_new:j].sum()
            new[j_new:j] = 0.0
        new[start:] = 0.0
        new[start:] = self.redistribute(icv_energy, start, delta_new, theta.size)[start:]
        return new / (c * dx), delta_new, f, dict(split=max(j_new - j, 0), merge=max(j - j_new, 0))

    def redistribute(self, energy, start, delta, n):
        """Share energy over [start dx, delta] with the linear profile vanishing at delta."""
        dx = self.dx
        out = np.zeros(n)
        V = delta - start * dx
        stop = int(np.ceil(delta / dx))
        if stop > n:
            raise ValueError("Interface left the half-domain")
        r_hi = delta - dx * np.arange(start, stop)
        r_lo = np.maximum(r_hi - dx, 0.0)
        shares = energy * (r_hi**2 - r_lo**2) / V**2
        # The shares telescope to `energy`; give the round-off remainder to the
        # largest (upstream) share so a near-empty cut cell cannot change sign.
        shares[0] = energy - shares[1:].sum()
        out[start:stop] = shares
        return out

    # ── accounting helpers ───────────────────────────────────────────────────
    def sensible(self, theta):
        return self.rho_cp * self.dx * float(np.sum(theta))

    def total_energy(self, theta, delta):
        return self.sensible(theta) + self.rho_h * delta


def similarity_cell_averages(ref, dx, n, t):
    """Exact full-cell averages of the similarity superheat on [i dx, (i+1) dx]."""
    s = 2.0 * np.sqrt(ref.alpha * t)
    delta = float(ref.delta(t))
    lo = dx * np.arange(n)
    hi = np.minimum(lo + dx, delta)
    hi = np.maximum(hi, lo)

    def antiderivative(x):
        z = x / s
        integral_erf = s * (z * erf(z) + np.exp(-z * z) / np.sqrt(np.pi))
        return ref.dT * (x - integral_erf / erf(ref.xi))

    return (antiderivative(hi) - antiderivative(lo)) / dx


# ── M5 additions: standard initialisation and phase-source kernels ──────────
# These do not alter CutCellStefan1D. They are the prospective M5 standard for
# future cut-cell runs; the M3/M4 cell-centre arrays remain reproducible.

INITIALIZATIONS = ("cell_average", "cell_centre")


def mirrored_initial_temperature(p, ref, x, t, initialization="cell_average"):
    """Initial temperature on the mirrored grid at similarity time t.

    "cell_average" (M5 standard for cut-cell runs) gives the exact finite-volume
    average of the similarity superheat over each full cell, zero beyond the
    front. "cell_centre" gives the M3/M4 point values at cell centres.
    """
    if initialization == "cell_centre":
        return ref.temperature(np.abs(x), t)
    if initialization != "cell_average":
        raise ValueError(f"initialization must be one of {INITIALIZATIONS}")
    averages = similarity_cell_averages(ref, p.dx, p.Nx // 2, t)
    return p.T_sat + averages[np.floor(np.abs(x) / p.dx).astype(int)]


SOURCE_KERNELS = ("central", "logistic")


def source_kernel(a, kind="central"):
    """Unnormalised interface-localisation weights on a half array.

    "central" is the M4 discrete |grad phi| weight |phi_{i+1} - phi_{i-1}|.
    "logistic" is phi (1 - phi), the equilibrium form of Roccon Eq. (2); for a
    translating sampled logistic it is proportional to the exact d(phi_i)/dt.
    Callers normalise so that dx * sum(M) equals the interface mass flux.
    """
    if kind == "central":
        w = np.zeros_like(a)
        w[..., 1:-1] = np.abs(a[..., 2:] - a[..., :-2])
        return w
    if kind == "logistic":
        return a * (1.0 - a)
    raise ValueError(f"kind must be one of {SOURCE_KERNELS}")
