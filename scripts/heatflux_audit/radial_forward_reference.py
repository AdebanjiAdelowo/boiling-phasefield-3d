"""Independent forward solver for the matched-density cylindrical two-phase Stefan problem (M18b).

Phase 0 occupies R_in < r < s(t), phase 1 occupies s < r < R_out. Each is mapped to a fixed
interval: xi = (r - R_in)/(s - R_in) and eta = (r - s)/(R_out - s). The transformed equations

    T_t|xi  = alpha0 (T_xixi / W0^2 + T_xi / (r W0)) + xi s' T_xi / W0,          W0 = s - R_in
    T_t|eta = alpha1 (T_etaeta / W1^2 + T_eta / (r W1)) + (1 - eta) s' T_eta / W1, W1 = R_out - s

are discretised by Chebyshev Gauss-Lobatto collocation and integrated with Radau IIA. The front is a
state variable with H s s' = F0 - F1, where F = -k r T_r is the heat flow per radian per unit length
(2 pi F is the total radial heat flow per unit axial length; q = F / r is the local flux density).
Imports only the collocation helper from the M15 reference; nothing from src/.
"""
from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .forward_reference import lobatto


@dataclass(frozen=True)
class RadialProblem:
    conductivity: tuple
    capacity: tuple
    latent: float            # signed inner-minus-outer volumetric enthalpy
    r_in: float
    r_out: float
    start: float
    initial: tuple           # callables theta_j(r) at t = 0
    wall: tuple              # callables g_j(t)

    @property
    def diffusivity(self):
        return tuple(k / c for k, c in zip(self.conductivity, self.capacity))


class RadialForwardStefan:
    def __init__(self, problem, nodes=32):
        self.p = problem
        self.n = nodes
        self.z, self.d, self.w, self._coef = lobatto(nodes)
        self.d2 = self.d @ self.d
        self.m = nodes - 1

    def fields(self, y, t):
        p, m = self.p, self.m
        t0 = np.concatenate(([p.wall[0](t)], y[:m], [0.0]))
        t1 = np.concatenate(([0.0], y[m:2 * m], [p.wall[1](t)]))
        return t0, t1, y[2 * m]

    def _flows(self, t0, t1, s):
        p = self.p
        w0, w1 = s - p.r_in, p.r_out - s
        g0, g1 = self.d @ t0 / w0, self.d @ t1 / w1           # radial derivatives at nodes
        k0, k1 = p.conductivity
        return (-k0 * p.r_in * g0[0], -k0 * s * g0[-1], -k1 * s * g1[0], -k1 * p.r_out * g1[-1]), g0, g1

    def rhs(self, t, y):
        p = self.p
        t0, t1, s = self.fields(y, t)
        (fw0, f0, f1, fw1), g0, g1 = self._flows(t0, t1, s)
        a0, a1 = p.diffusivity
        w0, w1 = s - p.r_in, p.r_out - s
        r0, r1 = p.r_in + self.z * w0, s + self.z * w1
        speed = (f0 - f1) / (p.latent * s)
        dt0 = a0 * ((self.d2 @ t0) / w0**2 + g0 / r0) + self.z * speed * g0
        dt1 = a1 * ((self.d2 @ t1) / w1**2 + g1 / r1) + (1 - self.z) * speed * g1
        return np.concatenate((dt0[1:-1], dt1[1:-1], [speed, fw0, fw1, f0, f1]))

    def initial_state(self):
        p, m = self.p, self.m
        s = p.start
        return np.concatenate((p.initial[0](p.r_in + self.z[1:-1] * (s - p.r_in)),
                               p.initial[1](s + self.z[1:-1] * (p.r_out - s)), [s, 0, 0, 0, 0]))

    def jump(self, t, y):
        t0, t1, s = self.fields(y, t)
        (_, f0, f1, _), _, _ = self._flows(t0, t1, s)
        return f0 - f1

    def solve(self, horizon, rtol=1e-11, atol=1e-13):
        self.sol = solve_ivp(self.rhs, (0, horizon), self.initial_state(), method="Radau", rtol=rtol, atol=atol,
                             dense_output=True, events=lambda t, y: self.jump(t, y))
        if self.sol.status != 0:
            raise RuntimeError(self.sol.message)
        self.horizon = horizon
        return self

    # ── dense evaluation ────────────────────────────────────────────────────
    def state(self, t):
        return self.sol.sol(t)

    def position(self, t):
        return self.state(np.atleast_1d(t))[2 * self.m]

    def history(self, times):
        times = np.asarray(times, float)
        ys = self.state(times)
        p, m = self.p, self.m
        g0 = np.broadcast_to(np.asarray(p.wall[0](times), float), times.shape)
        g1 = np.broadcast_to(np.asarray(p.wall[1](times), float), times.shape)
        t0 = np.vstack((g0, ys[:m], np.zeros_like(times)))
        t1 = np.vstack((np.zeros_like(times), ys[m:2 * m], g1))
        s = ys[2 * m]
        w0, w1 = s - p.r_in, p.r_out - s
        k0, k1 = p.conductivity
        return dict(position=s,
                    wall0=-k0 * p.r_in * (self.d[0] @ t0) / w0, f0=-k0 * s * (self.d[-1] @ t0) / w0,
                    f1=-k1 * s * (self.d[0] @ t1) / w1, wall1=-k1 * p.r_out * (self.d[-1] @ t1) / w1,
                    wall_heat=ys[2 * m + 1:2 * m + 3], interface_heat=ys[2 * m + 3:])

    def coefficients(self, t):
        t0, t1, s = self.fields(self.state(t), t)
        return self._coef @ t0, self._coef @ t1, s

    def temperature(self, r, t):
        c0, c1, s = self.coefficients(t)
        p = self.p
        r = np.asarray(r, float)
        u0 = 2 * np.clip((r - p.r_in) / (s - p.r_in), 0, 1) - 1
        u1 = 2 * np.clip((r - s) / (p.r_out - s), 0, 1) - 1
        return np.where(r <= s, cheb.chebval(u0, c0), cheb.chebval(u1, c1))

    def _weighted(self, coef, lo, width):
        """Chebyshev series (in u on [-1,1]) of theta(u) * r(u) * dr/du for exact r-weighted integrals."""
        rpoly = cheb.Chebyshev([lo + width / 2, width / 2])        # r = lo + width (u + 1)/2
        return (cheb.Chebyshev(coef) * rpoly * (width / 2)).integ(lbnd=-1)

    def inventories(self, faces, t):
        """Exact per-cell integrals C int theta r dr of the collocation polynomials (J/(m rad))."""
        c0, c1, s = self.coefficients(t)
        p = self.p
        rows = []
        for j, (coef, lo, width) in enumerate(((c0, p.r_in, s - p.r_in), (c1, s, p.r_out - s))):
            prim = self._weighted(coef, lo, width)
            u = 2 * (np.clip(faces, lo, lo + width) - lo) / width - 1
            rows.append(p.capacity[j] * np.diff(prim(u)))
        return np.array(rows)

    def sensible(self, t):
        c0, c1, s = self.coefficients(t)
        p = self.p
        out = []
        for j, (coef, lo, width) in enumerate(((c0, p.r_in, s - p.r_in), (c1, s, p.r_out - s))):
            prim = self._weighted(coef, lo, width)
            out.append(p.capacity[j] * (prim(1.0) - prim(-1.0)))
        return np.array(out)

    def energy_residual(self, t):
        y = self.state(t)
        m = self.m
        s, s0 = y[2 * m], self.p.start
        return (self.sensible(t).sum() - self.sensible(0.0).sum() + self.p.latent * (s * s - s0 * s0) / 2
                - (y[2 * m + 1] - y[2 * m + 2]))

    def phase_residuals(self, t):
        y = self.state(t)
        m = self.m
        d = self.sensible(t) - self.sensible(0.0)
        return d - np.array([y[2 * m + 1] - y[2 * m + 3], y[2 * m + 4] - y[2 * m + 2]])

    def turns(self):
        out = []
        for t in self.sol.t_events[0]:
            if not 0 < t < self.horizon:
                continue
            f = lambda tau: self.jump(tau, self.state(tau))      # noqa: E731
            h = 1e-6
            a, b = f(t - h), f(t + h)
            if a * b < 0:
                root = brentq(f, t - h, t + h, xtol=1e-15, rtol=1e-15)
                out.append(dict(time=float(root), position=float(self.position(root)[0]),
                                sign_before=int(np.sign(a)), sign_after=int(np.sign(b)), slope=float((b - a) / (2 * h))))
        return out
