"""Independent forward solver for the matched-density planar two-phase Stefan problem.

Front-fixing (Landau) transformation of each phase onto [0, 1], Chebyshev
Gauss-Lobatto collocation in space, and implicit Radau IIA time integration.
The interface position is a state variable advanced only by the Stefan
condition H s' = q1 - q2. Nothing here imports production code from `src/`.

Phase 1 (liquid, higher enthalpy) occupies 0 < x < s, phase 2 occupies
s < x < L. Temperatures are shifted so saturation is zero. Fluxes point
along +x.
"""
from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def lobatto(n):
    """Nodes on [0, 1] (ascending), first-derivative matrix and quadrature weights."""
    j = np.arange(n + 1)
    x = np.cos(np.pi * j / n)                    # Trefethen ordering, 1 -> -1
    c = np.where((j == 0) | (j == n), 2.0, 1.0) * (-1.0)**j
    dx = x[:, None] - x[None, :]
    d = np.outer(c, 1 / c) / (dx + np.eye(n + 1))
    d -= np.diag(d.sum(axis=1))
    z = (1 - x) / 2                              # ascending on [0, 1]
    dz = -2 * d                                  # d/dz = -2 d/dx
    # Clenshaw-Curtis weights by integrating each Lagrange cardinal function.
    vander = cheb.chebvander(2 * z - 1, n)
    coef = np.linalg.solve(vander, np.eye(n + 1))
    integ = cheb.chebint(coef, lbnd=-1)
    weights = (cheb.chebval(1.0, integ) - cheb.chebval(-1.0, integ)) / 2
    return z, dz, weights, coef


@dataclass(frozen=True)
class Problem:
    conductivity: tuple
    capacity: tuple
    latent: float
    length: float
    start: float
    initial: tuple        # callables T_j(x) for the initial profiles
    wall: tuple           # callables g_j(t) for the Dirichlet wall temperatures

    @property
    def diffusivity(self):
        return tuple(k / c for k, c in zip(self.conductivity, self.capacity))


class ForwardStefan:
    """Method-of-lines solution; `solve` returns a dense, event-resolved history."""

    def __init__(self, problem, nodes=24):
        self.p = problem
        self.n = nodes
        self.z, self.d, self.w, self._coef = lobatto(nodes)
        self.d2 = self.d @ self.d
        self.m = nodes - 1
        self.sol = None

    # --- state layout: [T1 interior, T2 interior, s, wall0, wallL, iface1, iface2]
    def fields(self, y, t):
        p, m = self.p, self.m
        t1 = np.concatenate(([p.wall[0](t)], y[:m], [0.0]))
        t2 = np.concatenate(([0.0], y[m:2 * m], [p.wall[1](t)]))
        return t1, t2, y[2 * m]

    def fluxes(self, y, t):
        """Wall and interface fluxes (q(0), q1, q2, q(L)) along +x."""
        k1, k2 = self.p.conductivity
        t1, t2, s = self.fields(y, t)
        g1, g2 = self.d @ t1 / s, self.d @ t2 / (self.p.length - s)
        return -k1 * g1[0], -k1 * g1[-1], -k2 * g2[0], -k2 * g2[-1]

    def rhs(self, t, y):
        p, m = self.p, self.m
        a1, a2 = p.diffusivity
        t1, t2, s = self.fields(y, t)
        w1, w2 = s, p.length - s
        d1, d2 = self.d @ t1, self.d @ t2
        q0, q1, q2, ql = -p.conductivity[0] * d1[0] / w1, -p.conductivity[0] * d1[-1] / w1, \
            -p.conductivity[1] * d2[0] / w2, -p.conductivity[1] * d2[-1] / w2
        speed = (q1 - q2) / p.latent
        dt1 = a1 * (self.d2 @ t1) / w1**2 + self.z * speed * d1 / w1
        dt2 = a2 * (self.d2 @ t2) / w2**2 + (1 - self.z) * speed * d2 / w2
        return np.concatenate((dt1[1:-1], dt2[1:-1], [speed, q0, ql, q1, q2]))

    def initial_state(self):
        p = self.p
        s = p.start
        t1 = p.initial[0](self.z[1:-1] * s)
        t2 = p.initial[1](s + self.z[1:-1] * (p.length - s))
        return np.concatenate((t1, t2, [s, 0, 0, 0, 0]))

    def jump(self, t, y):
        _, q1, q2, _ = self.fluxes(y, t)
        return q1 - q2

    def solve(self, horizon, rtol=1e-11, atol=1e-13, max_step=np.inf):
        y0 = self.initial_state()
        event = lambda t, y: self.jump(t, y)                      # noqa: E731
        self.sol = solve_ivp(self.rhs, (0, horizon), y0, method="Radau", rtol=rtol, atol=atol,
                             dense_output=True, events=event, max_step=max_step)
        if self.sol.status != 0:
            raise RuntimeError(self.sol.message)
        self.horizon = horizon
        return self

    # --- dense evaluation ---------------------------------------------------
    def state(self, t):
        return self.sol.sol(t)

    def position(self, t):
        return self.state(np.atleast_1d(t))[2 * self.m]

    def history(self, times):
        """Rows: s, q(0), q1, q2, q(L), wall heat 0, wall heat L, interface heats 1, 2."""
        times = np.asarray(times, float)
        ys = self.state(times)
        p, m = self.p, self.m
        g = np.broadcast_to(np.asarray(p.wall[0](times), float), times.shape)
        h = np.broadcast_to(np.asarray(p.wall[1](times), float), times.shape)
        t1 = np.vstack((g, ys[:m], np.zeros_like(times)))
        t2 = np.vstack((np.zeros_like(times), ys[m:2 * m], h))
        s = ys[2 * m]
        k1, k2 = p.conductivity
        q = np.array([-k1 * (self.d[0] @ t1) / s, -k1 * (self.d[-1] @ t1) / s,
                      -k2 * (self.d[0] @ t2) / (p.length - s), -k2 * (self.d[-1] @ t2) / (p.length - s)])
        return dict(position=ys[2 * self.m], wall0=q[0], q1=q[1], q2=q[2], wallL=q[3],
                    wall_heat=ys[2 * self.m + 1:2 * self.m + 3], interface_heat=ys[2 * self.m + 3:])

    def profile_coefficients(self, t):
        t1, t2, s = self.fields(self.state(t), t)
        return self._coef @ t1, self._coef @ t2, s

    def temperature(self, x, t):
        """Temperature at physical points x (phase chosen by side of the front)."""
        c1, c2, s = self.profile_coefficients(t)
        x = np.asarray(x, float)
        xi = 2 * np.clip(x / s, 0, 1) - 1
        eta = 2 * np.clip((x - s) / (self.p.length - s), 0, 1) - 1
        return np.where(x <= s, cheb.chebval(xi, c1), cheb.chebval(eta, c2))

    def sensible(self, t):
        t1, t2, s = self.fields(self.state(t), t)
        c1, c2 = self.p.capacity
        return np.array([c1 * s * self.w @ t1, c2 * (self.p.length - s) * self.w @ t2])

    def inventories(self, faces, t):
        """Exact integrals of the collocation polynomials over each cell (J/m²), per phase."""
        c1, c2, s = self.profile_coefficients(t)
        cap = self.p.capacity
        rows = []
        for j, (coef, lo, width) in enumerate(((c1, 0.0, s), (c2, s, self.p.length - s))):
            prim = cheb.chebint(coef, lbnd=-1)
            u = 2 * (np.clip(faces, lo, lo + width) - lo) / width - 1
            rows.append(cap[j] * width / 2 * np.diff(cheb.chebval(u, prim)))
        return np.array(rows)

    def energy_residual(self, t):
        """E(t) - E(0) + H (s - s0) - net wall heat, from separately integrated wall fluxes."""
        y = self.state(t)
        m = self.m
        return (self.sensible(t).sum() - self.sensible(0.0).sum()
                + self.p.latent * (y[2 * m] - self.p.start) - (y[2 * m + 1] - y[2 * m + 2]))

    def phase_residuals(self, t):
        y = self.state(t)
        m = self.m
        d = self.sensible(t) - self.sensible(0.0)
        return d - np.array([y[2 * m + 1] - y[2 * m + 3], y[2 * m + 4] - y[2 * m + 2]])

    def turns(self):
        """Sign changes of the jump with derivative signs, polished on the dense output."""
        out = []
        for t in self.sol.t_events[0]:
            if not 0 < t < self.horizon:
                continue
            f = lambda tau: self.jump(tau, self.state(tau))         # noqa: E731
            h = 1e-6
            a, b = f(t - h), f(t + h)
            if a * b < 0:
                root = brentq(f, t - h, t + h, xtol=1e-15, rtol=1e-15)
                out.append(dict(time=float(root), position=float(self.position(root)[0]),
                                sign_before=int(np.sign(a)), sign_after=int(np.sign(b)),
                                slope=float((b - a) / (2 * h))))
        return out
