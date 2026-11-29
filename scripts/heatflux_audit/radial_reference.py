"""M18a independent analytical reference: two-phase cylindrical line-source similarity solution.

theta_j(r, t) = A_j [E1(r^2 / (4 alpha_j t)) - E1(lambda_j^2)],  s(t) = 2 lambda_1 sqrt(alpha_1 t),
lambda_2 = lambda_1 sqrt(alpha_1 / alpha_2). Each E1(r^2/(4 alpha t)) solves
theta_t = alpha r^-1 (r theta_r)_r for r > 0, and theta_j(s, t) = 0. Heat flow per radian
F = -k r theta_r = 2 k A exp(-z), so the interface flows are constant in time and the
Stefan condition H s s' = F_0 - F_1 with s s' = 2 lambda_1^2 alpha_1 fixes A_0 given A_1.
The annulus R_in > 0 excludes the singular axis; walls carry the exact traces.
Imports nothing from src/.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.special import exp1

R_IN, R_OUT = 0.1, 1.1
K = np.array([1.0, 2.0])
C = np.array([2.0, 3.0])
ALPHA = K / C


def _g(z):
    """Primitive of E1: d/dz [z E1(z) - exp(-z)] = E1(z)."""
    return z * exp1(z) - np.exp(-z)


@dataclass(frozen=True)
class LineSourceStefan:
    name: str
    latent: float          # signed: inner minus outer volumetric enthalpy
    lam: float             # lambda_1
    outer_flow: float      # F_1 at the interface (per radian), sign gives heat direction
    s_start: float
    s_end: float
    role: str = ""

    @property
    def lams(self):
        return np.array([self.lam, self.lam * np.sqrt(ALPHA[0] / ALPHA[1])])

    @property
    def flows(self):
        f1 = self.outer_flow
        f0 = f1 + 2 * self.latent * self.lam**2 * ALPHA[0]
        return np.array([f0, f1])

    @property
    def amplitudes(self):
        return self.flows * np.exp(self.lams**2) / (2 * K)

    def age(self, s):
        return s * s / (4 * self.lam**2 * ALPHA[0])

    @property
    def t0(self):
        return self.age(self.s_start)

    @property
    def horizon(self):
        return self.age(self.s_end) - self.t0

    def position(self, elapsed):
        return 2 * self.lam * np.sqrt(ALPHA[0] * (self.t0 + np.asarray(elapsed, float)))

    def speed(self, elapsed):
        return 2 * self.lam**2 * ALPHA[0] / self.position(elapsed)

    def temperature(self, phase, r, elapsed):
        t = self.t0 + np.asarray(elapsed, float)
        z = np.asarray(r, float)**2 / (4 * ALPHA[phase] * t)
        return self.amplitudes[phase] * (exp1(z) - exp1(self.lams[phase]**2))

    def flow(self, phase, r, elapsed):
        t = self.t0 + np.asarray(elapsed, float)
        z = np.asarray(r, float)**2 / (4 * ALPHA[phase] * t)
        return 2 * K[phase] * self.amplitudes[phase] * np.exp(-z)

    def walls(self, elapsed):
        return np.array([self.temperature(0, R_IN, elapsed), self.temperature(1, R_OUT, elapsed)])

    def wall_flows(self, elapsed):
        return np.array([self.flow(0, R_IN, elapsed), self.flow(1, R_OUT, elapsed)])

    def wall_heat(self, elapsed):
        """Exact time integrals of both wall flows from 0 to elapsed (quadrature)."""
        return np.array([quad(lambda t: self.flow(j, r, t), 0, elapsed, epsabs=1e-14, epsrel=1e-13)[0]
                         for j, r in ((0, R_IN), (1, R_OUT))])

    def inventories(self, faces, elapsed):
        """Exact per-phase sensible energies C * int theta r dr per cell (closed form)."""
        t = self.t0 + float(elapsed)
        s = float(self.position(elapsed))
        rows = []
        for j, (lo, hi) in enumerate(((np.minimum(faces[:-1], s), np.minimum(faces[1:], s)),
                                      (np.maximum(faces[:-1], s), np.maximum(faces[1:], s)))):
            za, zb = lo**2 / (4 * ALPHA[j] * t), hi**2 / (4 * ALPHA[j] * t)
            part = 2 * ALPHA[j] * t * (_g(zb) - _g(za)) - exp1(self.lams[j]**2) * (hi**2 - lo**2) / 2
            rows.append(C[j] * self.amplitudes[j] * part)
        return np.array(rows)

    def describe(self):
        return dict(name=self.name, role=self.role, latent=self.latent, lam=self.lams.tolist(),
                    interface_flows=self.flows.tolist(), amplitudes=self.amplitudes.tolist(),
                    s_start=self.s_start, s_end=self.s_end, t0=self.t0, horizon=self.horizon,
                    curvature_start=1 / self.s_start, curvature_end=1 / self.s_end,
                    initial_speed=float(self.speed(0)), final_speed=float(self.speed(self.horizon)),
                    wall_range=[self.walls(0).tolist(), self.walls(self.horizon).tolist()])

    def audit(self):
        """Independent checks: PDE, saturation, Stefan, signs, cell integrals and energy balance."""
        times = np.linspace(0, self.horizon, 9)
        pde = sat = stefan = sign = 0.0
        for t in times:
            s = float(self.position(t))
            for j, (lo, hi) in enumerate(((R_IN, s), (s, R_OUT))):
                r = lo + (hi - lo) * np.linspace(0.05, 0.95, 11)
                h, dt = 1e-4 * (hi - lo), 1e-6
                th = self.temperature(j, r, t)
                tt = (self.temperature(j, r, t + dt) - self.temperature(j, r, t - dt)) / (2 * dt) if t > 0 else \
                    (-3 * th + 4 * self.temperature(j, r, t + dt) - self.temperature(j, r, t + 2 * dt)) / (2 * dt)
                rr = (r + h / 2) * (self.temperature(j, r + h, t) - th) - (r - h / 2) * (th - self.temperature(j, r - h, t))
                lap = rr / (r * h * h)
                pde = max(pde, float(np.max(abs(tt - ALPHA[j] * lap) / (1 + abs(ALPHA[j] * lap)))))
                expected = 1 if (j == 0) == (self.flows[j] > 0) else -1
                sign = max(sign, float(np.max(-expected * th)))
                sat = max(sat, abs(float(self.temperature(j, s, t))))
            # Flow consistency: F = -k r dtheta/dr by central difference at the front.
            ds = 1e-7 * s
            for j, sg in ((0, -1), (1, 1)):
                fd = -K[j] * s * (self.temperature(j, s + sg * ds, t) - 0) / (sg * ds)
                stefan = max(stefan, abs(fd - self.flows[j]) / abs(self.flows[j]))
        stefan_jump = abs(self.latent * self.position(0.2 * self.horizon) * self.speed(0.2 * self.horizon)
                          - (self.flows[0] - self.flows[1]))
        faces = np.linspace(R_IN, R_OUT, 23)
        quad_err = 0.0
        for t in (0.0, self.horizon):
            inv = self.inventories(faces, t)
            s = float(self.position(t))
            for j in (0, 1):
                for i, (a, b) in enumerate(zip(faces[:-1], faces[1:])):
                    lo, hi = (min(a, s), min(b, s)) if j == 0 else (max(a, s), max(b, s))
                    if hi > lo:
                        q = C[j] * quad(lambda r: self.temperature(j, r, t) * r, lo, hi, epsabs=1e-15, epsrel=1e-13)[0]
                        quad_err = max(quad_err, abs(q - inv[j, i]))
        e0, e1 = self.inventories(faces, 0).sum(), self.inventories(faces, self.horizon).sum()
        latent = self.latent * (self.s_end**2 - self.s_start**2) / 2
        w = self.wall_heat(self.horizon)
        balance = abs(e1 - e0 + latent - (w[0] - w[1]))
        passed = bool(pde <= 1e-5 and sat <= 1e-12 and stefan <= 1e-6 and stefan_jump <= 1e-12
                      and sign <= 1e-12 and quad_err <= 1e-12 and balance <= 1e-11)
        return dict(pde_relative_residual=pde, saturation=sat, interface_flow_fd_relative=stefan,
                    stefan_jump_residual=float(stefan_jump), phase_sign_error=sign, cell_quadrature_error=quad_err,
                    energy_balance_residual=float(balance), passed=passed)


CONFIGS = {
    "RA": LineSourceStefan("RA", 4.0, 0.30, 0.36, 0.25, 0.35, "melting, high curvature (s 0.25 to 0.35)"),
    "RB": LineSourceStefan("RB", 4.0, 0.45, 0.81, 0.60, 0.70, "melting, low curvature (s 0.60 to 0.70)"),
    "RS": LineSourceStefan("RS", -4.0, 0.35, -0.40, 0.40, 0.50, "solidification: inner phase has lower enthalpy"),
}
