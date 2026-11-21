"""Independent similarity reference for the M11 two-sided Stefan benchmark."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erf, erfc, erfcx

K = np.array([1.0, 2.0])
C = np.array([2.0, 3.0])
ALPHA = K / C
LATENT = 4.0
WALL, FAR, LENGTH = 2.0, -0.35, 2.0


class NeumannReference:
    @staticmethod
    def root_residual(lam):
        ratio = ALPHA[1] / ALPHA[0]
        return (C[0] * WALL / LATENT * np.exp(-lam**2) / (np.sqrt(np.pi) * erf(lam))
                + C[1] * FAR / LATENT * np.sqrt(ratio) / (np.sqrt(np.pi) * erfcx(lam / np.sqrt(ratio)))
                - lam)

    def __init__(self):
        self.lam = brentq(self.root_residual, 1e-6, 2, xtol=5e-16)
        self.mu = self.lam * np.sqrt(ALPHA[0] / ALPHA[1])
        self.denominator = np.array([erf(self.lam), erfc(self.mu)])
        self.front_coefficient = 2 * self.lam * np.sqrt(ALPHA[0])

    def position(self, time):
        return self.front_coefficient * np.sqrt(time)

    def speed(self, time):
        return self.front_coefficient / (2 * np.sqrt(time))

    def temperature(self, phase, x, time):
        z = x / (2 * np.sqrt(ALPHA[phase] * time))
        if phase == 0:
            return WALL * (1 - erf(z) / self.denominator[0])
        return FAR * (1 - erfc(z) / self.denominator[1])

    def boundary(self, time):
        return WALL, self.temperature(1, LENGTH, time)

    def flux(self, phase, x, time):
        rise = (WALL, -FAR)[phase]
        return K[phase] * rise * np.exp(-x**2 / (4 * ALPHA[phase] * time)) / (
            np.sqrt(np.pi * ALPHA[phase] * time) * self.denominator[phase]
        )

    def interface_flux(self, time):
        s = self.position(time)
        return np.array([self.flux(j, s, time) for j in (0, 1)])

    def interface_heat(self, start, end):
        return 2 * self.interface_flux(1) * (np.sqrt(end) - np.sqrt(start))

    def boundary_heat(self, start, end):
        return np.array([quad(lambda t: self.flux(j, x, t), start, end, epsabs=1e-13)[0]
                         for j, x in enumerate((0, LENGTH))])

    def inventories(self, faces, time):
        s = self.position(time)
        rows = []
        for phase, x in enumerate((np.minimum(faces, s), np.maximum(faces, s))):
            scale = 2 * np.sqrt(ALPHA[phase] * time)
            z = x / scale
            gaussian = np.exp(-z**2) / np.sqrt(np.pi)
            term = z * erf(z) + gaussian if phase == 0 else z * erfc(z) - gaussian
            primitive = (WALL, FAR)[phase] * (x - scale * term / self.denominator[phase])
            rows.append(C[phase] * np.diff(primitive))
        return np.array(rows)

    def audit(self, start, end):
        q1, q2 = self.interface_flux(start)
        front = self.position(start)
        sensible = []
        for time in (start, end):
            s = self.position(time)
            sensible.append(np.array([C[j] * quad(lambda x: self.temperature(j, x, time), lo, hi)[0]
                                      for j, (lo, hi) in enumerate(((0, s), (s, LENGTH)))]))
        boundary = self.boundary_heat(start, end)
        interface = self.interface_heat(start, end)
        error = sensible[1] - sensible[0] - np.array([boundary[0] - interface[0], interface[1] - boundary[1]])
        return dict(lambda_value=self.lam, root_residual=float(self.root_residual(self.lam)),
                    jump_residual=float(q1 - q2 - LATENT * self.speed(start)),
                    interface_temperature=[float(self.temperature(j, front, start)) for j in (0, 1)],
                    phase_balance_residual=error.tolist(), liquid_side_to_hot_side_flux_ratio=float(q2 / q1),
                    endpoint_trace_gap_from_far=[float(self.boundary(t)[1] - FAR) for t in (start, end)])
