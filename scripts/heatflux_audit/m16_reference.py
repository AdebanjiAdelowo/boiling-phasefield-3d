"""M16 configurations and independent forward-reference qualification.

Every configuration is fixed physical data: materials, latent heat, initial
interface fluxes and profile shape, and a smooth wall schedule. Interface
trajectories, reversals and flux histories are outputs of `ForwardStefan`
(unchanged from M15).
"""
from dataclasses import dataclass, field

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .forward_reference import ForwardStefan, Problem
from . import m15_reference as m15

LENGTH, START = 1.0, 0.5
AMPLITUDE, PERIOD = 0.6, 1.0
OMEGA = 2 * np.pi / PERIOD
REFERENCE = dict(nodes=40, rtol=1e-12, atol=1e-13)
SPATIAL = (16, 24, 32, 40)
TEMPORAL = (1e-10, 1e-11, 1e-12)
TURN_WINDOW = 0.025


@dataclass(frozen=True)
class Config:
    name: str
    k: tuple
    c: tuple
    latent: float
    horizon: float
    profile: str = "quadratic"        # "quadratic" (interface-compatible) or "linear"
    flux0: tuple = (3.0, 2.0)
    required_reversals: int = 0       # 0: material benchmark without a reversal requirement
    role: str = ""

    @property
    def K(self):
        return np.array(self.k, float)

    @property
    def C(self):
        return np.array(self.c, float)

    @property
    def alpha(self):
        return self.K / self.C

    @property
    def speed0(self):
        return (self.flux0[0] - self.flux0[1]) / self.latent

    @property
    def slope(self):
        return np.array([-self.flux0[0] / self.k[0], -self.flux0[1] / self.k[1]])

    @property
    def curve(self):
        if self.profile == "linear":
            return np.zeros(2)
        return -self.speed0 * self.slope / (2 * self.alpha)

    def initial_temperature(self, phase, x):
        y = np.asarray(x, float) - START
        return self.slope[phase] * y + self.curve[phase] * y * y

    def initial_primitive(self, phase, x):
        y = np.asarray(x, float) - START
        return self.slope[phase] * y * y / 2 + self.curve[phase] * y**3 / 3

    @property
    def wall0(self):
        return np.array([self.initial_temperature(0, 0.0), self.initial_temperature(1, LENGTH)])

    @property
    def wall_rate(self):
        return 2 * self.alpha * self.curve          # alpha T_xx at each wall at t = 0

    def wall_temperature(self, time):
        t = np.asarray(time, float)
        g0, rate = self.wall0, self.wall_rate
        left = g0[0] + rate[0] * np.sin(OMEGA * t) / OMEGA - AMPLITUDE * (1 - np.cos(OMEGA * t))
        right = g0[1] + rate[1] * np.sin(OMEGA * t) / OMEGA
        return np.array([left, right])

    @property
    def stefan(self):
        """Phase Stefan numbers C_j |g_j(0)| / H from the initial wall temperatures."""
        return (self.C * abs(self.wall0) / self.latent).tolist()

    def inventories(self, faces, point=False):
        """Exact (or centroid point-value) initial sensible inventories per phase, J/m²."""
        rows = []
        for j, x in enumerate((np.minimum(faces, START), np.maximum(faces, START))):
            if point:
                width = np.diff(x)
                mid = (x[:-1] + x[1:]) / 2
                rows.append(self.C[j] * width * self.initial_temperature(j, mid))
            else:
                rows.append(self.C[j] * np.diff(self.initial_primitive(j, x)))
        return np.array(rows)

    def problem(self):
        return Problem(tuple(self.k), tuple(self.c), self.latent, LENGTH, START,
                       (lambda x: self.initial_temperature(0, x), lambda x: self.initial_temperature(1, x)),
                       (lambda t: self.wall_temperature(t)[0], lambda t: self.wall_temperature(t)[1]))

    def describe(self):
        return dict(name=self.name, role=self.role, k=list(self.k), C=list(self.c), H=self.latent,
                    alpha=self.alpha.tolist(), conductivity_ratio=self.k[1] / self.k[0],
                    diffusivity_ratio=float(self.alpha[1] / self.alpha[0]), stefan=self.stefan,
                    profile=self.profile, initial_flux=list(self.flux0), initial_speed=self.speed0,
                    initial_curvature=self.curve.tolist(), wall0=self.wall0.tolist(),
                    wall_rate=self.wall_rate.tolist(), horizon=self.horizon,
                    required_reversals=self.required_reversals)


def solve(cfg, nodes=REFERENCE["nodes"], rtol=REFERENCE["rtol"], atol=REFERENCE["atol"], horizon=None):
    return ForwardStefan(cfg.problem(), nodes).solve(cfg.horizon if horizon is None else horizon,
                                                     rtol=rtol, atol=atol)


def _sample(f, times, faces):
    h = f.history(times)
    turns = f.turns()
    inv = np.concatenate([f.inventories(fc, t) for fc in faces for t in (times[len(times) // 2], times[-1])], axis=1)
    return dict(position=h["position"], q1=h["q1"], q2=h["q2"], interface_heat=h["interface_heat"],
                wall_heat=h["wall_heat"], turn_times=np.array([e["time"] for e in turns]),
                turn_positions=np.array([e["position"] for e in turns]),
                signs=[(e["sign_before"], e["sign_after"]) for e in turns], inventories=inv, steps=len(f.sol.t))


def _difference(a, b, early):
    same = a["signs"] == b["signs"]
    late = ~early
    flux = np.abs(np.array([a["q1"] - b["q1"], a["q2"] - b["q2"]]))
    return dict(position=float(np.max(abs(a["position"] - b["position"]))),
                flux=float(np.max(flux[:, late])), flux_early=float(np.max(flux[:, early], initial=0.0)),
                jump=float(np.max(abs((a["q1"] - a["q2"]) - (b["q1"] - b["q2"]))[late])),
                heat=float(np.max(abs(np.vstack((a["interface_heat"] - b["interface_heat"],
                                                  a["wall_heat"] - b["wall_heat"]))))),
                turn_time=float(np.max(abs(a["turn_times"] - b["turn_times"]), initial=0.0)) if same else np.inf,
                turn_position=float(np.max(abs(a["turn_positions"] - b["turn_positions"]), initial=0.0))
                if same else np.inf,
                inventory=float(np.max(abs(a["inventories"] - b["inventories"]))))


KEYS = ("position", "flux", "jump", "heat", "turn_time", "turn_position", "inventory")
# At most 1% of the tightest production tolerance that uses each quantity (as M15).
LIMITS = dict(position=1e-6, flux=1e-4, jump=1e-4, heat=1e-5, turn_time=1e-5, turn_position=1e-6, inventory=1e-7)
EARLY = 0.01   # s; reference flux differences before this time are reported separately (corner layers)


def physical(cfg, f):
    """Independent physical checks of one forward solution (generalised M15 checks)."""
    times = np.linspace(0, cfg.horizon, int(2000 * cfg.horizon) + 1)
    h = f.history(times)
    jump = h["q1"] - h["q2"]
    turns = f.turns()
    sampled = int(np.count_nonzero(np.diff(np.sign(jump)) != 0))
    outside = np.ones_like(times, bool)
    for e in turns:
        outside &= abs(times - e["time"]) > TURN_WINDOW
    outside &= times > EARLY if cfg.profile == "linear" else outside
    pde = sign_error = saturation = 0.0
    tau, dt = np.linspace(0.05, cfg.horizon - 0.05, int(40 * cfg.horizon) + 1), 1e-4
    for t in tau:
        c1, c2, s = f.profile_coefficients(t)
        for phase, (lo, hi, coef) in enumerate(((0.0, s, c1), (s, LENGTH, c2))):
            x = lo + (hi - lo) * np.linspace(0.1, 0.9, 9)
            temp = f.temperature(x, t)
            dtemp = (f.temperature(x, t + dt) - f.temperature(x, t - dt)) / (2 * dt)
            u = 2 * (x - lo) / (hi - lo) - 1
            xx = cheb.chebval(u, cheb.chebder(coef, 2)) * (2 / (hi - lo))**2
            pde = max(pde, float(np.max(abs(dtemp - cfg.alpha[phase] * xx))))
            sign_error = max(sign_error, float(np.max((-1 if phase == 0 else 1) * temp)))
        saturation = max(saturation, abs(cheb.chebval(1.0, c1)), abs(cheb.chebval(-1.0, c2)))
    eps = 1e-6
    inner = times[(times > max(eps, EARLY if cfg.profile == "linear" else eps)) & (times < cfg.horizon - eps)]
    rate = (f.position(inner + eps) - f.position(inner - eps)) / (2 * eps)
    hh = f.history(inner)
    stefan = float(np.max(abs(cfg.latent * rate - (hh["q1"] - hh["q2"]))))
    energy = max(abs(f.energy_residual(t)) for t in times[::20])
    phase_res = max(float(np.max(abs(f.phase_residuals(t)))) for t in times[::20])
    walls = cfg.wall_temperature(times)
    signs = [(e["sign_before"], e["sign_after"]) for e in turns]
    alternating = all(a[1] == b[0] for a, b in zip(signs, signs[1:])) and (not signs or signs[0] == (1, -1))
    min_jump = float(np.min(abs(jump[outside]))) if outside.any() else np.inf
    n_ok = len(turns) >= cfg.required_reversals
    passed = (n_ok and sampled == len(turns) and alternating
              and min((abs(e["slope"]) for e in turns), default=np.inf) >= 0.1 and min_jump >= 0.01
              and 0.05 <= h["position"].min() and h["position"].max() <= LENGTH - 0.05
              and min(h["q1"].min(), h["q2"].min()) >= 0.25 and walls[0].min() > 0 and walls[1].max() < 0
              and pde <= 1e-5 and sign_error <= 1e-10 and stefan <= 1e-6 and saturation <= 1e-12
              and energy <= 1e-10 and phase_res <= 1e-10)
    return dict(turns=turns, signs=signs, sampled_sign_changes=sampled, min_abs_jump_outside_windows=min_jump,
                min_turn_slope=float(min((abs(e["slope"]) for e in turns), default=np.inf)),
                position_range=[float(h["position"].min()), float(h["position"].max())],
                excursion=float(h["position"].max() - START), downward_excursion=float(START - h["position"].min()),
                min_individual_flux=float(min(h["q1"].min(), h["q2"].min())),
                wall_range=[walls.min(axis=1).tolist(), walls.max(axis=1).tolist()],
                pde_residual=pde, phase_sign_error=sign_error, stefan_residual=stefan,
                saturation_residual=float(saturation), energy_residual=float(energy),
                phase_residual=phase_res, radau_steps=len(f.sol.t), passed=bool(passed))


def qualify(cfg, grids):
    """Spatial and temporal ladders over the full horizon, plus physical checks."""
    times = np.linspace(0, cfg.horizon, int(1000 * cfg.horizon) + 1)
    early = times < EARLY
    faces = [np.arange(g + 1) / g for g in grids]
    ref = solve(cfg)
    best = _sample(ref, times, faces)
    spatial = {n: _difference(_sample(solve(cfg, nodes=n), times, faces), best, early) for n in SPATIAL[:-1]}
    temporal = {r: _difference(_sample(solve(cfg, rtol=r), times, faces), best, early) for r in TEMPORAL[:-1]}
    uncertainty = {k: max(spatial[SPATIAL[-2]][k], temporal[TEMPORAL[-2]][k]) for k in KEYS + ("flux_early",)}
    phys = physical(cfg, ref)
    ok = phys["passed"] and all(uncertainty[k] <= LIMITS[k] for k in KEYS)
    return ref, dict(config=cfg.describe(), spatial_differences={str(k): v for k, v in spatial.items()},
                     temporal_differences={str(k): v for k, v in temporal.items()}, uncertainty=uncertainty,
                     uncertainty_limits=LIMITS, physical=phys, passed=bool(ok))


# ---------------------------------------------------------------------------
# Frozen M16 matrix (see MILESTONE_16_PROTOCOL.md). Horizons from the documented
# reference-only screen.
BASE = dict(k=(1.0, 2.0), c=(2.0, 3.0), latent=4.0)
CONFIGS = {}


def register(cfg):
    CONFIGS[cfg.name] = cfg
    return cfg


def benchmarks():
    return m15.benchmark_checks()
