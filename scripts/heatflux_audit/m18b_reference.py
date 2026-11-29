"""M18b wall-driven cylindrical configurations and independent-reference qualification.

Physical data only: annulus, materials, signed latent heat, initial interface fluxes and compatible
quadratic profiles, and a smooth wall schedule. Trajectories and reversals are outputs of
RadialForwardStefan. Imports nothing from src/.
"""
from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .radial_forward_reference import RadialForwardStefan, RadialProblem
from . import radial_reference as exact

K = exact.K
C = exact.C
ALPHA = K / C
OMEGA = 2 * np.pi
REFERENCE = dict(nodes=40, rtol=1e-12, atol=1e-13)
SPATIAL = (24, 32, 40)
TEMPORAL = (1e-10, 1e-11, 1e-12)
TURN_WINDOW = 0.025


@dataclass(frozen=True)
class WallDriven:
    name: str
    r_in: float
    r_out: float
    start: float
    horizon: float
    amplitude: float
    latent: float = 4.0
    flux0: tuple = (3.0, 2.0)        # interface flux densities q_j = -k_j theta_r at t = 0
    required_reversals: int = 0
    role: str = ""

    @property
    def speed0(self):
        return (self.flux0[0] - self.flux0[1]) / self.latent

    @property
    def log_coefficient(self):
        """A_j in theta_j = A_j ln(r/s0) + b_j (r - s0)^2, giving q_j = -k_j A_j / s0 at the front."""
        return np.array([-self.flux0[0] * self.start / K[0], -self.flux0[1] * self.start / K[1]])

    @property
    def curve(self):
        # The ln r part is harmonic; alpha (theta_rr + theta_r/r) = 2 alpha b (2 - s0/r).
        # Front compatibility alpha * 2 b + s'(0) theta_r(s0) = 0 with theta_r(s0) = A / s0.
        return -self.speed0 * self.log_coefficient / (2 * ALPHA * self.start)

    def initial_temperature(self, j, r):
        r = np.asarray(r, float)
        return self.log_coefficient[j] * np.log(r / self.start) + self.curve[j] * (r - self.start)**2

    @property
    def wall0(self):
        return np.array([self.initial_temperature(0, self.r_in), self.initial_temperature(1, self.r_out)])

    @property
    def wall_rate(self):
        return np.array([2 * ALPHA[j] * self.curve[j] * (2 - self.start / rw)
                         for j, rw in ((0, self.r_in), (1, self.r_out))])

    def wall_temperature(self, t):
        t = np.asarray(t, float)
        g, rate = self.wall0, self.wall_rate
        return np.array([g[0] + rate[0] * np.sin(OMEGA * t) / OMEGA - self.amplitude * (1 - np.cos(OMEGA * t)),
                         g[1] + rate[1] * np.sin(OMEGA * t) / OMEGA])

    def initial_inventories(self, faces):
        """Exact C int theta r dr per cell (closed form)."""
        s = self.start
        rows = []
        for j, (lo, hi) in enumerate(((np.minimum(faces[:-1], s), np.minimum(faces[1:], s)),
                                      (np.maximum(faces[:-1], s), np.maximum(faces[1:], s)))):
            A, b = self.log_coefficient[j], self.curve[j]
            quad_part = np.polynomial.Polynomial([0, 0, b * s, b]).integ()      # b y^2 (y + s), y = r - s
            log_prim = lambda r: r * r / 2 * np.log(r / s) - r * r / 4          # noqa: E731
            rows.append(C[j] * (A * (log_prim(hi) - log_prim(lo)) + quad_part(hi - s) - quad_part(lo - s)))
        return np.array(rows)

    def problem(self):
        return RadialProblem(tuple(K), tuple(C), self.latent, self.r_in, self.r_out, self.start,
                             (lambda r: self.initial_temperature(0, r), lambda r: self.initial_temperature(1, r)),
                             (lambda t: self.wall_temperature(t)[0], lambda t: self.wall_temperature(t)[1]))

    def describe(self):
        return dict(name=self.name, role=self.role, r_in=self.r_in, r_out=self.r_out, start=self.start,
                    curvature0=1 / self.start, horizon=self.horizon, amplitude=self.amplitude, latent=self.latent,
                    flux0=list(self.flux0), initial_flows=(np.array(self.flux0) * self.start).tolist(),
                    speed0=self.speed0, log_coefficient=self.log_coefficient.tolist(), curve=self.curve.tolist(),
                    wall0=self.wall0.tolist(), wall_rate=self.wall_rate.tolist(),
                    stefan=(C * abs(self.wall0) / abs(self.latent)).tolist(), required_reversals=self.required_reversals)


def solve(cfg, nodes=REFERENCE["nodes"], rtol=REFERENCE["rtol"], atol=REFERENCE["atol"]):
    return RadialForwardStefan(cfg.problem(), nodes).solve(cfg.horizon, rtol=rtol, atol=atol)


def _sample(f, times, faces):
    h = f.history(times)
    turns = f.turns()
    inv = np.concatenate([f.inventories(fc, t) for fc in faces for t in (times[len(times) // 2], times[-1])], axis=1)
    return dict(position=h["position"], f0=h["f0"], f1=h["f1"], heat=np.vstack((h["interface_heat"], h["wall_heat"])),
                turn_times=np.array([e["time"] for e in turns]), turn_positions=np.array([e["position"] for e in turns]),
                signs=[(e["sign_before"], e["sign_after"]) for e in turns], inventories=inv)


def _diff(a, b):
    same = a["signs"] == b["signs"]
    return dict(position=float(np.max(abs(a["position"] - b["position"]))),
                flow=float(np.max(abs(np.vstack((a["f0"] - b["f0"], a["f1"] - b["f1"]))))),
                jump=float(np.max(abs((a["f0"] - a["f1"]) - (b["f0"] - b["f1"])))),
                heat=float(np.max(abs(a["heat"] - b["heat"]))),
                turn_time=float(np.max(abs(a["turn_times"] - b["turn_times"]), initial=0)) if same else np.inf,
                turn_position=float(np.max(abs(a["turn_positions"] - b["turn_positions"]), initial=0)) if same else np.inf,
                inventory=float(np.max(abs(a["inventories"] - b["inventories"]))))


KEYS = ("position", "flow", "jump", "heat", "turn_time", "turn_position", "inventory")
LIMITS = dict(position=1e-7, flow=1e-6, jump=1e-6, heat=1e-7, turn_time=1e-5, turn_position=1e-7, inventory=1e-8)


def physical(cfg, f):
    times = np.linspace(0, cfg.horizon, int(2000 * cfg.horizon) + 1)
    h = f.history(times)
    jump = h["f0"] - h["f1"]
    turns = f.turns()
    sampled = int(np.count_nonzero(np.diff(np.sign(jump)) != 0))
    outside = np.ones_like(times, bool)
    for e in turns:
        outside &= abs(times - e["time"]) > TURN_WINDOW
    pde = sign = sat = 0.0
    for t in np.linspace(0.05, cfg.horizon - 0.05, int(40 * cfg.horizon) + 1):
        c0, c1, s = f.coefficients(t)
        for j, (lo, hi, coef) in enumerate(((cfg.r_in, s, c0), (s, cfg.r_out, c1))):
            r = lo + (hi - lo) * np.linspace(0.1, 0.9, 9)
            dt = 1e-4
            tt = (f.temperature(r, t + dt) - f.temperature(r, t - dt)) / (2 * dt)
            u = 2 * (r - lo) / (hi - lo) - 1
            d1 = cheb.chebval(u, cheb.chebder(coef)) * 2 / (hi - lo)
            d2 = cheb.chebval(u, cheb.chebder(coef, 2)) * (2 / (hi - lo))**2
            pde = max(pde, float(np.max(abs(tt - ALPHA[j] * (d2 + d1 / r)))))
            sign = max(sign, float(np.max((-1 if j == 0 else 1) * f.temperature(r, t))))
        sat = max(sat, abs(cheb.chebval(1.0, c0)), abs(cheb.chebval(-1.0, c1)))
    eps = 1e-6
    inner = times[(times > eps) & (times < cfg.horizon - eps)]
    rate = (f.position(inner + eps) - f.position(inner - eps)) / (2 * eps)
    hh = f.history(inner)
    stefan = float(np.max(abs(cfg.latent * hh["position"] * rate - (hh["f0"] - hh["f1"]))))
    energy = max(abs(f.energy_residual(t)) for t in times[::20])
    phase = max(float(np.max(abs(f.phase_residuals(t)))) for t in times[::20])
    walls = cfg.wall_temperature(times)
    signs = [(e["sign_before"], e["sign_after"]) for e in turns]
    alternating = all(a[1] == b[0] for a, b in zip(signs, signs[1:])) and (not signs or signs[0] == (1, -1))
    minj = float(np.min(abs(jump[outside])))
    ok = (len(turns) >= cfg.required_reversals and sampled == len(turns) and alternating
          and min((abs(e["slope"]) for e in turns), default=np.inf) >= 0.1 and minj >= 0.01
          and h["position"].min() >= cfg.r_in + 0.1 and h["position"].max() <= cfg.r_out - 0.1
          and min(h["f0"].min(), h["f1"].min()) >= 0.1 and walls[0].min() > 0 and walls[1].max() < 0
          and pde <= 1e-5 and sign <= 1e-10 and stefan <= 1e-6 and sat <= 1e-12 and energy <= 1e-10 and phase <= 1e-10)
    return dict(turns=turns, signs=signs, sampled_sign_changes=sampled, min_abs_jump_outside_windows=minj,
                min_turn_slope=float(min((abs(e["slope"]) for e in turns), default=np.inf)),
                position_range=[float(h["position"].min()), float(h["position"].max())],
                min_flows=[float(h["f0"].min()), float(h["f1"].min())],
                wall_range=[walls.min(axis=1).tolist(), walls.max(axis=1).tolist()],
                pde_residual=pde, phase_sign_error=sign, stefan_residual=stefan, saturation=float(sat),
                energy_residual=float(energy), phase_residual=phase, radau_steps=len(f.sol.t), passed=bool(ok))


def qualify(cfg, grids):
    times = np.linspace(0, cfg.horizon, int(1000 * cfg.horizon) + 1)
    faces = [np.linspace(cfg.r_in, cfg.r_out, g + 1) for g in grids]
    ref = solve(cfg)
    best = _sample(ref, times, faces)
    spatial = {n: _diff(_sample(solve(cfg, nodes=n), times, faces), best) for n in SPATIAL[:-1]}
    temporal = {r: _diff(_sample(solve(cfg, rtol=r), times, faces), best) for r in TEMPORAL[:-1]}
    U = {k: max(spatial[SPATIAL[-2]][k], temporal[TEMPORAL[-2]][k]) for k in KEYS}
    phys = physical(cfg, ref)
    return ref, dict(config=cfg.describe(), spatial_differences={str(k): v for k, v in spatial.items()},
                     temporal_differences={str(k): v for k, v in temporal.items()}, uncertainty=U,
                     uncertainty_limits=LIMITS, physical=phys,
                     passed=bool(phys["passed"] and all(U[k] <= LIMITS[k] for k in KEYS)))


# ── analytical recovery (M18a line-source problems, identical physical data) ──
def line_source_problem(c):
    return RadialProblem(tuple(K), tuple(C), c.latent, exact.R_IN, exact.R_OUT, c.s_start,
                         (lambda r: c.temperature(0, r, 0), lambda r: c.temperature(1, r, 0)),
                         (lambda t: c.temperature(0, exact.R_IN, t), lambda t: c.temperature(1, exact.R_OUT, t)))


def analytical_recovery():
    out = {}
    for name, c in exact.CONFIGS.items():
        rows = {}
        t = np.linspace(0, c.horizon, 101)
        fc = np.linspace(exact.R_IN, exact.R_OUT, 33)
        for n in SPATIAL:
            for rtol in (1e-11, 1e-12):
                f = RadialForwardStefan(line_source_problem(c), n).solve(c.horizon, rtol=rtol, atol=1e-13)
                h = f.history(t)
                prof = max(float(np.max(abs(f.temperature(r, tt) - np.where(r <= c.position(tt), c.temperature(0, r, tt),
                                                                             c.temperature(1, r, tt)))))
                           for tt in (0.5 * c.horizon, c.horizon) for r in [np.linspace(exact.R_IN, exact.R_OUT, 201)])
                whole = np.array([exact.R_IN, exact.R_OUT])
                sens = float(np.max(abs(f.sensible(c.horizon) - c.inventories(whole, c.horizon)[:, 0])))
                rows[f"N{n}_rtol{rtol:g}"] = dict(
                    position=float(np.max(abs(h["position"] - c.position(t)))),
                    flow=float(np.max(abs(np.array([h["f0"], h["f1"]]).T - c.flows))),
                    inventory=float(np.max(abs(f.inventories(fc, c.horizon) - c.inventories(fc, c.horizon)))),
                    profile=prof, sensible=sens,
                    energy=float(max(abs(f.energy_residual(tt)) for tt in t[::10])))
                motion = float(h["position"][-1] - h["position"][0])
        best = rows[f"N{SPATIAL[-1]}_rtol1e-12"]
        out[name] = dict(rows=rows, displacement=motion, expected_sign=int(np.sign(c.s_end - c.s_start)),
                         interface_flows=c.flows.tolist(),
                         passed=bool(best["position"] <= 1e-10 and best["flow"] <= 1e-9 and best["inventory"] <= 1e-10
                                     and best["profile"] <= 1e-9 and best["sensible"] <= 1e-10 and best["energy"] <= 1e-10
                                     and np.sign(motion) == np.sign(c.s_end - c.s_start)))
    return out


def steady_log():
    """Stationary front with equal flows and ln r profiles must stay stationary with exact flows."""
    F, s = 0.7, 0.55
    prob = RadialProblem(tuple(K), tuple(C), 4.0, 0.2, 1.2, s,
                         (lambda r: -F / K[0] * np.log(r / s), lambda r: -F / K[1] * np.log(r / s)),
                         (lambda t: -F / K[0] * np.log(0.2 / s), lambda t: -F / K[1] * np.log(1.2 / s)))
    f = RadialForwardStefan(prob, 32).solve(1.0, rtol=1e-12, atol=1e-13)
    h = f.history(np.linspace(0, 1, 51))
    return dict(position_drift=float(np.max(abs(h["position"] - s))),
                flow_error=float(np.max(abs(np.array([h["wall0"], h["f0"], h["f1"], h["wall1"]]) - F))),
                passed=bool(np.max(abs(h["position"] - s)) <= 1e-12
                            and np.max(abs(np.array([h["wall0"], h["f0"], h["f1"], h["wall1"]]) - F)) <= 1e-10))


def planar_limit():
    """Radial reference at R_in = R against the planar M15 forward reference on the same data in x = r - R.

    The radial equation carries the extra alpha T_r / r term, so the trajectory difference must
    shrink like 1/R: the ratio of differences at R = 1e3 and 1e4 must be close to 10.
    """
    from .forward_reference import ForwardStefan, Problem
    from . import m15_reference as P
    times = np.linspace(0, 0.5, 51)
    planar = ForwardStefan(P.PROBLEM, 32).solve(0.5, rtol=1e-12, atol=1e-13)
    sp = planar.history(times)["position"]
    out = {}
    for R in (1e3, 1e4):
        prob = RadialProblem(tuple(K), tuple(C), P.LATENT, R, R + 1.0, R + P.START,
                             (lambda r: P.initial_temperature(0, r - R), lambda r: P.initial_temperature(1, r - R)),
                             (lambda t: P.wall_temperature(t)[0], lambda t: P.wall_temperature(t)[1]))
        f = RadialForwardStefan(prob, 32).solve(0.5, rtol=1e-12, atol=1e-13)
        out[str(R)] = float(np.max(abs(f.history(times)["position"] - R - sp)))
    ratio = out["1000.0"] / out["10000.0"]
    return dict(differences=out, ratio=ratio, passed=bool(8.5 <= ratio <= 11.5 and out["10000.0"] <= 1e-3))


PRINCIPAL = WallDriven("W1", 0.2, 1.2, 0.6, 1.1, 0.6, required_reversals=2,
                       role="principal wall-driven cylinder, s0 = 0.6 m")
SECONDARY = WallDriven("W2", 0.1, 1.1, 0.3, 1.1, 0.4, required_reversals=2,
                       role="secondary higher-curvature cylinder, s0 = 0.3 m")
