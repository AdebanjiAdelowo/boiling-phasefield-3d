"""M15 forward free-boundary configuration and independent reference qualification.

The wall schedules and initial profiles are fixed physical data. The interface
trajectory, its turns and the flux history are outputs of `ForwardStefan`.
"""
import numpy as np

from .forward_reference import ForwardStefan, Problem
from . import m12_references as m12
from .neumann import NeumannReference
from . import neumann

K = np.array([1.0, 2.0])
C = np.array([2.0, 3.0])
ALPHA = K / C
LATENT = 4.0
LENGTH = 1.0
START = 0.5
HORIZON = 1.1
AMPLITUDE, PERIOD = 0.6, 1.0
OMEGA = 2 * np.pi / PERIOD
INITIAL_FLUX = (3.0, 2.0)
INITIAL_SPEED = (INITIAL_FLUX[0] - INITIAL_FLUX[1]) / LATENT

# Quadratic initial profiles T_j = a_j y + b_j y², y = x - s0, chosen so that the
# interface condition alpha_j T_xx + s'(0) T_x = 0 and the wall heat equations hold at t = 0.
SLOPE = np.array([-INITIAL_FLUX[0] / K[0], -INITIAL_FLUX[1] / K[1]])
CURVE = -INITIAL_SPEED * SLOPE / (2 * ALPHA)


def initial_temperature(phase, x):
    y = np.asarray(x, float) - START
    return SLOPE[phase] * y + CURVE[phase] * y * y


def initial_primitive(phase, x):
    y = np.asarray(x, float) - START
    return SLOPE[phase] * y * y / 2 + CURVE[phase] * y**3 / 3


WALL0 = np.array([initial_temperature(0, 0.0), initial_temperature(1, LENGTH)])
WALL_RATE = 2 * ALPHA * CURVE                     # alpha T_xx at each wall at t = 0


def wall_temperature(time):
    t = np.asarray(time, float)
    left = WALL0[0] + WALL_RATE[0] * np.sin(OMEGA * t) / OMEGA - AMPLITUDE * (1 - np.cos(OMEGA * t))
    right = WALL0[1] + WALL_RATE[1] * np.sin(OMEGA * t) / OMEGA
    return np.array([left, right])


def initial_inventories(faces):
    rows = []
    for j, x in enumerate((np.minimum(faces, START), np.maximum(faces, START))):
        rows.append(C[j] * np.diff(initial_primitive(j, x)))
    return np.array(rows)


PROBLEM = Problem(tuple(K), tuple(C), LATENT, LENGTH, START,
                  (lambda x: initial_temperature(0, x), lambda x: initial_temperature(1, x)),
                  (lambda t: wall_temperature(t)[0], lambda t: wall_temperature(t)[1]))

REFERENCE = dict(nodes=40, rtol=1e-12, atol=1e-13)
SPATIAL = (16, 24, 32, 40)
TEMPORAL = (1e-10, 1e-11, 1e-12)
EXPECTED_SIGNS = [(1, -1), (-1, 1)]


def reference(nodes=REFERENCE["nodes"], rtol=REFERENCE["rtol"], atol=REFERENCE["atol"]):
    return ForwardStefan(PROBLEM, nodes).solve(HORIZON, rtol=rtol, atol=atol)


def _sample(f, times, faces):
    h = f.history(times)
    turns = f.turns()
    return dict(position=h["position"], q1=h["q1"], q2=h["q2"], wall=np.array([h["wall0"], h["wallL"]]),
                interface_heat=h["interface_heat"], wall_heat=h["wall_heat"],
                turn_times=np.array([e["time"] for e in turns]),
                turn_positions=np.array([e["position"] for e in turns]),
                signs=[(e["sign_before"], e["sign_after"]) for e in turns],
                inventories=f.inventories(faces, HORIZON), steps=len(f.sol.t))


def _difference(a, b):
    same = a["signs"] == b["signs"]
    return dict(position=float(np.max(abs(a["position"] - b["position"]))),
                flux=float(np.max(abs(np.array([a["q1"] - b["q1"], a["q2"] - b["q2"]])))),
                jump=float(np.max(abs((a["q1"] - a["q2"]) - (b["q1"] - b["q2"])))),
                heat=float(np.max(abs(np.vstack((a["interface_heat"] - b["interface_heat"],
                                                  a["wall_heat"] - b["wall_heat"]))))),
                turn_time=float(np.max(abs(a["turn_times"] - b["turn_times"]))) if same else np.inf,
                turn_position=float(np.max(abs(a["turn_positions"] - b["turn_positions"]))) if same else np.inf,
                inventory=float(np.max(abs(a["inventories"] - b["inventories"]))))


def physical_checks(f):
    """Independent physical verification of one forward solution."""
    times = np.linspace(0, HORIZON, 2201)
    h = f.history(times)
    jump = h["q1"] - h["q2"]
    turns = f.turns()
    sampled_changes = int(np.count_nonzero(np.diff(np.sign(jump)) != 0))
    outside = np.ones_like(times, bool)
    for e in turns:
        outside &= abs(times - e["time"]) > 0.025
    # Physical-coordinate heat-equation residual with time differences at fixed x.
    pde = 0.0
    tau, dt = np.linspace(0.05, HORIZON - 0.05, 41), 1e-4
    sign_error = 0.0
    for t in tau:
        s = f.position(t)[0]
        for phase, (lo, hi) in enumerate(((0.0, s), (s, LENGTH))):
            x = lo + (hi - lo) * np.linspace(0.1, 0.9, 9)
            # Points must stay inside one phase over the difference stencil.
            temp = f.temperature(x, t)
            dtemp = (f.temperature(x, t + dt) - f.temperature(x, t - dt)) / (2 * dt)
            c1, c2, sc = f.profile_coefficients(t)
            coef, width, origin = (c1, sc, 0.0) if phase == 0 else (c2, LENGTH - sc, sc)
            u = 2 * (x - origin) / width - 1
            xx = np.polynomial.chebyshev.chebval(u, np.polynomial.chebyshev.chebder(coef, 2)) * (2 / width)**2
            pde = max(pde, float(np.max(abs(dtemp - ALPHA[phase] * xx))))
            sign_error = max(sign_error, float(np.max((-1 if phase == 0 else 1) * temp)))
    # Stefan condition: H ds/dt (dense-output derivative) against the flux jump.
    eps = 1e-6
    inner = times[(times > eps) & (times < HORIZON - eps)]
    rate = (f.position(inner + eps) - f.position(inner - eps)) / (2 * eps)
    hh = f.history(inner)
    stefan = float(np.max(abs(LATENT * rate - (hh["q1"] - hh["q2"]))))
    saturation = 0.0
    for t in tau:
        c1, c2, _ = f.profile_coefficients(t)
        saturation = max(saturation, abs(np.polynomial.chebyshev.chebval(1.0, c1)),
                         abs(np.polynomial.chebyshev.chebval(-1.0, c2)))
    energy = max(abs(f.energy_residual(t)) for t in times[::20])
    phase = max(float(np.max(abs(f.phase_residuals(t)))) for t in times[::20])
    walls = wall_temperature(times)
    return dict(
        turns=turns, sampled_sign_changes=sampled_changes,
        min_abs_jump_outside_windows=float(np.min(abs(jump[outside]))),
        min_turn_slope=float(min((abs(e["slope"]) for e in turns), default=0.0)),
        position_range=[float(h["position"].min()), float(h["position"].max())],
        min_individual_flux=float(min(h["q1"].min(), h["q2"].min())),
        wall_range=[walls.min(axis=1).tolist(), walls.max(axis=1).tolist()],
        pde_residual=pde, phase_sign_error=sign_error, stefan_residual=stefan,
        saturation_residual=float(saturation), energy_residual=float(energy), phase_residual=phase,
        passed=bool(len(turns) == 2 and [(e["sign_before"], e["sign_after"]) for e in turns] == EXPECTED_SIGNS
                    and sampled_changes == 2 and min(abs(e["slope"]) for e in turns) >= 0.1
                    and float(np.min(abs(jump[outside]))) >= 0.01
                    and 0.05 <= h["position"].min() and h["position"].max() <= LENGTH - 0.05
                    and min(h["q1"].min(), h["q2"].min()) >= 0.5 and walls[0].min() > 0 and walls[1].max() < 0
                    and pde <= 1e-5 and sign_error <= 1e-10 and stefan <= 1e-6 and saturation <= 1e-12
                    and energy <= 1e-10 and phase <= 1e-10))


def benchmark_checks():
    """Recovery of the M11 advancing Neumann solution and the M12 receding wave."""
    out = {}
    ref = NeumannReference()
    t0 = (0.5 / ref.front_coefficient)**2
    problem = Problem(tuple(neumann.K), tuple(neumann.C), neumann.LATENT, neumann.LENGTH, 0.5,
                      (lambda x: ref.temperature(0, x, t0), lambda x: ref.temperature(1, x, t0)),
                      (lambda t: ref.boundary(t0 + t)[0], lambda t: ref.boundary(t0 + t)[1]))
    times = np.linspace(0, 0.375, 101)
    rows = []
    f = ForwardStefan(problem, 24).solve(0.375, rtol=1e-12, atol=1e-13)
    h = f.history(times)
    q = np.array([ref.interface_flux(t0 + t) for t in times]).T
    rows.append(("neumann_advancing", f, h, ref.position(t0 + times), q, +1))
    rec = m12.Receding(1.0)
    rprob = Problem(tuple(m12.K), tuple(m12.C), m12.LATENT, m12.LENGTH, 1.0,
                    (lambda x: rec.temperature(0, x, 0.0), lambda x: rec.temperature(1, x, 0.0)),
                    (lambda t: rec.temperature(0, 0.0, t), lambda t: rec.temperature(1, m12.LENGTH, t)))
    g = ForwardStefan(rprob, 24).solve(0.375, rtol=1e-12, atol=1e-13)
    hr = g.history(times)
    qr = np.array([m12.flux_pair(rec, t) for t in times]).T
    rows.append(("receding_solidification", g, hr, rec.front(times), qr, -1))
    for name, sol, hist, s_exact, q_exact, sign in rows:
        disp = hist["position"][-1] - hist["position"][0]
        err_s = float(np.max(abs(hist["position"] - s_exact)))
        err_q = float(np.max(abs(np.array([hist["q1"], hist["q2"]]) - q_exact)))
        energy = max(abs(sol.energy_residual(t)) for t in times[::10])
        out[name] = dict(position_error=err_s, flux_error=err_q, energy_residual=float(energy),
                         displacement=float(disp), expected_sign=sign,
                         passed=bool(err_s <= 1e-10 and err_q <= 1e-8 and energy <= 1e-10
                                     and np.sign(disp) == sign))
    return out


def qualify(faces_by_grid):
    """Refinement ladders, uncertainty and physical checks for the M15 configuration."""
    times = np.linspace(0, HORIZON, 1101)
    faces = np.concatenate([faces_by_grid[g] for g in sorted(faces_by_grid)])
    ref_f = reference()
    best = _sample(ref_f, times, faces)
    spatial = {n: _difference(_sample(reference(nodes=n), times, faces), best) for n in SPATIAL[:-1]}
    temporal = {r: _difference(_sample(reference(rtol=r), times, faces), best) for r in TEMPORAL[:-1]}
    uncertainty = {key: max(spatial[SPATIAL[-2]][key], temporal[TEMPORAL[-2]][key]) for key in best_keys()}
    limits = UNCERTAINTY_LIMITS
    physics = physical_checks(ref_f)
    bench = benchmark_checks()
    passed = (physics["passed"] and all(b["passed"] for b in bench.values())
              and all(uncertainty[k] <= limits[k] for k in limits))
    return ref_f, dict(configuration=dict(nodes=REFERENCE["nodes"], rtol=REFERENCE["rtol"], atol=REFERENCE["atol"],
                                          radau_steps=best["steps"]),
                       spatial_differences={str(k): v for k, v in spatial.items()},
                       temporal_differences={str(k): v for k, v in temporal.items()},
                       uncertainty=uncertainty, uncertainty_limits=limits,
                       physical=physics, benchmarks=bench, passed=bool(passed))


def best_keys():
    return ("position", "flux", "jump", "heat", "turn_time", "turn_position", "inventory")


# Each limit is at most 1% of the tightest production tolerance that uses it.
UNCERTAINTY_LIMITS = dict(position=1e-6, flux=1e-4, jump=1e-4, heat=1e-5, turn_time=1e-5,
                          turn_position=1e-6, inventory=1e-7)
