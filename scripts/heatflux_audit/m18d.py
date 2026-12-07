"""M18d: preregistered radial follow-up (near-turn order, regrouping-threshold sweep, post-transient flux comparison).

    .venv/bin/python -m scripts.heatflux_audit.m18d --cpu-cap <c>

Coupled runs use the unchanged M18c `run_coupled`; prescribed runs use the unchanged operator with the
M18b references. Grids are fixed in GRIDS from the archived reference turn radii (no simulation was used
to pick them). Warnings are recorded, never suppressed.
"""
import argparse
import json
import math
import os
import signal
import warnings
from pathlib import Path
from time import process_time

import numpy as np
from scipy import stats

from ._common import RESULTS, provenance
from . import m18b
from . import m18b_reference as R
from . import m18c
from .m18c_pre import W3
from src.radial_stefan import RadialTwoSidedStefan

OUT = Path(RESULTS) / "milestone_18d.json"
CONFIGS = {"W1": R.PRINCIPAL, "W2": R.SECONDARY}
AWAY = {"W1": (33, 46, 65, 90, 127), "W2": (34, 47, 64, 88, 127)}       # both turns >= 0.15 cells from threshold
NEAR = {"W1": (66, 73, 80, 89, 117), "W2": (57, 61, 70, 74, 90)}        # one turn at 0.0006-0.12 cells
PRESCRIBED_GRIDS = (32, 45, 64, 90, 128)
CUTOFF_DIFFUSION_TIMES = 10.0          # t_c = 10 dr^2 / alpha_min (the M16/M18b early window)
NEAR_ORDER_WINDOW = (1.7, 2.5)         # p = 2, window [p - 0.3, p + 0.5]
AMPLIFICATION_LIMIT = 3.0              # V/dr in [1/2, 3/2): extreme first-order coefficient ratio is 3
INTEGRATED_BAND = (0.5, 2.0)           # the K = 2 scatter band of the accumulated metrics


def threshold_distance(s, cfg, grid):
    u = (s - cfg.r_in) * grid / (cfg.r_out - cfg.r_in)
    return abs(u % 1 - 0.5)


def save(data):
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(m18b.finite(data), indent=1, allow_nan=False) + "\n")
    os.replace(tmp, OUT)


def prescribed_post_transient(cfg, ref, grid):
    """Prescribed motion; per-side max relative flow error before and after t_c, and where it occurs."""
    op = RadialTwoSidedStefan(cfg.r_in, cfg.r_out, grid, R.K, R.C, cfg.latent)
    n = m18b.step_count(cfg, grid)
    dt = cfg.horizon / n
    t = np.arange(n + 1) * dt
    h = ref.history(t)
    s_ref, F = h["position"], np.vstack((h["f0"], h["f1"]))
    walls = cfg.wall_temperature(t)
    E = cfg.initial_inventories(op.faces)
    t_c = CUTOFF_DIFFUSION_TIMES * op.dr ** 2 / min(R.ALPHA)
    early, post = np.zeros(2), np.zeros(2)
    where = [None, None]
    groups = op.groups(s_ref[0])
    last_switch = -np.inf
    for i in range(n):
        st = op.advance(E, s_ref[i], s_ref[i + 1], dt, walls[:, i])
        if st.groups != groups:
            last_switch = t[i]
            groups = st.groups
        rel = abs(np.array(st.interface_flow) - F[:, i]) / abs(F[:, i])
        if t[i] < t_c:
            early = np.maximum(early, rel)
        else:
            for j in (0, 1):
                if rel[j] > post[j]:
                    post[j] = rel[j]
                    where[j] = dict(time=float(t[i]), since_last_switch=float(t[i] - last_switch),
                                    diffusion_times_since_switch=float((t[i] - last_switch) * min(R.ALPHA) / op.dr ** 2))
        E = st.sensible
    return dict(config=cfg.name, grid=grid, dr=op.dr, cutoff=t_c, early_max=early.tolist(), post_max=post.tolist(),
                post_max_location=where)


def fit(h, e):
    res = stats.linregress(np.log(h), np.log(e))
    tq = stats.t.ppf(0.975, len(h) - 2)
    return dict(order=float(res.slope), ci95=[float(res.slope - tq * res.stderr), float(res.slope + tq * res.stderr)],
                r2=float(res.rvalue ** 2), intercept=float(res.intercept), h_range=[float(min(h)), float(max(h))], n=len(h))


def predict(f, h):
    return math.exp(f["intercept"]) * h ** f["order"]


def main(cap):
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("cap")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance(), grids=dict(away=AWAY, near=NEAR, prescribed=PRESCRIBED_GRIDS))
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            refs = {n: R.solve(c) for n, c in {**CONFIGS, "W3": W3}.items()}
            # (c) prescribed post-transient comparison W1, W2, W3.
            pre = []
            for name, cfg in (("W1", R.PRINCIPAL), ("W2", R.SECONDARY), ("W3", W3)):
                for g in PRESCRIBED_GRIDS:
                    pre.append(prescribed_post_transient(cfg, refs[name], g))
                    print("c", name, g, flush=True)
            data["prescribed"] = pre
            save(data)
            # (a), (b) coupled runs.
            rows = []
            for name, cfg in CONFIGS.items():
                turns = refs[name].turns()
                for kind in ("away", "near"):
                    for g in (AWAY if kind == "away" else NEAR)[name]:
                        r = m18c.run_coupled(cfg, refs[name], turns, g)
                        r["set"] = kind
                        r["threshold_distance_reference"] = [threshold_distance(e["position"], cfg, g) for e in turns]
                        r["threshold_distance_computed"] = [threshold_distance(e["position"], cfg, g) for e in r["turns"]]
                        rows.append(r)
                        data["coupled"] = rows
                        save(data)
                        print(name, kind, g, all(r["exact_checks"].values()), flush=True)
        data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message).splitlines()[0][:120]}"
                                                                for w in caught}))
        data["analysis"] = analyse(data)
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["cpu_seconds"] = process_time() - start
        save(data)
    return data


def analyse(data):
    out = {}
    rows = data["coupled"]
    exact_ok = all(all(r["exact_checks"].values()) for r in rows)
    a_res, b_res = {}, {}
    for name in CONFIGS:
        away = sorted([r for r in rows if r["config"] == name and r["set"] == "away"], key=lambda r: -r["dr"])
        near = [r for r in rows if r["config"] == name and r["set"] == "near"]
        h = np.array([r["dr"] for r in away])
        # (a) near-turn net flux, p = 2, two-sided.
        e = np.array([r["near_turn_net"] for r in away])
        f = fit(h, e)
        bound = 2.0 * e[-1] * (h / h[-1]) ** 2
        a_res[name] = dict(errors=e.tolist(), upper_bounds=bound.tolist(), upper_ok=bool(np.all(e <= bound)),
                           fit=f, window=list(NEAR_ORDER_WINDOW),
                           window_ok=bool(NEAR_ORDER_WINDOW[0] <= f["order"] <= NEAR_ORDER_WINDOW[1]),
                           passed=bool(np.all(e <= bound) and NEAR_ORDER_WINDOW[0] <= f["order"] <= NEAR_ORDER_WINDOW[1]))
        # Other metrics on the away set (reported, with order windows [p - 0.3, p + 0.5]).
        other = {}
        for k, p in (("pointwise_flux", 1), ("accumulated_heat", 2), ("reversal_timing", 2), ("profile", 2), ("mass_front", 2)):
            fk = fit(h, [r[k] for r in away])
            other[k] = dict(fit=fk, p=p, lower_bound_below_p_minus_0_3=bool(fk["ci95"][0] < p - 0.3))
        a_res[name]["other_metrics"] = other
        # (b) threshold sweep: per-turn trends from the away set.
        per_turn_fit = [fit(h, [r["near_turn_net_each"][k] for r in away]) for k in (0, 1)]
        integ_fit = {k: fit(h, [r[k] for r in away]) for k in ("accumulated_heat", "reversal_timing", "profile", "mass_front")}
        cases = []
        for r in sorted(near, key=lambda r: min(r["threshold_distance_reference"])):
            k = int(np.argmin(r["threshold_distance_reference"]))
            amp = r["near_turn_net_each"][k] / predict(per_turn_fit[k], r["dr"])
            ratios = {m: r[m] / predict(fm, r["dr"]) for m, fm in integ_fit.items()}
            cases.append(dict(grid=r["grid"], turn=k + 1, threshold_distance=r["threshold_distance_reference"][k],
                              threshold_distance_computed=r["threshold_distance_computed"][k] if len(r["threshold_distance_computed"]) > k else None,
                              near_turn_net=r["near_turn_net_each"][k], amplification=amp, integrated_ratios=ratios,
                              switches_near_turn=sum(s["near_turn"] for s in r["switches"]),
                              amplification_ok=bool(amp <= AMPLIFICATION_LIMIT),
                              integrated_ok=bool(all(INTEGRATED_BAND[0] <= v <= INTEGRATED_BAND[1] for v in ratios.values()))))
        defect = any(not (c["amplification_ok"] and c["integrated_ok"]) for c in cases)
        b_res[name] = dict(per_turn_trend=per_turn_fit, integrated_trend=integ_fit, cases=cases,
                           classification="defect requiring a fix" if defect else "no defect: bounded local effect")
    # (c) post-transient pointwise flux comparison.
    pre = data["prescribed"]
    comp = {}
    for g in PRESCRIBED_GRIDS:
        m = {r["config"]: r for r in pre if r["grid"] == g}
        comp[str(g)] = {side: dict(W3_over_W1_forcing=m["W3"]["post_max"][j] / m["W1"]["post_max"][j],
                                   W2_over_W3_curvature=m["W2"]["post_max"][j] / m["W3"]["post_max"][j],
                                   W2_over_W1=m["W2"]["post_max"][j] / m["W1"]["post_max"][j])
                        for j, side in enumerate(("inner", "outer"))}
    pf = {}
    for name in ("W1", "W2", "W3"):
        sub = sorted([r for r in pre if r["config"] == name], key=lambda r: -r["dr"])
        hh = [r["dr"] for r in sub]
        pf[name] = {f"post_{side}": fit(hh, [r["post_max"][j] for r in sub]) for j, side in enumerate(("inner", "outer"))}
        pf[name].update({f"early_{side}": fit(hh, [r["early_max"][j] for r in sub]) for j, side in enumerate(("inner", "outer"))})
        for v in pf[name].values():
            v["lower_bound_below_0_7"] = bool(v["ci95"][0] < 0.7)
    out.update(exact_checks_all=bool(exact_ok), near_turn_order=a_res, threshold_sweep=b_res,
               post_transient_ratios=comp, pointwise_orders=pf)
    out["item_a_pass"] = bool(all(v["passed"] for v in a_res.values()))
    out["item_b_no_defect"] = bool(all(v["classification"].startswith("no defect") for v in b_res.values()))
    out["decision"] = "GO" if (exact_ok and out["item_a_pass"] and out["item_b_no_defect"]) else "NO-GO"
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpu-cap", type=float, required=True)
    d = main(ap.parse_args().cpu_cap)
    print(json.dumps({k: d["analysis"][k] for k in ("exact_checks_all", "item_a_pass", "item_b_no_defect", "decision")}))
