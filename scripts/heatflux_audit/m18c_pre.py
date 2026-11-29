"""M18c pre-work: curvature isolation (W3 = W1 geometry with W2 forcing) and convergence fits with confidence.

    .venv/bin/python -m scripts.heatflux_audit.m18c_pre --cpu-cap 200

Uses the unchanged M18b reference solver and driver (`m18b.run`) and the unchanged operator.
Archived M18b rows (W1 and W2 at N = 32, 64, 128) are reused; the new runs are W3 on five grids and
W1, W2 at N = 45, 90 so that every configuration has the uniform-ratio set {32, 45, 64, 90, 128}.
"""
import argparse
import json
import signal
import warnings
from pathlib import Path
from time import process_time

import numpy as np
from scipy import stats

from ._common import RESULTS, provenance
from . import m18b
from . import m18b_reference as R

OUT = Path(RESULTS) / "milestone_18c_pre.json"
GRIDS = (32, 45, 64, 90, 128)
W3 = R.WallDriven("W3", 0.2, 1.2, 0.6, 1.1, 0.4, required_reversals=2,
                  role="curvature isolation: W1 geometry (s0 = 0.6) with W2 forcing (A = 0.4)")
CONFIGS = {"W1": R.PRINCIPAL, "W2": R.SECONDARY, "W3": W3}


def metrics(row):
    return dict(pointwise_flux=max(row["peak_relative_flow_error"]),
                accumulated_heat=max(row["max_interface_heat_error"]),
                reversal_timing=max(map(abs, row["reversal_error_s"])) if row["reversal_error_s"] else np.nan,
                profile=max(row["terminal_profile"]))


def fit(h, e):
    """Least squares log e = p log h + b, with standard error, 95 % CI (t-distribution) and R^2."""
    x, y = np.log(np.asarray(h)), np.log(np.asarray(e))
    res = stats.linregress(x, y)
    n = len(x)
    t = stats.t.ppf(0.975, n - 2) if n > 2 else np.nan
    return dict(order=float(res.slope), stderr=float(res.stderr), ci95=[float(res.slope - t * res.stderr),
                                                                       float(res.slope + t * res.stderr)],
                r2=float(res.rvalue**2), n=n, h_range=[float(min(h)), float(max(h))])


def main(cap):
    start = process_time()
    signal.signal(signal.SIGPROF, lambda *_: (_ for _ in ()).throw(TimeoutError("cap")))
    signal.setitimer(signal.ITIMER_PROF, cap)
    data = dict(provenance=provenance())
    archived = json.loads((Path(RESULTS) / "milestone_18b.json").read_text())["stage_C"]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _, q3 = R.qualify(W3, GRIDS)
        data["W3_reference"] = q3
        rows = {n: [] for n in CONFIGS}
        for name, cfg in CONFIGS.items():
            ref = R.solve(cfg)
            turns = ref.turns()
            for g in GRIDS:
                old = [r for r in archived if r["config"] == name and r["grid"] == g]
                if old:
                    rows[name].append(dict(old[0], source="archived M18b"))
                    continue
                r = m18b.run(cfg, ref, turns, g)
                r["source"] = "new (M18c pre-work)"
                rows[name].append(r)
                print(name, g, all(r["checks"].values()), flush=True)
    data["warnings"] = dict(count=len(caught), kinds=sorted({f"{w.category.__name__}: {str(w.message).splitlines()[0][:100]}"
                                                            for w in caught}))
    data["rows"] = {n: [dict(grid=r["grid"], dr=r["dr"], source=r["source"], checks=r["checks"], **metrics(r),
                             reversal_error_s=r["reversal_error_s"], curvature_cell=r["curvature_cell"],
                             max_switch_jump=r["max_switch_jump"], min_positivity_margin=r["min_positivity_margin"],
                             max_energy_residual=r["max_energy_residual"])
                        for r in v] for n, v in rows.items()}
    data["fits"] = {}
    for n, v in data["rows"].items():
        h = [r["dr"] for r in v]
        data["fits"][n] = {k: fit(h, [r[k] for r in v]) for k in ("pointwise_flux", "accumulated_heat",
                                                                   "reversal_timing", "profile")}
    # Curvature against forcing at each grid: ratios of errors.
    iso = {}
    for g in GRIDS:
        m = {n: next(r for r in data["rows"][n] if r["grid"] == g) for n in CONFIGS}
        iso[str(g)] = {k: dict(W2_over_W1=m["W2"][k] / m["W1"][k], W3_over_W1_forcing=m["W3"][k] / m["W1"][k],
                               W2_over_W3_curvature=m["W2"][k] / m["W3"][k])
                       for k in ("pointwise_flux", "accumulated_heat", "reversal_timing", "profile")}
    data["isolation"] = iso
    data["all_checks_pass"] = bool(all(all(r["checks"].values()) for v in data["rows"].values() for r in v))
    signal.setitimer(signal.ITIMER_PROF, 0)
    data["cpu_seconds"] = process_time() - start
    OUT.write_text(json.dumps(m18b.finite(data), indent=1, allow_nan=False) + "\n")
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpu-cap", type=float, required=True)
    d = main(ap.parse_args().cpu_cap)
    print(json.dumps({k: d[k] for k in ("fits", "isolation", "all_checks_pass", "cpu_seconds", "warnings")}, indent=1)[:9000])
