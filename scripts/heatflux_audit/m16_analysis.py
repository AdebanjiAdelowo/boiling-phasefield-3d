"""Post-process M16 evidence: refinement fits over actual dx, cycle growth, switch statistics.

Reads and extends `milestone_16.json` under the key "analysis". No simulation is run.

    .venv/bin/python -m scripts.heatflux_audit.m16_analysis
"""
import json

import numpy as np

from .m16 import OUT, finite


def fit(rows, value):
    dx = np.array([r["dx"] for r in rows])
    e = np.array([value(r) for r in rows], float)
    ok = e > 0
    if ok.sum() < 3:
        return None
    p, c = np.polyfit(np.log(dx[ok]), np.log(e[ok]), 1)
    return dict(order=float(p), grids=[r["grid"] for r in rows], values=e.tolist())


def classify(e):
    """Per-cycle maxima -> bounded / approximately linear / superlinear (derivation §5)."""
    inc = np.diff(e)
    if e[-1] <= 1e-6 or not np.all(inc > 0):
        return "bounded (not monotonically increasing)"
    if inc[-1] > 2 * inc[0]:
        return "superlinear"
    return "monotone, at most approximately linear"


def main():
    data = json.loads(OUT.read_text())
    out = {}
    stages = dict(D=data["stage_D"] + [r for r in data.get("stage_F", []) if not r["coupled"]],
                  E=data["stage_E"] + [r for r in data.get("stage_F", []) if r["coupled"]])
    for st, rows in stages.items():
        b0 = sorted((r for r in rows if r["config"] == "B0L"), key=lambda r: r["dx"], reverse=True)
        res = dict(
            initial_net_flux=fit(b0, lambda r: abs(r["initial_flux"]["initial_error"][2])),
            post_window_net_flux=fit(b0, lambda r: r["initial_flux"]["max_post_error"][2]),
            accumulated_net_heat=fit(b0, lambda r: r["peak_integrated_errors"][2]),
            reversal_time=fit(b0, lambda r: max(map(abs, r["reversal_error_s"]))),
            terminal_profile=fit(b0, lambda r: max(r["profile_error"])))
        if st == "E":
            res["phase_mass_front"] = fit(b0, lambda r: r["front_diagnostics"]["max_absolute_errors"][2])
            res["half_height_front"] = fit(b0, lambda r: r["front_diagnostics"]["max_absolute_errors"][0])
            res["logit_front"] = fit(b0, lambda r: r["front_diagnostics"]["max_absolute_errors"][1])
        out[f"B0L_{st}_orders"] = res
        sec = {}
        for name in ("KC4", "AD", "SL", "SH"):
            g = sorted((r for r in rows if r["config"] == name), key=lambda r: r["dx"], reverse=True)
            sec[name] = dict(
                reversal_error_s=[r["reversal_error_s"] for r in g], grids=[r["grid"] for r in g],
                peak_flux=[r["peak_flux_errors"] for r in g], max_heat=[max(r["peak_integrated_errors"]) for r in g],
                max_energy=[max(r["max_energy_residual"], r["max_phase_residual"]) for r in g],
                front=[r["front_diagnostics"]["max_absolute_errors"] for r in g] if st == "E" else None,
                excursion=g[0]["excursion"], merged_switches=[r["merged_switches"] for r in g])
        out[f"secondary_{st}"] = sec
    cyc = {}
    for r in stages["E"]:
        if r["config"] != "B0L":
            continue
        periods = r["cycles"]["periods"]
        complete = [p for p in periods if p["end"] - p["start"] > 0.999]
        e = [p["max_front_errors"][2] for p in complete]
        cyc[str(r["grid"])] = dict(
            per_cycle_max_mass_error=e, per_cycle_endpoint_mass_error=[p["endpoint_front_errors"][2] for p in complete],
            per_cycle_max_half_height=[p["max_front_errors"][0] for p in complete],
            per_cycle_signed_heat=[p["signed_heat_increment"][2] for p in complete],
            per_cycle_abs_heat=[p["abs_heat_increment"] for p in complete],
            per_cycle_energy=[p["max_energy_residual"] for p in complete],
            per_cycle_mass_closure=[p["max_mass_closure"] for p in complete],
            shape_deviation=[s["max_shape_deviation"] for s in r["front_diagnostics"]["shape_deviation"]],
            reversal_errors=r["reversal_error_s"], classification=classify(np.array(e)),
            superlinear_flag=r["cycles"]["superlinear_flag"])
    out["B0L_cycles"] = cyc
    sw = {}
    for st, rows in stages.items():
        for r in rows:
            t = r["transitions"]
            sw[f"{st}_{r['config']}_{r['grid']}"] = dict(
                merged_events=t["merged_events"], near_turn=t["near_turn_merged_events"],
                max_jump=t["max_merged_jump"], ratio=t["jump_to_prediction_ratio"])
    out["switches"] = sw
    # Spread across alignments at each B0L level.
    spread = {}
    for st, rows in stages.items():
        for level in ((32, 33, 35), (64, 66, 70), (128, 132, 140)):
            g = [r for r in rows if r["config"] == "B0L" and r["grid"] in level]
            if len(g) < 2:
                continue
            ev = np.array([r["reversal_error_s"] for r in g])
            spread[f"{st}_{level[0]}"] = dict(grids=[r["grid"] for r in g], max_abs=np.max(abs(ev), axis=0).tolist(),
                                              spread=np.ptp(ev, axis=0).tolist())
    out["alignment_spread"] = spread
    data["analysis"] = out
    OUT.write_text(json.dumps(finite(data), indent=1, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps({k: v for k, v in res.items() if k != "switches"}, indent=1, default=float)[:6000])
