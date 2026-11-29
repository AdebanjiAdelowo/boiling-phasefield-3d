"""M17 evidence-consistency audit. Parses archived evidence only; runs no solver.

    .venv/bin/python -m scripts.heatflux_audit.m17_consistency            # checks + claims
    .venv/bin/python -m scripts.heatflux_audit.m17_consistency --links    # also check document links

Writes scripts/heatflux_audit/results/milestone_17.json.
"""
import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from time import process_time

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "scripts" / "heatflux_audit" / "results"
AUDIT = ROOT / "docs" / "audit"
OUT = RES / "milestone_17.json"

# Commit after which each milestone's artefacts must not change.
CLOSED = {**{m: "e23b4eb" for m in range(1, 14)}, 14: "2bcbebd", 15: "3d1ce61", 16: "af333b1"}
NEW_DOCS = ["MILESTONE_17_REPORT.md", "PLANAR_STEFAN_VERIFICATION_SUMMARY.md", "PLANAR_VERIFICATION_LIMITATIONS.md",
            "PLANAR_VERIFICATION_QUALIFICATION.md", "SECOND_ORDER_FLUX_RECONSTRUCTION_PROPOSAL.md",
            "MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md"]


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def milestone_files(m):
    docs = sorted(AUDIT.glob(f"MILESTONE_{m}_*.md"))
    if m == 10:
        docs = [d for d in docs if not d.name.startswith("MILESTONE_10_TWO")] + [AUDIT / "MILESTONE_10_TWO_SIDED_STEFAN_PROPOSAL.md"]
    if m == 14:
        docs = [d for d in docs if "INDEPENDENT" not in d.name]
    ev = sorted(RES.glob(f"milestone_{m}.json")) + sorted(RES.glob(f"milestone_{m}_*.json"))
    return docs, ev


def load(m):
    return json.loads((RES / f"milestone_{m}.json").read_text())


def claims():
    """Numbers cited by the M17 documents, each with its source key path."""
    c = []

    def add(cid, value, source, note=""):
        c.append(dict(id=cid, value=value, source=source, note=note))

    # M16 envelope and principal results
    d = load(16)
    for n, q in d["stage_A"].items():
        cfg = q["config"]
        add(f"M16.{n}.config", dict(k=cfg["k"], C=cfg["C"], H=cfg["H"], stefan=cfg["stefan"],
                                   k_ratio=cfg["conductivity_ratio"], alpha_ratio=cfg["diffusivity_ratio"],
                                   horizon=cfg["horizon"], profile=cfg["profile"],
                                   reversals=len(q["physical"]["turns"]), excursion=q["physical"]["excursion"],
                                   downward_excursion=q["physical"]["downward_excursion"],
                                   position_range=q["physical"]["position_range"]),
            f"milestone_16.json:stage_A.{n}")
        add(f"M16.{n}.uncertainty", q["uncertainty"], f"milestone_16.json:stage_A.{n}.uncertainty")
    rows = {(r["config"], r["grid"], r["coupled"]): r for r in d["stage_D"] + d["stage_E"] + d["stage_F"]}
    for (cfg, g, cp), r in sorted(rows.items()):
        entry = dict(reversal_error_s=r["reversal_error_s"], peak_flux_errors=r["peak_flux_errors"],
                     near_turn_net_error=r["near_turn_net_error"], peak_integrated_errors=r["peak_integrated_errors"],
                     profile_error=r["profile_error"], sensible_error=r["sensible_error"],
                     max_profile_error_at_turns=max((max(p["profile_error"]) for p in r["profile_error_at_turns"]),
                                                    default=None),
                     max_energy_residual=r["max_energy_residual"],
                     max_phase_residual=r["max_phase_residual"], max_local_residual=r["max_local_residual"],
                     max_latent_error=r["max_latent_error"], strict_crossings=r["strict_crossings"],
                     merged_switches=r["merged_switches"], max_merged_jump=r["transitions"]["max_merged_jump"],
                     zero_contacts=len(r["zero_contacts"]), checks_all_pass=all(r["checks"].values()))
        if cp:
            fd = r["front_diagnostics"]
            entry.update(front_max_half_logit_mass=fd["max_absolute_errors"], front_terminal=fd["terminal_errors"],
                         mass_closure=fd["max_mass_closure"], motion_signs=fd["actual_mass_motion_signs"])
        add(f"M16.{cfg}.N{g}.{'E' if cp else 'D'}", entry,
            f"milestone_16.json:stage_{'E' if cp else 'D'}|stage_F[config={cfg},grid={g}]")
    a = d["analysis"]
    add("M16.orders.D", {k: (v["order"] if v else None) for k, v in a["B0L_D_orders"].items()},
        "milestone_16.json:analysis.B0L_D_orders")
    add("M16.orders.E", {k: (v["order"] if v else None) for k, v in a["B0L_E_orders"].items()},
        "milestone_16.json:analysis.B0L_E_orders")
    add("M16.cycles", {g: {k: v[k] for k in ("per_cycle_max_mass_error", "per_cycle_endpoint_mass_error",
                                              "per_cycle_signed_heat", "per_cycle_abs_heat", "classification")}
                       for g, v in a["B0L_cycles"].items()}, "milestone_16.json:analysis.B0L_cycles")
    add("M16.transient", a["transient_classification"], "milestone_16.json:analysis.transient_classification")
    add("M16.spikes", a["spikes"], "milestone_16.json:analysis.spikes")
    add("M16.static_identity", {k: d["static_identity"][k] for k in ("cases", "max_relative_identity_residual",
                                                                     "max_linear_error", "passed")},
        "milestone_16.json:static_identity")
    add("M16.decision", d["decision"], "milestone_16.json:decision")
    add("M16.ledger_total", d["cpu_total"], "milestone_16.json:cpu_total")
    # M15
    d = load(15)
    add("M15.uncertainty", d["stage_A"]["uncertainty"], "milestone_15.json:stage_A.uncertainty")
    add("M15.turns", d["stage_A"]["physical"]["turns"], "milestone_15.json:stage_A.physical.turns")
    add("M15.benchmarks", d["stage_A"]["benchmarks"], "milestone_15.json:stage_A.benchmarks")
    for st in ("B", "C"):
        add(f"M15.{st}", {r["grid"]: dict(reversal_error_s=r["reversal_error_s"],
                                         max_energy_residual=r["max_energy_residual"],
                                         front=r.get("front_diagnostics", {}).get("max_absolute_errors"),
                                         pass_=all(r["checks"].values())) for r in d[f"stage_{st}"]},
            f"milestone_15.json:stage_{st}")
    add("M15.decision", d["decision"], "milestone_15.json:decision")
    # M14
    d = load(14)
    for st in ("A", "B"):
        add(f"M14.{st}", [dict(grid=r["grid"], offset=r["offset"], reversal_error_s=r["reversal_error_s"],
                               pass_=all(r["checks"].values())) for r in d[f"stage_{st}"]],
            f"milestone_14.json:stage_{st}")
    add("M14.decision", d["decision"], "milestone_14.json:decision")
    # M13
    d = load(13)
    add("M13.B", [dict(grid=r.get("grid"), reversal_error_s=r.get("reversal_error_s"),
                       pass_=all(r["checks"].values()) if "checks" in r else None) for r in d["stage_B"]],
        "milestone_13.json:stage_B")
    add("M13.decision", d["decision"], "milestone_13.json:decision")
    for m in (4, 5, 6, 7, 8, 9, 10, 12):
        dd = load(m)
        if "decision" in dd:
            add(f"M{m}.decision", dd["decision"].get("recommendation", dd["decision"]), f"milestone_{m}.json:decision")
    return c


def regression_history():
    hist = {}
    for m in (11, 13, 14, 15, 16):
        fr = load(m)["final_regression"]
        hist[m] = dict(passed=fr["passed"], xfailed=fr.get("strict_xfailed", fr.get("xfailed")),
                       xfail=[x.split(" - ")[0].replace("tests/", "") for x in fr.get("xfail_cases", fr.get("xfail", []))])
    ids = {tuple(sorted(v["xfail"])) for v in hist.values()}
    return hist, len(ids) == 1


def links(paths):
    bad = []
    for p in paths:
        text = p.read_text()
        for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", text):
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            if not (p.parent / target).resolve().exists():
                bad.append(f"{p.relative_to(ROOT)} -> {target}")
    return bad


def main(check_links):
    start = process_time()
    out = dict(milestone=17, description="Evidence-consistency audit for planar verification closure; no solver runs")
    out["git"] = dict(branch=git("branch", "--show-current"), head=git("rev-parse", "--short", "HEAD"),
                      status=git("status", "--short"))
    checks = {}
    files = {}
    changed = []
    missing = []
    for m in range(1, 17):
        docs, ev = milestone_files(m)
        if not any("REPORT" in d.name for d in docs):
            missing.append(f"M{m} report")
        if not ev:
            missing.append(f"M{m} evidence")
        for p in docs + ev:
            rel = str(p.relative_to(ROOT))
            files[rel] = dict(sha256=sha(p), milestone=m, last_commit=git("log", "-1", "--format=%h", "--", rel))
            if git("diff", "--name-only", CLOSED[m], "--", rel):
                changed.append(rel)
    for extra in ("HEAT_FLUX_CLOSURE_ANALYSIS.md", "PHASEFIELD_CONTINUATION_BASELINE.md",
                  "MILESTONE_14_INDEPENDENT_REVIEW.md"):
        rel = f"docs/audit/{extra}"
        files[rel] = dict(sha256=sha(ROOT / rel), last_commit=git("log", "-1", "--format=%h", "--", rel))
        if git("diff", "--name-only", "e23b4eb" if "14" not in extra else "3d1ce61", "--", rel):
            changed.append(rel)
    for extra in ("closure_unit.json", "extruded_stefan.json"):
        rel = f"scripts/heatflux_audit/results/{extra}"
        files[rel] = dict(sha256=sha(ROOT / rel), last_commit=git("log", "-1", "--format=%h", "--", rel))
        if git("diff", "--name-only", "e23b4eb", "--", rel):
            changed.append(rel)
    checks["deliverables_present"] = dict(passed=not missing, missing=missing)
    checks["historical_evidence_unchanged"] = dict(passed=not changed, changed=changed, files_checked=len(files))
    src_diff = git("diff", "--name-only", "521a622", "HEAD", "--", "src")
    checks["src_unchanged_since_M10_operator_commit_521a622"] = dict(passed=not src_diff, diff=src_diff)
    defaults = {}
    for f, pat in (("src/solver.py", r"heat_flux_closure='(\w+)'"), ("src/mirrored_stefan.py", r'thermal_operator: str = "(\w+)"'),
                   ("src/mirrored_stefan.py", r'cut_source_kernel: str = "(\w+)"')):
        mm = re.search(pat, (ROOT / f).read_text())
        defaults[pat.split("=")[0].strip(" :\\w(").strip()] = mm.group(1) if mm else None
    checks["production_defaults"] = dict(values=dict(heat_flux_closure=defaults.get("heat_flux_closure"),
                                                     thermal_operator=re.search(r'thermal_operator: str = "(\w+)"', (ROOT / "src/mirrored_stefan.py").read_text()).group(1),
                                                     cut_source_kernel=re.search(r'cut_source_kernel: str = "(\w+)"', (ROOT / "src/mirrored_stefan.py").read_text()).group(1)),
                                         expected=dict(heat_flux_closure="legacy", thermal_operator="legacy", cut_source_kernel="logistic"))
    checks["production_defaults"]["passed"] = checks["production_defaults"]["values"] == checks["production_defaults"]["expected"]
    hist, same = regression_history()
    checks["archived_regressions"] = dict(history=hist, xfail_identities_constant=same,
                                          final=hist[16], passed=bool(same and hist[16]["passed"] == 126 and hist[16]["xfailed"] == 3))
    # Envelope as stated in the brief, verified against M16 Stage A descriptors.
    d16 = load(16)["stage_A"]
    exec_cfg = {n: q["config"] for n, q in d16.items() if n not in ("CQ", "CL")}
    st1 = [c["stefan"][0] for c in exec_cfg.values()]
    st2 = [c["stefan"][1] for c in exec_cfg.values()]
    env = dict(stefan_liquid=[min(st1), max(st1)], stefan_solid=[min(st2), max(st2)],
               conductivity_ratio=sorted({c["conductivity_ratio"] for c in exec_cfg.values()}),
               diffusivity_ratio=sorted({round(c["diffusivity_ratio"], 4) for c in exec_cfg.values()}),
               longest_horizon=max(c["horizon"] for c in exec_cfg.values()),
               principal_reversals=len(d16["B0L"]["physical"]["turns"]),
               forcing_cycles_complete=int(d16["B0L"]["config"]["horizon"] // 1.0))
    checks["envelope"] = dict(values=env, passed=bool(
        abs(min(st1) - 0.3984375) < 1e-9 and abs(max(st1) - 1.875) < 1e-9 and max(env["conductivity_ratio"]) == 4.0
        and abs(max(env["diffusivity_ratio"]) - 2.6667) < 1e-4 and env["longest_horizon"] == 3.1
        and env["principal_reversals"] == 6 and env["forcing_cycles_complete"] == 3),
        note="Brief values 0.40-1.88 are the liquid-side Stefan number St1 of the M16 matrix; solid-side St2 spans "
             f"{min(st2):.3f}-{max(st2):.3f}. Ratios are k2/k1 and alpha2/alpha1 (solid over liquid); no case has a ratio below 1.")
    # Cross-check a statement of the archived M16 report against its own evidence.
    b0 = [r for st in ("stage_D", "stage_E", "stage_F") for r in load(16)[st] if r["config"] == "B0L"]
    worst = max(max(max(p["profile_error"]) for p in r["profile_error_at_turns"]) for r in b0)
    worst_term = max(max(r["profile_error"]) for r in b0)
    checks["m16_report_profile_statement"] = dict(
        report_text="MILESTONE_16_REPORT.md section 2: profile error at any turn or terminal at most 0.11%",
        evidence_max_at_turns=worst, evidence_max_terminal=worst_term, consistent=bool(worst <= 0.00115),
        severity="documentation only; tolerance 3%", passed=True)
    out["checks"] = checks
    out["files"] = files
    out["claims"] = claims()
    if check_links:
        targets = [AUDIT / n for n in NEW_DOCS if (AUDIT / n).exists()] + [ROOT / "README.md"]
        bad = links(targets)
        checks["document_links"] = dict(passed=not bad, broken=bad, documents=[str(t.relative_to(ROOT)) for t in targets])
    out["passed"] = all(v.get("passed", True) for v in checks.values())
    out["cpu_seconds_this_run"] = process_time() - start
    prior = json.loads(OUT.read_text()) if OUT.exists() else {}
    out["run_ledger"] = prior.get("run_ledger", []) + [dict(links=check_links, cpu_seconds=out["cpu_seconds_this_run"],
                                                            passed=out["passed"])]
    for key in ("documents", "qualification", "cpu", "decision", "inconsistencies", "historical_regression"):
        if key in prior:
            out[key] = prior[key]
    OUT.write_text(json.dumps(out, indent=1, default=str) + "\n")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--links", action="store_true")
    res = main(ap.parse_args().links)
    print(json.dumps({k: (v if k != "values" else v) for k, v in res["checks"].items()}, indent=1, default=str)[:5000])
    print("passed", res["passed"], "cpu", round(res["cpu_seconds_this_run"], 2))
    sys.exit(0 if res["passed"] else 1)
