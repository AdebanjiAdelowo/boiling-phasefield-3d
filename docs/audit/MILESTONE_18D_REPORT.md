# M18d radial follow-up and pre-M19 work

**M18d: NO-GO under its preregistered rule.** The regrouping-threshold sweep classifies the effect as a **defect requiring a fix**. In one near grid per configuration, the local near-turn amplification exceeded the preregistered factor 3: 3.13 for W1, 4.76 for W2. Every exact check passed, the near-turn order test (item a) passed in both configurations, and no integrated quantity showed a detectable effect. No fix was implemented.

**M19: independent of the radial work. Protocol written, not executed.**

## Provenance

M18d started at `1d86b1b` on `research/heat-flux-closure`. M18c was not re-scored; M18d used only new runs.

| Commit | Content |
|---|---|
| `e941bfe` | M18d protocol and driver, frozen before any run, with the M19 dependency check and M19 protocol |
| next | M18d evidence |

`src/`, the defaults and M1–M18c evidence are unchanged. [Protocol](MILESTONE_18D_PROTOCOL.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_18d.json) · [Dependency check](M19_DEPENDENCY_CHECK.md) · [M19 protocol](MILESTONE_19_PROTOCOL.md)

## Items 1 and 2: backup and README

- **Backup.** `origin/research/heat-flux-closure` was pushed to `1d86b1b`, before M18d. No PR.
- **README.** Branch `docs/readme-stefan-figures` (`990cd7e`) was cut from `main` (`f04b458`) and pushed. It changes only the Verification status row.
  - **Reproduction.** The Phase 0 values were reproduced by running the `baseline` case of `scripts/heatflux_audit/extruded_stefan.py` from commit `2745546`, in a temporary worktree, to $t=40$ s. That commit's `src/` is identical to `main`'s. The result was −25.53 % at 28 s, **+23.65 %** at 40 s and a minimum of −39.014 K, at 18.0 CPU s.
  - **Rounding.** The README uses **+23.6 %**. Phase 0 printed +23.7 %, and so did your instruction, but the evidence is 23.648 %.
  - **What is not mentioned.** The opt-in route is not on `main`, so it is not mentioned.
  - **Left unchanged.** Known-limitation item 2 on that branch still quotes the old figures. It was outside the requested scope.

## Item 3: M19 dependency

M19 needs only planar components verified in M4–M16. The one-sided reduction is exact by M10, and the planar logistic normalisation is the planar limit of M18c's area rule. **M19 is independent of M18d.** It adds unverified integration work, namely the non-periodic wall and outlet inside `run_2d`, which M19 itself must verify.

## (a) Near-turn net flux, p = 2, two-sided (away grids)

| Config | Grids | Errors (W/(m·rad)) | Upper bound $2e_{\min}(h/h_{\min})^2$ | Order [95 % CI], $R^2$ | Window [1.7, 2.5] | Result |
|---|---|---|---|---|---|---|
| W1 | 33, 46, 65, 90, 127 | 3.11e-4 … 2.08e-5 | held | 2.003 [1.98, 2.02], 1.0000 | in | **pass** |
| W2 | 34, 47, 64, 88, 127 | 2.54e-4 … 1.85e-5 | held | 1.978 [1.91, 2.05], 0.9996 | in | **pass** |

The other metrics on the away grids, as order [CI]:

| Metric | W1 | W2 |
|---|---|---|
| Pointwise flux | 1.25 [0.91, 1.59] | 0.83 [**0.23**, 1.43] |
| Heat | 2.00 [2.00, 2.01] | 2.00 [2.00, 2.00] |
| Reversal | 2.00 [1.99, 2.01] | 1.97 [1.90, 2.05] |
| Profile | 2.00 [1.99, 2.01] | 1.99 [1.97, 2.01] |
| Mass front | 2.00 [1.99, 2.00] | 2.00 [1.98, 2.00] |

## (b) Regrouping-threshold sweep

$\delta$ is the reference turn's distance from the mid-cell regrouping threshold; the value for the computed turn is in brackets. $A$ is the near-turn net error relative to the away-set trend for that turn. The integrated ratios are each metric relative to its away-set fit.

| Config | N | Turn | δ (cells) | Near-turn regroupings | $A$ (limit 3) | Heat / reversal / profile / mass-front ratio (band [0.5, 2]) |
|---|---:|---:|---|---:|---:|---|
| W1 | 117 | 2 | 0.0006 (0.0009) | 2 | 1.00 | 1.00 / 0.99 / 1.00 / 1.00 |
| W1 | 73 | 2 | 0.0090 (0.0093) | 0 | 0.99 | 1.01 / 0.98 / 0.99 / 1.00 |
| W1 | 66 | 2 | 0.0125 (0.0121) | 2 | **3.13** | 1.00 / 1.17 / 1.00 / 1.00 |
| W1 | 80 | 2 | 0.0304 (0.0307) | 0 | 0.99 | 1.00 / 0.99 / 1.00 / 1.00 |
| W1 | 89 | 2 | 0.0850 (0.0847) | 0 | 1.10 | 1.00 / 1.04 / 1.00 / 1.00 |
| W2 | 57 | 1 | 0.0037 (0.0027) | 0 | 1.11 | 1.03 / 0.99 / 0.96 / 1.03 |
| W2 | 90 | 2 | 0.0056 (0.0053) | 2 | 2.42 | 1.01 / 1.18 / 0.99 / 1.01 |
| W2 | 74 | 1 | 0.0215 (0.0223) | 2 | **4.76** | 1.01 / 1.03 / 1.01 / 1.01 |
| W2 | 61 | 2 | 0.0351 (0.0356) | 0 | 0.97 | 1.02 / 0.97 / 0.97 / 1.03 |
| W2 | 70 | 1 | 0.0744 (0.0752) | 0 | 0.83 | 1.01 / 1.06 / 1.01 / 1.01 |

**Classification under the preregistered rule: defect requiring a fix**, for both configurations. The rule fails on $A$ alone: every integrated ratio lies in 0.96–1.18, well inside the band.

**Characterisation.**

- **When it happens.** Amplification appears only when the front regroups twice inside the turn window, which happened on 4 of the 10 near grids. Even then it is not monotone in δ: W1 at N = 117, the closest case at δ = 0.0006, has two regroupings and $A=1.00$.
- **Mechanism.** The likely explanation is the timing of the two switches relative to the zero-speed instant, which sets how long the larger interface-cell width $V=\tfrac32\Delta r$ persists near the turn. This was not separately tested.
- **Size.** The amplified errors are at most 2.4e-4 W/(m·rad), against interface flows of about 0.3–1.
- **Reversal timing.** The reversal time moves by up to 18 % of its own second-order trend, a few µs at these grids. This is the only integrated metric that visibly responds.

A candidate remedy, for a later approved milestone and not implemented, is hysteresis or a speed-aware criterion in the regrouping decision near zero interface speed. It would need its own conservation and positivity derivation.

## (c) Post-transient W1/W2/W3 comparison

The cutoff, fixed in advance, is $t_c=10\Delta r^2/\alpha_{\min}$. Values are ratios of the post-cutoff maximum relative flow error, per side, given as inner / outer.

| N | W3/W1 (forcing only) | W2/W3 (curvature only) |
|---:|---|---|
| 32 | 1.016 / 1.010 | 0.854 / 0.758 |
| 45 | 1.001 / 1.001 | 0.859 / 0.944 |
| 64 | 1.002 / 1.002 | 0.887 / 0.956 |
| 90 | 1.000 / 1.000 | 0.952 / 0.977 |
| 128 | 1.000 / 1.000 | 0.938 / 0.932 |

With the $t=0$ transient excluded:

- **Forcing** has no effect on the pointwise flux error (ratios 1.000–1.016).
- **Higher curvature *reduces* it slightly** (ratios 0.76–0.98).

So the coarse-grid 1.42× of M18c came entirely from the initial-cell alignment ($V/\Delta r$), as the M18c pre-work found. In every case the post-cutoff maximum occurs 0–0.2 interface-cell diffusion times after a regrouping, so these are regrouping spikes, as in M16.

## (d) Pointwise flux order (prescribed, 5 grids, $h$ from 1/128 to 1/32)

Values are order [95 % CI].

| Config | Post-cutoff inner | Post-cutoff outer | Early inner | Early outer |
|---|---|---|---|---|
| W1 | 0.885 [0.80, 0.97] | 0.940 [0.85, 1.03] | 0.758 [**−0.02**, 1.53] | 1.248 [**0.68**, 1.82] |
| W2 | 0.811 [0.72, 0.90] | 0.817 [**0.51**, 1.13] | 1.452 [0.92, 1.98] | 0.883 [**0.47**, 1.29] |
| W3 | 0.894 [0.82, 0.97] | 0.946 [0.86, 1.03] | 0.758 [**−0.02**, 1.53] | 1.248 [**0.68**, 1.82] |

**Lower bounds below $p-0.3=0.7$ are not counted as passes.** Those are:

- the W2 coupled away-set pointwise flux [0.23, 1.43]
- the W2 post-cutoff outer [0.51, 1.13]
- the early-window fits of every config

The early-window fits have wide intervals because the initial error is set by the alignment-dependent $V/\Delta r$, not by $h$ alone. The post-cutoff fits are tighter, at about 0.8–0.95, consistent with first-order regrouping spikes.

## Exact checks

All 20 coupled runs passed every exact check:

- reversal sequence, net signs and motion signs
- energy, phase and local residuals, impulse and mass within round-off bounds
- positivity margin ≥ 0, single crossing, and φ bounds

No warnings occurred during M18d runs.

## Cost and regressions

| Item | CPU s |
|---|---:|
| README reproduction (worktree) | 18.03 |
| Grid scan and smoke | 2.8 |
| M18d runs | 341.47 |
| Final suite | 88.55 |
| Pushes and edits (estimate) | 0.5 |
| **Total** | **451.35** of 750 |

**Final suite: 149 passed, 3 strict expected failures, 1 warning**, against the M18c baseline of 145 passed, 3 xfail, 1 warning. The 4 new tests are in [tests/test_m18d_threshold.py](../../tests/test_m18d_threshold.py). The xfail identities are unchanged, and the warning is the known M18a `IntegrationWarning`, visible.

## Limitations

- **Sweep coverage.** The sweep controls δ through $N$ only, with 5 near grids per configuration. The switch-timing mechanism behind the amplification is inferred, not isolated.
- **Configurations.** Only W1 and W2; one mobility and one interface width.
- **Scope.** Radial and audit-harness only.

## Recommendations

| Milestone | Recommendation |
|---|---|
| **M18d** | **NO-GO**, as preregistered. Radial phase-field coupling is not accepted while the near-turn regrouping amplification is classed a defect. A fix would be a separately approved milestone. |
| **M19** | **GO to execute, subject to your approval.** It is independent of M18d and its protocol is written ([MILESTONE_19_PROTOCOL.md](MILESTONE_19_PROTOCOL.md)). A CPU ceiling must be set at approval from its pilot; the estimate is 300–600 s. The same regrouping rule exists in the planar operator, so M19 should report near-turn effects if any turns occur. The Roccon benchmark is monotone, so none are expected. |

Stopped. M19 has not been run.
