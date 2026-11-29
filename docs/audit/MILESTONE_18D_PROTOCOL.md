# M18d protocol: preregistered radial follow-up

Frozen at `1d86b1b`, plus the driver `scripts/heatflux_audit/m18d.py` and this file, **before any M18d run**. M18c is **not** re-scored: its NO-GO stands, and M18d uses only new runs. `src/`, defaults and M1–M18c evidence are unchanged.

**Code.**

- Coupled runs use the unchanged M18c `run_coupled`: the area-weighted source, $\varepsilon=1.5\Delta r$, $\gamma=|v_0|$, the M18b references W1 and W2, and the step rule $\Delta t=H/\lceil H\alpha_{\max}/(0.075\Delta r^2)\rceil$.
- Prescribed runs use the unchanged `RadialTwoSidedStefan` with the M18b references, plus W3 (W1 geometry with W2 forcing, as in the M18c pre-work).

**Grid selection.** Grids were chosen *only* from the archived reference turn radii, with no simulation. The threshold distance is $\delta=|\{(s^\ast-R_{\text{in}})N/L\}-\tfrac12|$ in cells, where $\{\cdot\}$ is the fractional part. $\delta=0$ is the mid-cell regrouping threshold, at which both phases' interface control volumes switch between $\tfrac32\Delta r$ and $\tfrac12\Delta r$.

| Set | W1 grids | W2 grids | Selection rule |
|---|---|---|---|
| Away | 33, 46, 65, 90, 127 | 34, 47, 64, 88, 127 | both turns at $\delta\ge0.15$, spanning $h$ from about 1/32 to 1/128 |
| Near | 117 (δ = 0.0006), 73 (0.009), 66 (0.013), 80 (0.030), 89 (0.085) | 57 (0.004), 90 (0.006), 74 (0.022), 61 (0.035), 70 (0.074) | one turn at the stated $\delta$ |

## (a) Near-turn net flux: p = 2, two-sided

Metric: $e_{\text{nt}}$, the maximum of $|e_0-e_1|$ within ±0.025 s of either reference turn, on the **away** set.

- **Upper bound.** $e(h)\le2\,e(h_{\min})(h/h_{\min})^2$ on every away grid.
- **Order window.** The fitted order (least squares, log e against log h) must lie in **[1.7, 2.5]**, i.e. $[p-0.3,\,p+0.5]$.

Both are required, for W1 and for W2. The window replaces the M18c one-sided form, so faster convergence can no longer cause a false failure. The 95 % CI and $R^2$ are reported. The other coupled metrics are reported on the away set with their CIs.

## (b) Regrouping-threshold sweep

For each config:

1. Fit power laws on the away set: per turn for the near-turn net error, and for each integrated metric (accumulated heat, reversal timing, profile, mass front $s_V$).
2. For each near grid, compute:
   - the **local amplification** $A=e_{\text{nt},k}(N)/\hat e_{\text{nt},k}(h)$ for the turn $k$ closest to the threshold
   - the ratio of each integrated metric to its away-set fit

**Acceptance rule (preregistered).** The threshold effect is classed **"no defect: bounded local effect"** only if, on every near grid of both configs:

- $A\le3$, and
- every integrated ratio lies in $[0.5, 2]$.

Otherwise it is classed **"defect requiring a fix"**, for example hysteresis in regrouping. No fix is implemented in M18d.

**Justification.**

- The factor 3 is the extreme ratio of the first-order flux coefficient over the admissible control-volume widths, $V/\Delta r\in[\tfrac12,\tfrac32)$. That is the largest change a regrouping can make to the local error at fixed $|\dot s|$.
- The band $[0.5,2]$ is the $K=2$ scatter allowance used for the accumulated metrics in M18c.

The threshold distance of each *computed* turn is also reported.

## (c) Post-transient W1/W2/W3 flux comparison

The cutoff is fixed in advance: $t_c=10\,\Delta r^2/\alpha_{\min}$, ten interface-cell diffusion times. This is the M16/M18b early-window definition; M16 measured e-fold decay times ≤ 0.85 of that unit.

Runs: prescribed motion on $N\in\{32,45,64,90,128\}$ for W1, W2 and W3. Reported for each side separately:

- the maximum relative flow error for $t<t_c$ and for $t\ge t_c$
- the time of the post-cutoff maximum and the time since the last regrouping
- the ratios W3/W1 (forcing only) and W2/W3 (curvature only) on the post-cutoff errors

This is reported, not gated.

## (d) Pointwise flux order

Report the fitted order with its 95 % CI for:

- the coupled away-set peak pointwise flux
- the prescribed early and post-cutoff errors, for each side

**Any CI lower bound below $p-0.3=0.7$ is stated explicitly as such and not counted as a pass.**

## Mandatory exact checks (all 20 coupled runs)

These are as M18c: reversal sequence, net signs, motion signs, energy, phase and local residuals, impulse and mass (round-off bounds $4nuX$), positivity margin ≥ 0, single crossing, and $\phi$ bounds.

## Decision

- **GO:** all exact checks pass, (a) passes for W1 and W2, and (b) is classed "no defect".
- **NO-GO:** any of these fails.

Items (c) and (d) are reported. If (b) is classed a defect, the outcome is NO-GO, with the defect characterised.

## Budget

750 CPU s for all of this round's work. That includes the README reproduction (18.03 s), M18d, and the final suite. The estimate is about 250 s for the coupled runs and 90 s for the prescribed runs. Warnings are recorded and never suppressed.
