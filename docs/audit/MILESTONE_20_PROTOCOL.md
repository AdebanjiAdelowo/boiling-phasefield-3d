# M20 protocol: unequal-density planar heat flux (preregistered; NOT executed)

**Status: written for approval only.** No M20 code exists and nothing has been run. `src/` is unchanged at the time of writing (branch `research/heat-flux-closure`, after merging `main` at `2483e89` in `d649306`). M20 extends the verified M19 planar route ([protocol](MILESTONE_19_PROTOCOL.md), [report](MILESTONE_19_REPORT.md)) from matched densities to density ratios $r=\rho_v/\rho_l<1$.

## 0. Scope

| Stage | Content | In M20 |
|---|---|---|
| 1 | Planar wall-heated vapour layer, vapour at rest, liquid velocity **prescribed** from the exact front speed, checked against the analytical Stefan solution with density ratio | yes |
| 2 | The same case with a **new non-periodic opt-in projection** that computes the liquid velocity from the net volume expansion | yes, only after Stage 1 is GO |
| 3 | Superheated liquid (needs a verified advective thermal operator) | **no** |

Out of scope throughout: surface tension, curved interfaces, momentum balance and pressure magnitude (the Stage 2 projection is kinematic only, see §4.1), thermal advection, wiring into `run_2d`, and any change to defaults. The periodic FFT path (`src/pressure.py`, `src/flow.py`, `src/operators.py`), `src/solver.py`, its defaults, the 3 strict expected failures and all existing tests stay **bitwise unchanged**.

## 1. Physics and the analytical reference

### 1.1 Problem

The domain is $0\le x\le L_x$, with $N_y$ identical rows. There is a hot wall at $x=0$ ($T=T_w$, no penetration), and an open outlet at $x=L_x$ with saturated liquid ($T=T_{\text{sat}}$). Vapour occupies $0<x<s(t)$ and is at rest. Liquid occupies $s<x<L_x$ and is isothermal at $T_{\text{sat}}$.

At the interface, mass balance in the frame of the interface gives, with $m''$ the evaporating mass flux,
$$
\rho_v(0-\dot s)=\rho_l(u_l-\dot s)=-m''\ \Rightarrow\ m''=\rho_v\dot s,\qquad u_l=\dot s\,(1-r),\quad r=\rho_v/\rho_l .
$$
The energy jump with an isothermal liquid is $-k_v\,\partial_xT|_{s^-}=m''h_{lv}=\rho_v h_{lv}\dot s$.

### 1.2 Reference (closed form)

Vapour conduction $\partial_tT=\alpha_v\partial_{xx}T$ with these conditions has the similarity solution
$$
s(t)=2\lambda\sqrt{\alpha_v t},\qquad \lambda e^{\lambda^2}\operatorname{erf}\lambda=\frac{\mathrm{St}}{\sqrt\pi},\quad \mathrm{St}=\frac{c_{p,v}(T_w-T_{\text{sat}})}{h_{lv}},\qquad u_l(t)=(1-r)\,\lambda\sqrt{\alpha_v/t}.
$$
**$s(t)$ and $T(x,t)$ do not depend on $\rho_l$.** This is the one-dimensional Stefan problem with phase change and density ratio that is commonly used for VOF and level-set boiling codes. It is usually attributed to Welch and Wilson (2000); that attribution is to be checked against the paper before it is cited in the report. Only the liquid outflow carries $r$.

**Implementation.** `StefanReference(dataclasses.replace(p, rho_l=p.rho_v))`. The existing class refuses $\rho_l\ne\rho_v$. The replacement is exact because the class reads only vapour properties, $\rho_v h_{lv}$ and $T_w-T_{\text{sat}}$. The liquid velocity is $(1-r)\times$`speed(t)`. `src/stefan1d.py` is not modified.

### 1.3 Independent verification of the reference (Stage 1, before any coupled run)

- **R1. Root.** Solve for $\lambda$ again by Newton iteration from $\lambda_0=\sqrt{\mathrm{St}/2}$, independently of the `brentq` call in `StefanReference`. Require agreement to $\le10^{-14}$ relative.
- **R2. Residuals of the closed form.**
  - At 20 points in $x\in(0,s)$ and at $t\in\{24.7,28,40\}$ s, the PDE residual $|\partial_tT-\alpha_v\partial_{xx}T|$, evaluated by complex-step or 4th-order central differences with step $10^{-4}s$, must be $\le10^{-8}$ relative to $(T_w-T_{\text{sat}})\alpha_v/s^2$.
  - The wall value, the interface value $T(s)=T_{\text{sat}}$, and the Stefan condition must each hold to $\le10^{-12}$ relative.
- **R3. Independent forward solve.**
  - Use the M15 front-fixed Chebyshev–Lobatto solver `scripts/heatflux_audit/forward_reference.ForwardStefan`, with conductivities $(k_v,k_l)$, capacities $(\rho_vc_{p,v},\rho_lc_{p,l})$ for each $r\in\{1,0.1,10^{-3}\}$, latent $\rho_vh_{lv}$, constant walls $(T_w,T_{\text{sat}})$, and initial data from the similarity profile at $t_0=24.7$ s (liquid at $T_{\text{sat}}$).
  - Require $\max_t|s_{\text{fwd}}-s|/s\le10^{-8}$ over $[24.7,40]$ s at two node counts, with the finer one used.
  - This also checks the claim that $\rho_l$ does not enter: the forward liquid side must stay at $T_{\text{sat}}$ to $10^{-12}$ K for all three $r$.
- **R4. Global mass identity.** $\frac{d}{dt}\big[\rho_vs+\rho_l(L_x-s)\big]=-\rho_l u_l$ must hold algebraically. Check it at the three report times to $\le10^{-13}$ relative.

**Stop if any of R1–R4 fails** (see §7). The reference is never tuned to the numerics.

## 2. Configuration (identical to M19 Amendment A unless stated)

| Item | Value |
|---|---|
| Properties | Roccon (2025) §3.2 via `_common.stefan_params`: $\rho_v=1$, $c_p=200$, $k=0.005$, $h_{lv}=10^4$, $T_w=10$ K, $T_{\text{sat}}=0$, St = 0.2. **Only $\rho_l$ varies.** |
| Density ratios | $r=\rho_v/\rho_l\in\{1,\ 0.1,\ 10^{-3}\}$, i.e. $\rho_l\in\{1,10,1000\}$ |
| Domain | $L_x=0.2$ m, $N_y=4$, $\varepsilon=1.5\Delta x$, $\gamma=0.1$ m/s |
| Start | exact cell-averaged similarity state at $t_0=24.7$ s (`stefan_initial_state`, with the replaced params for $r<1$) |
| Grids | $N_x\in\{100,141,200,283,400\}$, $\Delta t=5\times10^{-4}(\Delta x/1\,\text{mm})^2$ s |
| Horizon | refinement runs to 40 s; reports at 28 and 40 s and every 0.5 s |
| Velocity scale | $\dot s=3.08\times10^{-4}$ m/s at $t_0$ and $2.42\times10^{-4}$ m/s at 40 s ($s$ from 15.2 to 19.4 mm), so $u_l/\gamma\le3.1\times10^{-3}$ and the advective CFL $u\Delta t/\Delta x\le3.1\times10^{-4}$ (coarsest grid) |

## 3. Stage 1: prescribed liquid velocity

### 3.1 Method (audit harness only; no `src/` change)

The scripts are `scripts/heatflux_audit/m20.py` and `m20_reference.py`. Each step reuses the M19 route's thermal update unchanged (`TwoSidedStefan1D`, the logistic source, latent $\rho_vh_{lv}$, wall and outlet) and adds one term to the phase update.

- **Prescribed face velocity.**
  - On x-faces, $u_{f}=U(t)\,C_f$, where $U(t)=(1-r)\,\dot s_{\text{exact}}(t)$ with $t$ the time at the start of the step, and $C_f=\sum_{i<f}w_i/\sum_iw_i$ is the cumulative normalised source kernel $w=\phi(1-\phi)$.
  - So $C_0=0$ at the wall, $C_{N_x}=1$ at the outlet, and the discrete divergence equals $U\,w_i/(\Delta x\sum w)$. That is the shape of the volume source $\dot m'''(1/\rho_v-1/\rho_l)$ that Stage 2 will impose.
- **Phase update.** Add the conservative advective term $-(F_{i+1/2}-F_{i-1/2})/\Delta x$ with $F_f=\tfrac12(\phi_i+\phi_{i+1})\,u_f$, wall flux 0 and outlet flux $\phi_{N_x-1}u_{N_x}$.
  - The outlet flux is largest on the coarsest grid ($\varepsilon=3$ mm), where $\phi_{\text{out}}\approx e^{-(L_x-s_0)/\varepsilon}\approx e^{-61.6}\approx2\times10^{-27}$. It is accumulated, included in T2 and reported.
  - Because the advection telescopes, $\Delta x\sum\phi$ changes only through the source. So the front $s$, and with it the whole thermal history, is independent of $r$ in exact arithmetic.
- **Modelling note.** The thermal operator stays conduction-only. The diffuse-tail velocity on the vapour side, $\max|u|$ for $x<s-6\varepsilon$, is reported, not used.

### 3.2 Thermal gates (T-series; every run, all ratios, all grids)

**Exact checks** (as M19 A7, with $u=2^{-53}$ and $n$ = steps):

- **T1.** Energy residual (sensible + latent − wall heat) $\le4nuX$, and the prescribed-motion impulse $\le4nuX$.
- **T2.** Phase-mass closure $|\Delta x\sum\phi-\Delta x\sum\phi_0-\int\dot s\,dt-\text{outlet phase outflow}|\le4\,n\,N_x\,u\,\delta(t_0)$.
- **T3. Temperature bound (hard gate, every cell, row and step).** $T_{\text{sat}}-\tau\le T\le T_w+\tau$, with $\tau=4nu(T_w-T_{\text{sat}})$.
- **T4.** A single $\phi=\tfrac12$ crossing per row at every record, and all rows bitwise identical.
- **T5. No reversal.** $s^{n+1}\ge s^n$ on every step. Any decrease is a protocol violation and fails the gate.
- **T6. Regroupings logged.** Every regrouping is logged with step, time, front, face distance and the groups before and after.
- **T7.** No exception from the operator's positivity limit; no clipping, no rescaling.
- **T8.** The liquid-side sensible energy is identically zero (bitwise) at every step.

**Accuracy (relative to the finest grid, with floors).** For each metric and every grid,
$$
e(h)\le K\,e(h_{\min})\,(h/h_{\min})^{p}+f,\qquad K=2,\ p=2,\qquad \text{fitted order (least squares, 5 grids)}\in[1.7,\,2.5].
$$

| Metric | Definition | Floor $f$ |
|---|---|---|
| T9 phase-mass front | $\max\lvert s-s_{\text{exact}}\rvert$ over the records | $10^{-9}$ m |
| T10 wall heat | relative error at 40 s | $10^{-9}$ |
| T11 latent heat | relative error at 40 s | $10^{-9}$ |
| T12 sensible heat | relative error at 40 s | $10^{-9}$ |

If an error is below its floor on every grid, it passes by the floor, and its order is reported as not determinable. The pointwise and time-RMS interface-flux errors are reported with 95 % CIs and are not gated. A lower CI bound below 0.7 is stated explicitly.

### 3.3 Density-ratio gates (D-series)

- **D1. Ratio 1 recovers M19 exactly.** At $r=1$, $U\equiv0$ and the advective term is exactly zero. On every grid, the final $\phi$, $T$, energies, regrouping log and front trace must be **bitwise identical** to `run_2d(..., planar_cutcell=PlanarCutCellOptions())` with the same inputs. The T9–T12 errors must equal the M19 report values exactly: for example, the $N_x=400$ front error is $7.56\times10^{-8}$ m to the printed digits, and the full value is compared bitwise.
- **D2. Invariance in the density ratio.** For $r\in\{0.1,10^{-3}\}$, compared with $r=1$ on the same grid:
  - (a) **Primary.** The regrouping step sequences are identical. Then $\max_n|s_r-s_1|\le4\,n\,N_x\,u\,\delta(t_0)$ and $\max|T_r-T_1|\le4nu(T_w-T_{\text{sat}})$.
  - (b) **Fallback**, used only if a regrouping falls on a different step because round-off moves $s$ across a regrouping threshold. Each such step is logged with its face distance. Then $\max_n|s_r-s_1|\le0.1\,e_{\text{T9}}(h)$, a tenth of that grid's own front error.
  - Anything else fails D2.
- **D3. Phase-profile distortion across the velocity jump.**
  - Let $D(t)=\max_i|\phi_i-\phi^{\log}_i(s)|$, where $\phi^{\log}(s)$ is the logistic cell-average profile mass-matched to the current $s$ (the `stefan_initial_state` construction).
  - Let $\Delta D_r=\max_t|D_r(t)-D_1(t)|$ be the excess over the matched-density run on the same grid, and $U_{\max}=\max_tU(t)$.
  - **D3a (bound, every grid):** $\Delta D_r\le U_{\max}/\gamma$, about $3\times10^{-3}$. Basis: a velocity jump $\Delta u$ across a conservative Allen–Cahn profile perturbs it by $O\big(\tfrac14\Delta u/\gamma\big)$, so the bound has a margin of 4.
  - **D3b (linearity in the jump, every grid):** $\Delta D_{10^{-3}}/\Delta D_{0.1}\in[0.89,1.39]$, i.e. the prediction $0.999/0.9=1.11$ within $-20\,\%/+25\,\%$. This is used only if both values exceed the absolute floor $10^{-9}$; otherwise both must be $\le10^{-9}$.
  - **D3c (grid behaviour):** $\Delta D_r$ on the finest grid must lie within a factor $[0.5,2]$ of its value at $N_x=200$. The quantity is a continuum effect of order $u/\gamma$, so it must not vanish or grow under refinement.
  - Also reported, not gated: $\min\phi$, $\max\phi$, and the offset between the half-height and mass fronts.

### 3.4 Stage 1 decision

- **GO** requires R1–R4, T1–T12 on all 15 runs, D1–D3, and a clean suite (all tests, the 3 strict xfails unchanged, only the 1 known warning).
- **NO-GO** otherwise. Stage 2 does not start without a Stage 1 GO.

## 4. Stage 2: non-periodic opt-in projection

### 4.1 Planned change (new module only)

- **New module.** `src/open_projection.py`, with tests in `tests/test_open_projection.py`. Nothing imports it by default. `solver.py`, `flow.py`, `pressure.py` and `operators.py` are not edited.
- **Grid.** A staggered (MAC) velocity: $u$ on x-faces with shape $(N_y,N_x+1)$, $v$ on y-faces (periodic in $y$), and a cell-centred potential $\psi$.
- **Projection.** A kinematic projection $\mathbf u=\mathbf u^*-G\psi$ with $DG\psi=D\mathbf u^*-S_V$, where $S_V=\dot m'''\,(1/\rho_v-1/\rho_l)$ is the volume-expansion source. $DG$ is the compact 5-point Laplacian, so $D\mathbf u=S_V$ holds to round-off by construction. That cannot hold on the existing collocated path, whose central $2h$ gradient and divergence do not compose to the compact Laplacian used by the FFT solve.
- **Boundary conditions.**
  - Wall $x=0$: $u=0$ (Neumann for $\psi$).
  - Outlet $x=L_x$: $\psi=0$ on the face (Dirichlet, ghost $\psi_{N_x}=-\psi_{N_x-1}$), so the net expansion leaves through the outlet.
  - $y$ periodic.
- **Solver.** DCT-IV in $x$ (the exact eigenbasis of Neumann–Dirichlet at faces, with eigenvalues $(2\cos((k+\tfrac12)\pi/N_x)-2)/\Delta x^2$), FFT in $y$, using `scipy.fft`, which is already a dependency. The operator is nonsingular, so there is no zero-mean compatibility condition.
- **Coupling.** Each step computes $S_V$ from the same $\dot m'''$ that drives the phase source, projects with $\mathbf u^*=0$, and uses the resulting face velocity in place of the Stage 1 prescription. Everything else is as in Stage 1.

### 4.2 Projection gates (P-series, preregistered separately from the thermal gates)

Notation: $\kappa=\lambda_{\max}/\lambda_{\min}$ of the discrete operator, computed exactly from the eigenvalues ($\approx5.2\times10^5$ at $N_x=400,N_y=4$), and $\tau_P=4\,u\,\kappa\,(\|D\mathbf u^*\|_\infty+\|S_V\|_\infty)$.

**Stand-alone (run first; no coupled Stage 2 run before all pass).**

- **P1. Inversion.** For a seeded random $\psi$ on $\{32,64,128,256\}^2$ and $(400,4)$, the solve of $DG\psi$ returns $\psi$ with $\|\cdot\|_\infty\le4u\kappa\|\psi\|_\infty$.
- **P2. Manufactured solution, second order.** $\psi=\cos(\pi x/2L_x)\,(1+0.3\sin(2\pi y/L_y))$ satisfies both x-conditions. With $e(h)\le2e(h_{\min})(h/h_{\min})^2+10^{-12}$ and the fitted order in $[1.8,2.2]$ on $N\in\{32,64,128,256\}$.
- **P3. Divergence equals the source.** $\max|D\mathbf u-S_V|\le\tau_P$ for (a) a laterally uniform logistic-kernel source and (b) a laterally non-uniform smooth source, $(1+0.5\cos(2\pi y/L_y))\,w(x)$.
- **P4. Global volume-expansion balance.** $\big|\sum_y u_{N_x}\Delta y-\sum S_V\Delta x\Delta y\big|\le\tau_P\,L_xL_y$, i.e. the discrete divergence theorem with wall flux exactly 0.
- **P5. Wall.** $u$ on the wall face is exactly zero (bitwise).
- **P6. Regression of the existing path.**
  - `src/pressure.py`, `src/flow.py`, `src/operators.py` and `src/solver.py` have git blob hashes equal to those at `d649306`.
  - All existing Poisson and projection tests pass unchanged: `test_poisson_manufactured.py`, `test_verification_3d.py`, `test_bubble_convergence.py`, `test_consistency_2d_3d.py`.
  - A new golden test records, **before any Stage 2 code is written**, the bitwise outputs of `solve_poisson_2d`, `solve_poisson_3d` and `ns_step_2d` on seeded inputs, and asserts them afterwards.

**Coupled (every Stage 2 run).**

- **P7. Divergence.** P3 at every step.
- **P8. Outlet consistency, exact.** The cumulative outlet volume $L_y\int u_{\text{out}}\,dt$ equals $(1-r)(s-s_0)L_y$ within $4\,n\,N_x\,u\,\delta(t_0)L_y$ at every record. Per step, $u_{\text{out}}=(1-r)\dot s_{\text{computed}}$ within $\tau_P L_x$.
- **P9. Outlet accuracy against the analytical outflow.** The cumulative outflow error against $(1-r)(s_{\text{exact}}(t)-s_{\text{exact}}(t_0))$ uses the T9 rule ($K=2$, $p=2$, order in $[1.7,2.5]$, floor $10^{-9}$ m). The pointwise $u_{\text{out}}$ against $u_l(t)$ is reported with its CI and is not gated, consistent with the pointwise-flux policy.
- **P10. Ratio 1.** $S_V\equiv0$, so $\mathbf u\equiv0$ bitwise, and the run is bitwise identical to Stage 1 at $r=1$, and hence to M19 (D1), at $N_x=200$.

### 4.3 Thermal and phase gates in Stage 2

- T1–T12 and D2–D3 as in Stage 1, with Stage 2's computed velocity.
- **S1. Stage consistency.** For each $r<1$ and grid, $\max_n|s^{(2)}-s^{(1)}|$ obeys the D2 rule (primary or fallback), since $s$ is independent of the velocity in exact arithmetic.
- The difference between computed and prescribed $U$ is reported.

### 4.4 Stage 2 decision

- **GO** requires P1–P10, T1–T12, D2, D3 and S1 on all 10 runs ($r\in\{0.1,10^{-3}\}$ times 5 grids) plus the P10 run, and a clean suite.
- **NO-GO** otherwise. No default changes, and no `run_2d` wiring, in either case. Wiring would be a separate milestone.

## 5. Pre-implementation finding to settle first (reported, not a GO criterion)

**F1. Expansion-source convention of the existing projection.**

- `flow.ns_step_2d` projects the momentum $\mathbf w=\rho\mathbf u$ with $\nabla\!\cdot\mathbf w=\dot m'''(1-\rho_v/\rho_l)$, then sets $\mathbf u=\mathbf w/\rho^{n+1}$.
- For the planar problem of §1.1, $\int\nabla\!\cdot(\rho\mathbf u)\,dx=\rho_lu_l=m''(\rho_l/\rho_v-1)$, while $\int\dot m'''(1-\rho_v/\rho_l)\,dx=m''(1-r)$. Those differ by the factor $\rho_l/\rho_v$, which is 1000 at $r=10^{-3}$.
- Separately, the collocated operators do not give $\nabla\cdot\mathbf w=$ source to round-off.
- **Plan.** Before Stage 2, I will derive the discrete statement against Roccon (2025) Eqs. 15–20, including how Roccon defines $\dot m'''$. Then I will record it in the Stage 1 report as either a confirmed known-defect candidate (KD-2) or a documented convention, with the evidence.
- M20 does **not** change the existing path in either case, and no existing test is altered.

## 6. CPU budget (estimates from M19: 143.6 CPU s for 5 grids to 40 s plus Case A, about 115 s for the 5-grid refinement set alone; suite 82 s)

| Item | Stage 1 | Stage 2 |
|---|---:|---:|
| Reference qualification R1–R4 (`ForwardStefan`, 3 ratios times 2 node counts) | 40 | – |
| Development and smoke | 30 | 40 |
| Pilots (400 steps at $N_x=400$, per ratio) | 5 | 5 |
| Projection stand-alone gates P1–P6 | – | 15 |
| Gate runs: Stage 1, 3 ratios times 115 s times 1.3 (advection) | 450 | – |
| Gate runs: Stage 2, 2 ratios times 115 s times 1.8 (projection), plus P10 at $N_x=200$ | – | 460 |
| New tests | 10 | 15 |
| Final suite | 90 | 90 |
| **Estimate** | **625** | **625** |
| **Ceiling** | **900** | **900** |

Before each stage, I check free disk space and memory pressure. I project each stage's cost from its pilot: $1.5\times$ the projected gate cost plus a 110 s suite reserve. If that exceeds the remaining ceiling, I stop and leave the stage PENDING with the exact commands. Grids and ratios are not cut to fit.

## 7. Stop conditions (halt mid-stage, report, do not retune)

1. **Reference.** Any of R1–R4 fails. Stop before any coupled run.
2. **D1.** Ratio-1 bitwise recovery fails on any grid. This means a harness defect: stop before running $r<1$.
3. **Exact check.** Any T1–T8 violation (energy, impulse, mass, temperature bound, crossing count, row identity, reversal, positivity exception, nonzero liquid sensible energy). Stop the stage at the first occurrence and report the run, step and size.
4. **Projection.** Any of P1–P6 fails. No coupled Stage 2 run. A P7 or P8 violation in a coupled run stops Stage 2 at the first occurrence.
5. **Invariance.** D2 or S1 fails beyond its fallback rule.
6. **Shared code.** Any need to edit `pressure.py`, `flow.py`, `operators.py`, `solver.py` or an existing test. Stop and ask.
7. **Budget.** The pilot projection exceeds the remaining ceiling, or the ceiling is reached mid-stage. Stop and leave PENDING with commands.
8. **Wrong definitions.** Accuracy gates (T9–T12, P9, D3) are scored as registered and never re-scored. A criterion found to be mis-specified is reported as such, as with M18c. It is corrected only in a new, prospectively registered amendment, after review.

## 8. Deliverables per stage

- **Scripts:** `scripts/heatflux_audit/m20*.py`.
- **Results:** JSON with provenance in `scripts/heatflux_audit/results/`.
- **Tests:** offline, deterministic, CPU only.
- **Report:** `docs/audit/MILESTONE_20_REPORT.md`, with the stage outcome, every gate value, regrouping logs, CPU used and the F1 finding.
- **Stage 2 only:** `src/open_projection.py` and its tests.
- **README:** no changes in M20.

---

## Amendment A (committed before any Stage 1 run; supersedes the sections above where they conflict)

**A0. Status.**

- **Stage 1 is approved; Stage 2 is on hold.**
- **F1 is resolved as a defect: [KD-2](KNOWN_DEFECTS.md).**
  - The existing projection implements Roccon's Eq. 3 verbatim. Integrated across a planar interface, Eq. 3 gives the jump of $\rho u$ as $\dot m''(1-r)$. That is correct when vapour leaves the domain (Roccon §3.1) and short by a factor $\rho_l/\rho_v$ when liquid is displaced (Roccon §3.2 and M20).
  - The diagnostic at $r=0.1$ gives an Eq. 3 integral of $0.0990$ of the exact value, and a projected $u_l$ of $0.0861$ of the exact value.
- **Mapping for M20.** $\dot m''=\rho_v\dot s$ (vapour at rest); $\dot m'''=\dot m''\,w/(\Delta x\sum w)$, the M19 normalised kernel; the volume source is $S_V=\dot m'''(1/\rho_v-1/\rho_l)$. Stage 1 does not use `flow.py` at all.

**A1 (item 2a). Prescribed liquid velocity inside the diffuse interface: the kernel profile, not a sharp step.**

- **Definition.** On x-faces $f=0,\dots,N_x$, $u_f=U(t^n)\,C_f$ with $C_f=\sum_{i<f}w_i/\sum_iw_i$ and $U(t)=(1-r)\,\dot s_{\text{exact}}(t)$ (Roccon Eq. 28). Here $w=\phi(1-\phi)$ is the same pre-update kernel that carries the phase source in that step and row. Hence $C_0=0$ (vapour wall), $C_{N_x}=1$ (outlet), and the discrete divergence $(u_{f+1}-u_f)/\Delta x=U\,w_i/(\Delta x\sum w)$ is exactly $S_V$ evaluated with the exact rate.
- **Why this profile.**
  - (i) It satisfies the volume constraint $\nabla\cdot\mathbf u=S_V$ cell by cell, which KD-2 identifies as the correct form for liquid displacement. It is **not** consistent with Eq. 3's $\nabla\cdot(\rho\mathbf u)$, which is the defect.
  - (ii) For laterally uniform rows, it is exactly what the Stage 2 MAC projection would produce from the same source. So Stage 1 isolates the advective effect of the very field Stage 2 will compute.
  - (iii) A sharp step at the cut-cell front $s$ would put the whole divergence in one face. No diffuse source or projection can produce that, and it would advect half of the profile at $U$ and half at 0. That is a modelling artefact, not a property of the physics.
- **Velocity in the vapour tail.** On the vapour side, $u$ is small but not zero ($\propto$ the kernel tail). The thermal operator ignores velocity (conduction only), so this affects only $\phi$. $\max|u|$ for $x<s-6\varepsilon$ is reported.
- **Gate D3 refers to this choice.** The distortion it bounds is the response of the conservative Allen–Cahn profile to a velocity that rises from about 0 to $U$ across the kernel width, a few $\varepsilon$. That is the basis of the $\tfrac14U/\gamma$ estimate. The bound $\Delta D\le U_{\max}/\gamma$ is unchanged. No sharp-step run is made.

**A2 (item 2b). Which front the gates use, and why D2 is compatible with distortion.**

- **The gated front is the phase-mass front $s=\Delta x\sum\phi$ of row 0.** It is also the cut-cell thermal front: the route moves the thermal geometry to $s$ every step, so the two are the same number. The $\phi=\tfrac12$ (half-height) crossing is **reported only**; its offset from $s$ is part of the D3 diagnostics.
- **Why $s$ and the temperatures do not depend on the distortion.**
  - Per step, $s^{n+1}=s^n+\Delta t\,\dot s^n$ plus round-off: the advection telescopes (wall flux 0, outlet flux at most $2\times10^{-27}$), and the source is normalised, $\Delta x\sum\dot m'''=\rho_v\dot s$, for any $\phi$ shape.
  - $\dot s^n$ comes from the thermal pre-step, which uses only the sensible energies and $s$.
  - So distortion changes where in $\phi$ the vapour sits, but not how much there is. The thermal state is a function of the $s$ history alone.
- **D2 is therefore stated on $s$, the thermal state and the regrouping log only.** $\phi$, $w$ and the half-height front are excluded, because they do depend on $r$ through the distortion. Its primary and fallback rules are unchanged.

**A3. Execution order (replaces §3.4 and §7 where they conflict).**

1. **D1 first.** Run $r=1$ on all five grids with the M20 harness. Then:
   - (a) Every stored M19 refinement metric in `results/milestone_19.json` must be reproduced with exact float equality. That covers front, wall, latent and sensible errors, pointwise and RMS flux, temperature extremes, energy, impulse and mass residuals, and the full regrouping log.
   - (b) At $N_x\in\{100,141\}$, the final $\phi$ and $T$ arrays and the front trace must be bitwise equal to a fresh `run_2d(..., planar_cutcell=...)`.
   - **Stop immediately if D1 fails.**
2. **R1–R4**, the reference qualification.
3. **A 400-step pilot** at $N_x=400$, $r=10^{-3}$. Projection with $1.5\times$ headroom plus a 110 s suite reserve must fit the 900 s ceiling.
4. **$r=0.1$ and $r=10^{-3}$** on all five grids, with gates T1–T12 and D2–D3.
5. New tests and the full suite.

**A4. CPU accounting.** The F1 diagnostic used 0.3 CPU s and is outside the Stage 1 ceiling. The Stage 1 ceiling of 900 CPU s covers steps 1–5. If a step's own cost exceeds the remaining ceiling, the stage stops and is left PENDING with the exact command.

---

## Amendment B (WRITTEN AFTER THE STAGE 1 FAILURE; committed before any Stage 1′ run)

**B0. Status and provenance.**

- This amendment was written after Stage 1 stopped (§7.3), with knowledge of its values:
  - at $r=0.1$, $N_x=100$: energy residual $1.672\times10^{-9}$ and impulse $1.671\times10^{-9}$ J/m²;
  - D2 temperature difference $5.9\times10^{-11}$ K against a bound of $3.4\times10^{-11}$ K.
- **Stage 1 remains NO-GO as recorded and is not re-scored.** Stage 1′ is a new, complete run under this amendment.
- Option (b) of the Stage 1 report is adopted. Option (a), zero phase flux at the outlet, is **not** adopted. It appears only as a labelled counterfactual in `m20_diag.py`.
- A0's description of F1 is superseded by the revised [KD-2](KNOWN_DEFECTS.md): it is a limitation of this code's use of Roccon Eq. 3 when liquid is displaced through an outlet. Whether the paper's setup differs has not been determined.

**B1. T1′: outlet latent outflow booked.**

- **Definitions.** Per row, $O(t^n)=\sum_{m<n}\Delta t\,F^m_{N_x}$ is the accumulated phase volume that left through the outlet ($F_{N_x}=\phi_{N_x-1}u_{N_x}$, unchanged from A1). $L=\rho_vh_{lv}$.
- **Gated residuals.**
  - Energy: $R_E=\big(\sum E+Ls\big)-\big(\sum E_0+Ls_0\big)-W+L\,O$, where $W$ is the accumulated wall heat.
  - Impulse: $R_I=I+L\,O$, where $I$ is the accumulated `motion_mismatch`. That is $L(s^{n+1}-s^n)-\Delta t\,[q]$, so the outflow contributes exactly $-L\,\Delta t\,F_{N_x}$ per step.
- **Bounds.** $\max_n|R_E|\le4nuX'$ and $\max_n|R_I|\le4nuX'$, with $X'=X+L\max_nO$.
- The unbooked residuals (the Stage 1 T1 quantities) are reported in every run, not gated.

**B2. D2′: invariance in $r$ with the outflow accounted for.**

- **Primary** (requires identical regrouping step sequences):
  - **Front.** $\max_n\big|s_r-s_1+O_r\big|\le4\,n\,N_x\,u\,\delta(t_0)$. Outflow is the only way the front changes with $r$, so the outflow is added back exactly.
  - **Temperature.** $\max|T_r-T_1|\le4nu(T_w-T_{\text{sat}})+2\,G_0\,\max_n|s_r-s_1|$.
    - $G_0=\rho_vh_{lv}\dot s(t_0)/k_v$ is the exact interface temperature gradient at the start, which is its maximum over the run.
    - A front shift $\delta s$ moves the near-interface temperatures by at most about $G\,\delta s$ to first order; the factor 2 is a margin.
- **Fallback** (regroupings shifted by round-off): unchanged from D2(b).

**B3. Reported, not gated.**

- The far-liquid $\phi$ maximum (over $x\ge s+20\varepsilon$) at every record.
- The outlet phase outflow $O$, and the unbooked T1 residuals.

**B4. Unchanged.**

- D1 (run first; stop if it fails), R1–R4, T2–T12, D3a–D3c, the A3 execution order and the §7 stop conditions.
- The ceiling is **900 CPU s** for Stage 1′, covering the gated run, new tests and the final suite. The labelled diagnostics in `m20_diag.py` are accounted separately.

**B5. Command.** `.venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap 790 --amendment B`, which leaves the 110 s suite reserve. Results go to `scripts/heatflux_audit/results/milestone_20_stage1prime.json`.
