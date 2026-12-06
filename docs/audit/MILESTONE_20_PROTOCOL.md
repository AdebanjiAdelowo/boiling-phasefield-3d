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

---

## Amendment C (written after M21; committed before any Stage 2 code or run)

**C0. Status and provenance.**

- Written on 2026-12-06, after the M21 report (`56b2a79`, NO-GO). No Stage 2 code exists and no Stage 2 run has been made. The Stage 1′ results (passed under Amendment B) and the M21 results are known.
- **What this amendment supersedes.** Condition 2 of the [design-note addendum](M20_KD2_DESIGN_NOTE.md) says option (i) "is verified only after the KD-3 fix". That cannot be met: M21 is NO-GO and no KD-3 fix exists. The reason for the condition still stands. Every change in $\phi$ enters the option (i) source, so KD-3 far-field growth would add a spurious bulk divergence of order $(\rho_l-\rho_v)\,\partial_t\phi$. This amendment controls that with a paired counterfactual (C4) and a direct far-field bound (C5) instead of a prior fix.
- **M21 stands as NO-GO.** The `bounded` phase normal is used here only as a counterfactual instrument. It is not selected, not made a default, and its results never stand in for the gates of the primary (`legacy`) run.
- **Unchanged scope exclusions (§0 and §4.1).** No edit to `pressure.py`, `flow.py`, `operators.py`, `solver.py` or any existing test; no `run_2d` wiring; no default change; no 2-D/3-D change to `ns_step_2d` or `ns_step_3d`. The mirror configuration (liquid at rest, vapour displaced) is **not** in this amendment and is left for a later milestone.

**C1. Source: design-note option (i) replaces the $S_V$ source of §4.1.**

- **Why.** §4.1 projects a velocity with $D\mathbf u=S_V$ and $\mathbf u^*=0$. That is option (ii), the volume form, restricted to a kinematic projection. It is correct for this planar case, but it does not carry over to the momentum ($\mathbf w=\rho\mathbf u$) projection of `ns_step_2d`/`ns_step_3d`, which is where KD-2 sits. The design note recommends (i) for that reason. The cost of choosing (i) is its exposure to KD-3, handled by C4 and C5.
- **Definition (per row and step).**
  - $\rho_i=\rho_l+(\rho_v-\rho_l)\phi_i$, cell-centred.
  - Momentum source $S_{M,i}=-(\rho_i^{n+1}-\rho_i^n)/\Delta t=(\rho_l-\rho_v)(\phi_i^{n+1}-\phi_i^n)/\Delta t$, with $\phi^{n+1}$ from the phase update of the same step (all of $A$: source, advection, Allen-Cahn diffusion and sharpening).
  - Projection on the §4.1 MAC grid with the §4.1 solver and boundary conditions: $\mathbf w=\mathbf w^*-G\psi$, $DG\psi=D\mathbf w^*-S_M$, $\mathbf w^*=0$. Wall face $w=0$; outlet $\psi=0$.
  - Face velocity $u_f=w_f/\rho_f$, with $\rho_f=\tfrac12(\rho_{i-1}+\rho_i)$ on interior faces and $\rho_f=\rho_{N_x-1}$ on the outlet face, all at $n+1$.
  - **Lag.** The phase update of step $n$ advects with $u^n$, the face velocity projected at the end of step $n-1$. For the first step, $u^0$ is the Stage 1 prescribed profile of A1 at $t_0$, so there is no start-from-rest transient.
- **Exact consequences used by the gates.** $D\mathbf w$ telescopes with wall flux 0, so per row $w_{\text{out}}^{n+1}=\Delta x\sum_iS_{M,i}=(\rho_l-\rho_v)(s^{n+1}-s^n)/\Delta t$, with $s=\Delta x\sum\phi$ the phase-mass front (which already includes the outlet phase outflow of Amendment B).

**C2. P-series under C1 (replaces P3, P4, P7, P8 and P9 where they conflict).**

- **P3′, P4′, P7′.** As P3, P4 and P7, with $\mathbf w$ in place of $\mathbf u$ and $S_M$ in place of $S_V$. P3′ uses the same two synthetic sources, scaled as momentum sources.
- **P8′. Mass ledger, exact (every step and record).** Per row, $M^n=\Delta x\sum_i\rho_i^n$ and $\big|M^n-M^0+\sum_{m\le n}\Delta t\,w_{\text{out}}^m\big|\le4\,n\,N_x\,u\,\rho_lL_x$. Per step, $\big|w_{\text{out}}^{n+1}-(\rho_l-\rho_v)(s^{n+1}-s^n)/\Delta t\big|\le\tau_PL_x$.
- **P9′. Outflow accuracy.** The cumulative outlet volume $V(t)=\sum\Delta t\,u_{\text{out}}$ against $(1-r)\big(s_{\text{exact}}(t)-s_{\text{exact}}(t_0)\big)$, with the T9 rule ($K=2$, $p=2$, order in $[1.7,2.5]$, floor $10^{-9}$ m). Pointwise $u_{\text{out}}$ against $u_l(t)$ is reported with its CI, not gated.
- **P1, P2, P5, P6 and P10 unchanged.** For P10, $\rho_l=\rho_v$ makes $\rho$ independent of $\phi$, so $S_M\equiv0$ and $\mathbf w\equiv0$ bitwise.

**C3. Static-interface gate (run after P1–P6, before any phase-change run).**

- **Case.** $r=10^{-3}$; phase source off ($\dot m'''\equiv0$); thermal update off; the flat $t_0$ profile of `stefan_initial_state`; $u^0=0$; the same steps as the refinement runs ($t_0=24.7$ s to 40 s). Grids $N_x\in\{100,200,400\}$, each with `legacy` and `bounded`.
- **Measured.** Peak $|u_f|$ and $|w_f|$ over all faces and steps, split into vapour side ($x<s$) and liquid side, with the history every 0.5 s.
- **SI1 (bound).** $\max|u_f|\le10^{-2}\,U_{\min}$ on every grid and normal, where $U_{\min}=(1-r)\,\dot s_{\text{exact}}(40\ \text{s})=2.42\times10^{-4}$ m/s. So the bound is $2.42\times10^{-6}$ m/s, 1 % of the smallest physical liquid speed in the coupled runs.
- **SI2 (grid trend).** For each normal, the peak at $N_x=400$ is no larger than at $N_x=100$. The fitted order over the three grids is reported. If every peak is below the floor $10^{-12}$ m/s, SI2 passes by the floor.
- **SI3 (pairing).** For each grid, the `legacy` and `bounded` peaks lie within a factor $[0.5,2]$ of each other, or both are below the floor.
- **Stop if any of SI1–SI3 fails.** No coupled run is made.

**C4. Paired counterfactual (every coupled Stage 2 run).**

- Each coupled run ($r\in\{0.1,10^{-3}\}$, 5 grids) is made twice: `phase_normal="legacy"` (**primary**; all §4 and Amendment C gates are scored on it) and `phase_normal="bounded"` (**counterfactual**).
- **C4a (outflow).** $\max_{\text{records}}|V_{\text{leg}}-V_{\text{bnd}}|\le0.1\max\big(e_{P9'}(h),10^{-9}\ \text{m}\big)$, using the primary run's P9′ error on that grid.
- **C4b (front).** $\max_n|s_{\text{leg}}-s_{\text{bnd}}|\le0.1\max\big(e_{T9}(h),10^{-9}\ \text{m}\big)$.
- **C4c (counterfactual exact checks).** The `bounded` run must pass T1′, T2–T8, P7′ and P8′. A failure is a harness defect and stops the stage. Its accuracy metrics are reported, not gated.
- **Reading.** Agreement means KD-3 does not measurably affect the KD-2 quantities over this horizon. Disagreement is NO-GO: contamination cannot be ruled out, and no attempt is made to decide which run is right.

**C5. Far-field source bound (both normals, every record).**

- $F(t)=\big|\sum_{x_i\ge s+20\varepsilon}S_{M,i}\,\Delta x\big|\,\big/\,\big|\sum_iS_{M,i}\,\Delta x\big|\le10^{-4}$.
- Basis: there is no phase change beyond $s+20\varepsilon$, so all of this numerator is spurious. The bound is fixed before any run. For context, the KD-3 diagnostics measured far-field $\phi\le4.3\times10^{-7}$ after 60 s at $N_x\le200$; this horizon is 15.3 s.
- The far-field $\phi$ maximum (B3) and $F(t)$ are reported at every record for both runs.

**C6. Thermal, phase and stage gates.** T1′ (B1), T2–T12, D2′ (B2), D3a–D3c and S1 (with the B2 rule) are scored on the primary run as registered. The velocity profile is now $w/\rho$ rather than the A1 kernel profile; the D3 bounds are not changed for that.

**C7. Execution order (replaces §4 ordering where it conflicts).**

1. The P6 golden test of the existing path, committed **before** any Stage 2 code.
2. `src/open_projection.py` and P1, P2, P3′, P4′, P5, P6. Stop if any fails.
3. C3 static interface (3 grids × 2 normals). Stop if it fails.
4. A 400-step pilot at $N_x=400$, $r=10^{-3}$, both normals, for the budget check.
5. P10 at $N_x=200$ (`legacy` only).
6. Coupled paired runs, $r=0.1$ then $r=10^{-3}$, coarse to fine.
7. New tests and the full suite.

**C8. Stop conditions (added to §7).** Any of SI1–SI3, C4a–C4c, C5, P7′ or P8′ fails: stop at the first occurrence and report the run, step and size. Gates are never re-scored or retuned; a mis-specified criterion is corrected only in a new amendment after review.

**C9. CPU budget and command.**

| Item | CPU s |
|---|---:|
| Development and smoke | 60 |
| P1–P6 stand-alone | 15 |
| C3 static interface, 3 grids × 2 normals | 300 |
| Pilots (both normals) | 10 |
| P10 | 30 |
| Coupled runs, 2 ratios × 2 normals × 115 s × 1.8 | 830 |
| New tests | 20 |
| Suite, before and after | 190 |
| **Estimate** | **1,455** |
| **Ceiling** | **1,800** |

- The §6 rule applies: if the pilot projection ($1.5\times$ plus a 200 s suite reserve) exceeds what is left, the stage stops and is left PENDING with the exact commands. Grids, ratios and normals are not cut to fit.
- Before running: check free disk space (23 GiB free, 95 % used, at the time of writing) and memory pressure.
- **Command.** `.venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap 1600 --amendment C`. Results go to `scripts/heatflux_audit/results/milestone_20_stage2.json`.

**C10. Approval.** This amendment is written for review. No Stage 2 code is written until it is approved.

---

## Amendment D (written after the Amendment C stop; committed before any Amendment D code or run)

**D0. Status and provenance.**

- Written on 2026-12-06 with knowledge of the Amendment C result (`4c4ba04`):
  - P1–P6 passed;
  - all six C3 static runs diverged within 9 to 12 steps, with both normals;
  - development smoke at $N_x=100$ showed vapour-side source growth of about 3.9 per step at $r=0.1$ and 9.5 at $r=10^{-3}$.
- **Stage 2 under Amendment C stays NO-GO** as recorded and is not re-scored. Stage 2 under this amendment is a new, complete run.
- **What D changes.** It replaces C1, the lagged momentum split, with a same-step, discretely consistent scheme (D1). It restates the gates that depend on the scheme (D2, D5). Everything else in Amendment C stands unless stated: C0's rationale and scope, C3, C4, C6 and C8.

**D1. Scheme: same-step volume projection with consistent advective fluxes (replaces C1).**

Per step, for all rows, starting from $\phi^n$:

1. **Non-advective rate.** $A'_i$ is the output of `phase_rhs_1d` (the logistic phase source plus Allen–Cahn diffusion and sharpening, with the selected normal). For $r<1$, $A'$ excludes advection.
2. **Projection.** Use the §4.1 MAC grid, solver and boundary conditions (`src/open_projection.project`, unchanged), with $\mathbf u^*=0$: $D\mathbf u=S_D$, where $S_D=(1-r)A'$. The wall face is exactly 0 and $\psi=0$ at the outlet.
3. **Advection with the same $\mathbf u$.** $\phi^{n+1}=\phi^n+\Delta t\,[A'-D(\phi_f\mathbf u)]$.
   - $\phi_f$ is the arithmetic mean on interior faces and $\phi_{N_x-1}$ on the outlet face. Wall flux is 0. These are the Stage 1 fluxes.
   - If $\mathbf u$ is identically zero, the advective term is skipped, as in `m20.run`.
4. **Thermal update** unchanged: the M19 route, with the front $s=\Delta x\sum\phi$.

**Exact consequences used by the gates.**

- **Mass.** With $\rho=\rho_l+(\rho_v-\rho_l)\phi$ and the face density $\rho_f=\rho_l+(\rho_v-\rho_l)\phi_f$ (`face_density_x`), $\rho_l(1-r)=\rho_l-\rho_v$ gives
  $$\rho^{n+1}-\rho^n=-\Delta t\,D(\rho_f\mathbf u)+\Delta t\,\rho_l\big(S_D-D\mathbf u\big).$$
  So discrete continuity, the target of design-note option (i), holds to the projection residual, with no lag and no division by $\rho$.
- **Outlet.** Per row, $(\rho_f u)_{\text{out}}=(\rho_l-\rho_v)(s^{n+1}-s^n)/\Delta t$, to the same residual.
- **Source part.** $(1-r)\,\dot m'''/\rho_v=\dot m'''(1/\rho_v-1/\rho_l)$, the volume source $S_V$ of §4.1. The Allen–Cahn part, $(1-r)\times$ Allen–Cahn, is the term whose spurious velocity C3 bounds.
- **Ratio 1.** $S_D\equiv0$, so $\mathbf u\equiv0$ and the run is the Stage 1 / M19 arithmetic.

**Why the C1 feedback is absent (heuristic; C3 is the test).**

- $\mathbf u$ is a linear function of $A'(\phi^n)$ alone, so there is no velocity state carried between steps.
- In the vapour ($\phi\approx1$), $D(\phi_f\mathbf u)\approx D\mathbf u=(1-r)A'$. So the step is $\phi^{n+1}\approx\phi^n+\Delta t\,r\,A'$.
- In the liquid ($\phi\approx0$), it is $\phi^n+\Delta t\,A'$.
- The coupling therefore multiplies the existing explicit rate by a factor between $r$ and 1, never by $(\rho_l-\rho_v)/\rho_v$.
- This is an argument, not a result. Stability is decided only by C3 and the stop rule D6.

**D2. P-series under D1 (replaces C2 where they conflict).**

- **P1, P2, P3′, P4′, P5, P6.** Re-run unchanged, because the solver is unchanged.
- **P7″. Divergence (every step).** $\max|D\mathbf u-S_D|\le\tau_D$, with $\tau_D=4u\kappa\|S_D\|_\infty$.
- **P8″. Mass (every step and record), per row.**
  - **Ledger:** $\big|M^n-M^0+\sum_{m\le n}\Delta t\,(\rho_fu)^m_{\text{out}}\big|\le4\,n\,N_x\,u\,\rho_lL_x+\rho_lL_x\sum_{m\le n}\Delta t\,\tau_D^m$, where $M=\Delta x\sum\rho$.
  - **Per step:** $\big|(\rho_fu)_{\text{out}}-(\rho_l-\rho_v)(s^{n+1}-s^n)/\Delta t\big|\le\rho_l\tau_DL_x+4N_xu\,\rho_lL_x/\Delta t$.
  - The second term in each bound is the round-off of evaluating $\Delta x\sum\rho$ and $\Delta x\sum\phi$.
- **P9′.** As C2. The cumulative outlet volume is $V=\sum\Delta t\,u_{\text{out}}$.
- **P10.** As registered: at $r=1$, $\mathbf u\equiv0$, and the run is bitwise equal to Stage 1 at $r=1$, and so to M19, at $N_x=200$.

**D3. Static interface.** C3 unchanged: the case, grids, normals, SI1–SI3, the floor and the stop rule. With D1, the static velocity is driven by $(1-r)\times$ Allen–Cahn alone.

**D4. Paired counterfactual.** C4a–C4c unchanged.

**D5. Far-field source bound (replaces C5).**

- $F(t)=\big|\sum_{x_i\ge s+20\varepsilon}S_{D,i}\,\Delta x\big|\,\big/\,\big|\sum_iS_{D,i}\,\Delta x\big|\le10^{-4}$, at every record and for both normals.
- **Why it changes.** Under D1, $S_D$ is what drives the velocity. Under C1 that was $S_M$. The bound and the region are unchanged.
- $S_M=-(\rho^{n+1}-\rho^n)/\Delta t$ and the C5 ratio computed with it are reported, not gated.

**D6. Stop conditions (added to §7 and C8).**

- Divergence is a gate failure, recorded with its step: a non-finite $S_D$, $\max|S_D|>10^{30}$, or an exception from the thermal operator.
- Any of P7″ or P8″ fails: stop at the first occurrence.
- C8 otherwise unchanged.

**D7. Development smoke (disclosure rule).**

- At most 50 steps at $N_x=100$ for each of $r\in\{1,0.1,10^{-3}\}$, $\phi$-normal `legacy`, coupled only. No static run.
- Every value seen is listed in the report before the gated results. Nothing is changed after it, except crash-to-failure handling.

**D8. Execution order (replaces C7).**

1. P1–P6 (the golden test is already committed at `6f68fcb`).
2. D3 static interface (3 grids × 2 normals). Stop if it fails.
3. Pilot: 400 steps at $N_x=400$, $r=10^{-3}$, both normals and Stage 1′.
4. Ratio-1 base runs (Stage 1 harness, 5 grids). They must reproduce the stored M19 metrics, and D2′, D3 and P10 need them. Then P10.
5. Coupled paired runs, $r=0.1$ then $10^{-3}$, coarse to fine, each followed by its Stage 1′ rerun for S1. The rerun must reproduce the stored Stage 1′ metrics; this is reported.
6. Scoring (T9–T12, P9′, D3a–D3c), new tests, and the full suite.

**D9. CPU budget and command (replaces C9).** The ceiling is 1,800 CPU s for Stage 2 under D, separate from the 89 s used under C. Unlike C9, this table includes the ratio-1 base runs and the Stage 1′ reruns, which C9 omitted.

| Item | CPU s |
|---|---:|
| Development smoke (D7) | 10 |
| P1–P6 | 5 |
| D3 static interface | 300 |
| Pilot | 10 |
| Ratio-1 base runs | 120 |
| P10 | 30 |
| Coupled runs, 2 ratios × 2 normals | 660 |
| Stage 1′ reruns for S1 | 255 |
| New tests | 20 |
| Suite, before and after | 190 |
| **Estimate** | **1,600** |
| **Ceiling** | **1,800** |

- The §6 pilot rule applies: $1.5\times$ the projected cost plus a 200 s suite reserve.
- Check disk space and memory pressure before running.
- **Command.** `.venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap 1600 --amendment D`. Results go to `scripts/heatflux_audit/results/milestone_20_stage2_D.json`.

**D10. Unchanged.**

- No edit to `pressure.py`, `flow.py`, `operators.py`, `solver.py`, `open_projection.py`'s solver functions, or any existing test.
- No `run_2d` wiring, no default change, no 2-D/3-D change.
- The mirror configuration is out of scope.
- The M21 NO-GO stands, and `bounded` is a counterfactual only.
- The strict xfails recording the C1 divergence stay.

**D11. Approval.** This amendment is written for review. No Amendment D code is written until it is approved.

---

## Amendment E (written after the Amendment D stop; committed before any Amendment E code or run)

**E0. Status and provenance.**

- Written on 2026-12-06 with knowledge of the Amendment D result (`982bfea`):
  - the same-step scheme is stable, and P1–P6, SI2 and SI3 pass;
  - SI1 fails: a first-step static dipole velocity of $4.49\times10^{-4}$ m/s on every grid, from Allen–Cahn relaxation of the initial profile entering $S_D$;
  - D7 smoke: $u_{\text{out}}$ within about 0.03 % of exact at $r\in\{0.1,10^{-3}\}$.
- **Stage 2 under Amendments C and D stays NO-GO** as recorded. Stage 2 under this amendment is a new, complete run.
- **The choice.** Option (b) of the Amendment D report: keep the D1 same-step structure, and drop the Allen–Cahn part from the volume source.
- **What E gives up.** Exact local continuity inside the interface. Global mass stays exact. The size of the local violation is measured (E3) but **not gated**; this was decided before any run.
- **Scope of the conclusion.** E verifies the planar, laterally uniform open-outlet route only. A GO here resolves KD-2 for the Roccon §3.2 benchmark configuration on this route. It does **not** change `ns_step_2d`/`ns_step_3d`. A volume-form projection there needs the variable-coefficient treatment discussed in the design note, which is a separate milestone.

**E1. Scheme (replaces D1).**

Per step, for all rows, starting from $\phi^n$:

1. **Rates.** $A'_i$ is the output of `phase_rhs_1d`, unchanged: the logistic source $\dot m'''_i/\rho_v$ plus the Allen–Cahn part $C_i$. $\dot m'''$ is the M19 normalised kernel, as in A0.
2. **Projection.** $D\mathbf u=S_V$ with $S_V=\dot m'''(1/\rho_v-1/\rho_l)$, the §4.1 source. Same MAC solver and boundary conditions as before, $\mathbf u^*=0$, solved in the same step.
3. **Advection.** $\phi^{n+1}=\phi^n+\Delta t\,[A'-D(\phi_f\mathbf u)]$, with the D1 face fluxes. The advective term is skipped if $\mathbf u\equiv0$.
4. **Thermal update** unchanged.

**Consequences.**

- **Laterally uniform rows.** The projected face velocity is $u_f=(1-r)\,\dot s^n\,C_f$, the A1 kernel profile with the exact front speed replaced by the computed one. So Stage 2 under E is Stage 1′ with the computed $\dot s$ in place of the exact one. D3 and S1 compare exactly that.
- **Local continuity residual.** $R_i=(\rho^{n+1}_i-\rho^n_i)/\Delta t+[D(\rho_f\mathbf u)]_i=(\rho_v-\rho_l)\,C_i$, plus the solve residual.
- **Global mass.** `phase_rhs_1d` has zero Allen–Cahn flux at both ends, so $\sum_iC_i\,\Delta x=0$ to round-off. The global mass ledger is therefore exact.
- **Static interface and ratio 1.** With no phase source, $S_V\equiv0$, so $\mathbf u\equiv0$. At $r=1$, $S_V\equiv0$ as well.

**E2. Gates under E1 (replace D2 and D5 where they conflict).**

- **P1–P6** re-run, and **P10** as registered.
- **P7‴. Divergence.** $\max|D\mathbf u-S_V|\le\tau_E=4u\kappa\|S_V\|_\infty$ at every step.
- **P8‴. Global mass, per row, every step.**
  - Notation: $c_m=(\rho_l-\rho_v)\cdot4N_xu\,\|C^m\|_\infty L_x$ is the round-off of $\sum C\,\Delta x$ at step $m$.
  - **Ledger:** $\big|M^n-M^0+\sum_{m\le n}\Delta t\,(\rho_fu)^m_{\text{out}}\big|\le4nN_xu\,\rho_lL_x+\sum_{m\le n}\Delta t\big(\rho_l\tau_E^mL_x+c_m\big)$.
  - **Per step:** $\big|(\rho_fu)_{\text{out}}-(\rho_l-\rho_v)(s^{n+1}-s^n)/\Delta t\big|\le\rho_l\tau_EL_x+4N_xu\,\rho_lL_x/\Delta t+c_n$.
- **C3 (implementation check; SI1–SI3 unchanged).** The static velocity must be **identically zero** on every face and step. SI1–SI3 then pass by the floor. Any nonzero velocity is a harness defect and stops the stage.
- **C4a–C4c** unchanged.
- **D5′. Far-field bound.** As D5, with $S_V$ in place of $S_D$, still $\le10^{-4}$.
- **P9′, T1′, T2–T12, D2′, D3a–D3c and S1** unchanged and scored on the primary run.

**E3. Local continuity, reported only.**

- At every record, for both normals:
  - $L(t)=\tfrac12\sum_i|R_i|\,\Delta x$, the rate at which the dipole moves mass;
  - $L(t)/\big[(\rho_l-\rho_v)\,\dot s_{\text{exact}}(t)\big]$, the same rate relative to the physical interfacial mass rate;
  - the time-averaged $L$ over the run.
- Also the grid trend of $\max_tL$ and of $L$ at 40 s.
- **Not gated.** Interpretation is left to the report. The Amendment D static run makes it likely that $L$ is of order the physical rate during the initial transient.

**E4. Stop conditions.** D6 applies, with $S_V$ in place of $S_D$ and P7‴ and P8‴ in place of P7″ and P8″. A nonzero C3 velocity also stops the stage.

**E5. Development smoke.** The D7 rule applies unchanged: at most 50 steps at $N_x=100$ for each $r$, `legacy`, coupled only, every value disclosed.

**E6. Execution order.** D8, with E in place of D.

**E7. CPU and command.**

- The ceiling is 1,800 CPU s, separate from C (89 s) and D (161 s). The D9 table applies, about 1,600 s.
- The §6 pilot rule applies, with the 200 s suite reserve.
- Check disk space and memory pressure first.
- **Command.** `.venv/bin/python -m scripts.heatflux_audit.m20 --cpu-cap 1600 --amendment E`. Results go to `scripts/heatflux_audit/results/milestone_20_stage2_E.json`.

**E8. Unchanged.** D10 applies. The strict xfails for the C1 divergence stay. The Amendment D tests stay as records of that scheme.

**E9. Approval.** This amendment is written for review. No Amendment E code is written until it is approved.
