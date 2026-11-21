# Milestone 4 derivation · Conservative moving cut-cell thermal interface

**Label: sharp-interface benchmark operator.** The operator derived here discretises the sharp one-phase planar Stefan problem. It is not a discretisation of the diffuse-interface temperature equations (9) to (11) of Roccon (2025). Section 3 states the relation between the two, which holds at the level of integrated mass and energy but not pointwise. The implementation is opt-in (`MirroredStefanOptions(thermal_operator="cutcell")`, `src/cutcell_stefan.py`). The legacy M2 stencil remains the default.

Equation and page numbers for Roccon (2025), *Boiling heat transfer by phase-field method*, Acta Mechanica 236, 5623 to 5638, follow the publisher copy verified in M1 ([closure analysis](HEAT_FLUX_CLOSURE_ANALYSIS.md)). [Publisher DOI](https://doi.org/10.1007/s00707-024-04122-7)

## 1. Why M3 failed, in one balance

At coarse A, elapsed 1.795750 s, the M2 stencil withdrew a fixed share $f\,q_\Gamma$ of the probed interface flux from the last vapour cell, whatever that cell's temperature. With $\rho C_p\Delta x=0.1$ J/(m² K), the cell held $9.6\times10^{-6}$ K of superheat, received 0.2811 W/m² by conduction and lost 0.2921 W/m², and went below saturation ([M3 report](MILESTONE_3_REPORT.md)). The sink was set by a probe two to three cells upstream. Nothing tied it to the local thermal head, so no step size made it positive. The repair must make the outgoing interface flux a positive conductance times the local superheat, with the interface held at saturation, and must use that same flux for the phase change.

## 2. Continuous problem and stored energy

Per half and per unit wall area, with $s\ge0$ the distance from the heated face, superheat $\theta=T-T_{sat}$, front $\delta(t)$ and matched constant properties:

$$
\rho C_p\,\partial_t\theta=k\,\partial_{ss}\theta\quad(0<s<\delta),\qquad
\theta(0,t)=\theta_w,\qquad \theta(\delta^-,t)=0,\qquad
\rho h_{lv}\dot\delta=q_\Gamma\equiv-k\,\partial_s\theta(\delta^-,t),
$$

with saturated, motionless liquid ($\theta=0$) for $s>\delta$. Take saturated liquid as the reference state. The stored energy on $[0,L]$ is then

$$
E(t)=\int_0^{\delta(t)}\rho C_p\,\theta\,ds+\rho h_{lv}\,\delta(t)=E_S+E_L .
$$

For a control volume $\Omega_i(t)=[a_i,b_i(t)]$ whose right end may be the moving interface, Leibniz's rule gives

$$
\frac{d}{dt}\int_{\Omega_i}\rho C_p\theta\,ds=F(a_i)-F(b_i^-)+\rho C_p\,\theta(b_i^-)\,\dot b_i ,\qquad F=-k\,\partial_s\theta .
$$

At $b_i=\delta$ the moving-boundary transport term is $\rho C_p\theta_\Gamma\dot\delta=0$, because $\theta_\Gamma=0$. The cut control volume therefore loses exactly $q_\Gamma$ of sensible heat, and the latent store gains $\rho h_{lv}\dot\delta=q_\Gamma$. Summing over control volumes, the interior faces telescope and

$$
\dot E=q_w-\underbrace{q_\Gamma}_{\text{sensible out}}+\underbrace{q_\Gamma}_{\text{latent in}}=q_w ,\qquad q_w=-k\,\partial_s\theta(0^+).
$$

Latent heat enters the budget once: through the interface flux, which simultaneously sets $\dot\delta$. A volumetric $S_T$ term (Roccon Eq. 11) on top of this would count it twice.

## 3. Relation to the diffuse-interface model

Roccon's model advances $\phi$ with conservative Allen–Cahn (Eq. 1) and source $M=j\,\lvert\nabla\phi\rvert$ (Eq. 2), with $j=(k_v\nabla T_v-k_l\nabla T_l)\cdot n/h_{lv}$ (Eq. 12). It advances temperature with phase-interpolated diffusivity (Eqs. 9 and 10). Under the one-phase saturation assumption (§2.3, §2.5) it drops $S_T$ and imposes $T=T_{sat}$ where $\phi<0.5$.

Two exact integral statements connect the models in the planar matched-density case with $u=0$:

1. **Vapour volume.** Integrate Eq. (1) over a half-domain with zero phase flux at the wall and seam. Then $\frac{d}{dt}\int\phi\,ds=\frac1{\rho_v}\int M\,ds=j/\rho_v$, because $\int\lvert\partial_s\phi\rvert ds=1$ for a monotone profile. So $\delta_V\equiv\int\phi\,ds$ obeys the sharp Stefan mass balance $\rho\dot\delta_V=j$ for **any** monotone profile shape.
2. **Energy.** If $j=q_\Gamma/h_{lv}$ with the same $q_\Gamma$ as the thermal sink, then $\rho C_p\int\theta+\rho h_{lv}\delta_V$ changes only by $q_w$.

What is **not** equivalent:

- **Temperature unknowns.** The operator stores averages over the vapour part of cut cells. It does not use nodal values with $\alpha(\phi)$, and it does not apply the staircase saturation overwrite at $\phi<0.5$.
- **Interface location for heat transfer.** The thermal cut sits at $\delta_V$. The $\phi=0.5$ crossing coincides with $\delta_V$ only if the profile is antisymmetric about its midpoint. For a translating equilibrium logistic this holds up to exponentially small tails, but Allen–Cahn profile deformation breaks it.
- **The interface flux.** It comes from a Dirichlet conductance on the cut geometry, not from Eq. (12) probes at grid offsets.

The operator is therefore a conservative sharp-interface benchmark coupled to the diffuse phase field through the integral constraint 1. It agrees with the diffuse model's sharp-interface limit ($\epsilon\to0$), not with its finite-$\epsilon$ discretisation. A diffuse-consistent discretisation would need a cut location and flux defined from $\phi$ itself, with a proof that it reduces to this operator. That is not attempted here.

## 4. Discrete operator

Cells are $[i\Delta x,(i+1)\Delta x]$, $i\ge0$. The unknown is the **full-cell** average superheat $\bar\theta_i$, so the sensible energy of cell $i$ is $\rho C_p\Delta x\,\bar\theta_i$, and $\bar\theta_i=0$ in cells wholly beyond $\delta$.

**Interface control volume (ICV).** For a merging threshold $\alpha_{\min}\in(0,1]$, define

$$
j=\left\lfloor \delta/\Delta x-\alpha_{\min}\right\rfloor,\qquad V=\delta-j\Delta x\in[\alpha_{\min}\Delta x,(1+\alpha_{\min})\Delta x).
$$

The ICV is $[j\Delta x,\delta]$. It contains the cut cell $i_c=\lfloor\delta/\Delta x\rfloor$, and also its upstream neighbour whenever the cut cell's own vapour volume is below $\alpha_{\min}\Delta x$. This is conservative cell merging. Its mean superheat is $\theta_\Gamma=\Delta x\sum_{m\ge j}\bar\theta_m/V$, located at the ICV centroid, a distance $V/2$ from the interface. M4 uses $\alpha_{\min}=0.5$.

**Fluxes** (positive away from the wall):

$$
q_w=\frac{k(\theta_w-\bar\theta_0)}{\Delta x/2},\qquad
F_{m+\frac12}=\frac{k(\bar\theta_m-\bar\theta_{m+1})}{\Delta x}\ (m+1<j),\qquad
F_{\mathrm{in}}=\frac{k(\bar\theta_{j-1}-\theta_\Gamma)}{(\Delta x+V)/2},\qquad
q_\Gamma=\frac{k\,\theta_\Gamma}{V/2}.
$$

$q_\Gamma$ imposes $\theta=0$ at the actual interface. Its conductance $2k/V$ is positive, so the sink vanishes with the local thermal head. This is exactly the property the M2 stencil lacked.

**Explicit step** ($n\to n+1$):

1. Interior cells: $\rho C_p\Delta x\,\bar\theta_m^{*}=\rho C_p\Delta x\,\bar\theta^n_m+\Delta t\,(F_{m-\frac12}-F_{m+\frac12})$ for $m<j$, with $F_{-\frac12}=q_w$ and $F_{j-\frac12}=F_{\mathrm{in}}$.
2. ICV: $S_\Gamma^{*}=\rho C_p V^n\theta^n_\Gamma+\Delta t\,(F_{\mathrm{in}}-q_\Gamma)$.
3. Interface. Standalone: $\delta^{n+1}=\delta^n+\Delta t\,q_\Gamma/(\rho h_{lv})$. Coupled: $\delta^{n+1}=\delta_V^{n+1}=\Delta x\sum\phi^{n+1}$, see §6.
4. Re-partition: compute $j'$ from $\delta^{n+1}$. If $j'<j$ (a retreat), add the energies of cells $j',\dots,j-1$ to $S_\Gamma^*$. Share the region energy over $[\min(j,j')\Delta x,\delta^{n+1}]$ with the mean-preserving linear profile that vanishes at the interface, $\theta(r)=2\bar\theta r/V_R$ with $r=\delta^{n+1}-s$. Cell $m$ receives $S_R(r_{hi}^2-r_{lo}^2)/V_R^2$, where $r_{hi},r_{lo}$ are the distances of its faces (clipped to $[0,V_R]$) from the interface. The shares telescope to $S_R$. The round-off remainder is assigned to the largest share.

No clipping, rescaling or temperature correction follows the update.

## 5. Discrete conservation identity

Let $S^n=\rho C_p\Delta x\sum_m\bar\theta^n_m$ and $E^n=S^n+\rho h_{lv}\delta^n$. Steps 1 and 2 are flux differences, so the interior faces cancel in pairs and $S^{*}=S^n+\Delta t(q_w-q_\Gamma)$. Step 4 moves energy between cells without changing its sum, and assigns zero to cells beyond $\delta^{n+1}$. So $S^{n+1}=S^{*}$. Step 3 gives $\rho h_{lv}(\delta^{n+1}-\delta^n)=\Delta t\,q_\Gamma$. Hence, exactly in real arithmetic,

$$
\boxed{E^{n+1}-E^n=\Delta t\,q_w^n}\qquad\text{per half, every step.}
$$

The reported residual is $R^n=E^n-E^0-\sum_{k<n}\Delta t\,q_w^k$, and its size is round-off. Per control volume:

- An interior cell satisfies $\Delta(\rho C_p\Delta x\bar\theta_m)=\Delta t(F_{m-\frac12}-F_{m+\frac12})$.
- The ICV satisfies $\Delta S_\Gamma+\rho h_{lv}\Delta\delta=\Delta t\,F_{\mathrm{in}}$. The ICV's net intake is the conduction from upstream, split between sensible storage and latent conversion.

The moving-boundary transport term of §2 appears discretely as a zero sensible share for the newly swept vapour beyond $\delta^n$ and for the liquid. The linear profile vanishes at the interface, so redistribution adds no saturation-remap heat. In the coupled path the legacy remap counter therefore stays identically zero.

## 6. One shared interface flux

At each step the single value $q_\Gamma^n$ sets all of the following:

- **Phase-change rate.** The coupled path builds $M_i=(q_\Gamma/h_{lv})\,w_i/(\Delta x\sum w)$, with $w_i=\lvert\phi_{i+1}-\phi_{i-1}\rvert$ the discrete $\lvert\nabla\phi\rvert$ kernel. So $\Delta x\sum M_i=q_\Gamma/h_{lv}$ exactly. The normalisation enforces the shared flux. It is not a fitted factor.
- **Interface displacement.** The conservative face-flux Allen–Cahn update with zero wall and seam phase flux gives $\Delta x\sum\phi^{n+1}=\Delta x\sum\phi^n+\Delta t\,q_\Gamma/(\rho h_{lv})$. The thermal cut moves with $\delta_V$, and the code records the difference from step 3's standalone value. The M3 protocol measures the front at the $\phi=0.5$ crossing, which can differ from $\delta_V$ (§3). That difference is monitored separately.
- **Latent-energy transfer.** $Q_L=h_{lv}\Delta m_v=\rho h_{lv}\Delta\delta_V=\sum\Delta t\,q_\Gamma$, the same quantity as the cumulative interface heat.
- **Thermal sink.** The ICV loses exactly $\Delta t\,q_\Gamma$. No other control volume loses latent heat, and no $S_T$ is added.

## 7. Interface crossing faces and cut-cell size

**Topology events.** The cut-cell index $i_c$ changes when $\delta$ crosses a face. The ICV start $j$ changes when $\delta$ crosses $(j+1+\alpha_{\min})\Delta x$, which is a cell centre for $\alpha_{\min}=0.5$. Flux evaluation needs only $j$, $V$ and the summed energy. A face crossing inside the ICV therefore changes nothing except the bookkeeping, and step 4 hands the new cut cell its share.

**Continuity at a split.** At a split the ICV jumps from $V=(1+\alpha_{\min})\Delta x$ to $V'=\alpha_{\min}\Delta x$. Under the linear-profile share, the new ICV energy is $S_\Gamma V'^2/V^2$, so $\theta'_\Gamma=\theta_\Gamma V'/V$ and

$$
q'_\Gamma=\frac{2k\,\theta_\Gamma V'/V}{V'}=\frac{2k\,\theta_\Gamma}{V}=q_\Gamma .
$$

$q_\Gamma$ is unchanged across the split. For a profile that is linear near the front, $F_{\mathrm{in}}$ is also unchanged. The detached cell's mean is $\bar\theta_\Gamma(V+V')/V$, the value of the same linear profile at its centre.

**Vanishing cut volumes and the local step bound.** Without merging, the cut cell has heat capacity $\rho C_pV$ and conductance $2k/V$. Its explicit stability limit scales as $V^2$ and vanishes with the cut volume. Merging keeps $V\ge\alpha_{\min}\Delta x$. Write the ICV update as

$$
S_\Gamma^{*}=\rho C_pV\,\theta_\Gamma\Big[1-\tfrac{\Delta t\,k}{\rho C_pV}\big(\tfrac1d+\tfrac2V\big)\Big]+\tfrac{\Delta t\,k}{d}\,\bar\theta_{j-1},\qquad d=\tfrac{\Delta x+V}{2}.
$$

This is a non-negative combination of $\theta_\Gamma$ and $\bar\theta_{j-1}$ whenever

$$
\Delta t\le\frac{\rho C_pV}{k\,(1/d+2/V)} ,\qquad \text{worst at } V=\alpha_{\min}\Delta x:\ \ \Delta t\le\frac{\alpha_{\min}}{2/(1+\alpha_{\min})+2/\alpha_{\min}}\,\frac{\Delta x^2}{\alpha_{th}} .
$$

For $\alpha_{\min}=0.5$ the bound is $0.09375\,\Delta x^2/\alpha_{th}$. The M3 thermal number 0.0125 satisfies it with a factor 7.5. The solver refuses a configuration that violates it.

Interior cells need $\alpha_{th}\Delta t/\Delta x^2\le1/2$, and the wall cell needs $\le1/3$ because of its half-distance face. Under these conditions every update is a non-negative combination of non-negative values. The new interface position satisfies $\delta^{n+1}\ge\delta^n$, since $q_\Gamma\ge0$. Redistribution shares are non-negative. Hence $\bar\theta^{n+1}\ge0$: no undershoot below saturation is possible, and none is clipped away.

The upper bound $\bar\theta\le\theta_w$ holds for every flux update. It is not guaranteed for the detached cell at a split (mean $\le2\bar\theta_\Gamma$), so it is checked numerically. This is the only stabilisation, and it is documented. The merge threshold is a fixed geometric choice and is never tuned to the trajectories.

**Accuracy.** A linear profile is an exact discrete steady state for any $V$ (see §8 of the report). For the similarity profile the interface flux error is $q_\Gamma/q_\Gamma^{exact}-1\approx\xi V/(3\sqrt{\alpha_{th}t})$, about 0.2% at $V=0.5$ mm and $t=30$ s. It averages out as $V$ cycles through each cell, which is consistent with the second-order displacement convergence measured in isolation.

## 8. Pre-registered M4 rerun of the M3 protocol

*Fixed before any coupled five-second trajectory was run, after the isolated tests, the M3 replay and a 0.25 to 1.5 s coupled timing pilot.*

**Unchanged.** Everything in [MILESTONE_3_PROTOCOL.md](MILESTONE_3_PROTOCOL.md) is unchanged: physical parameters, the four grids and time steps, $\epsilon=1.5\Delta x$, alignments A and B with the same start times, $\gamma=U_*$ from the M1 probe offsets on the initial exact fields, the five-second horizon, the analytical references and the error definitions. Scoring uses the unchanged `m3.summarize` and `m3.compare_alignments`, so the front is still the interpolated $\phi=0.5$ crossing. The acceptance thresholds and stop rules are not relaxed.

**Changed by necessity.** These changes are documented, not tuned:

1. The thermal update is the cut-cell operator, and the vaporisation rate is $q_\Gamma/h_{lv}$ distributed on the $\lvert\nabla\phi\rvert$ kernel (§6). The Eq. (12) probes are no longer used in the update. $\gamma$ is still derived from them at $t_0$, exactly as in M3.
2. The saturation remap of cells with $\phi<0.5$ is replaced by the conservative redistribution. A cut cell with $\phi<0.5$ may hold positive sensible energy. Remap heat is identically zero.
3. **Initial temperature.** The operator's unknowns are cell averages. The M3 array holds exact values at cell centres, and in the cut cell that is an inconsistent finite-volume state. In the isolated test this gave a 58% first-step rate transient at coarse resolution. So two variants are run and both are reported:
   - **Primary (strict comparability):** the unchanged M3 initial arrays, read as cell averages.
   - **Sensitivity (finite-volume consistent):** the exact similarity cell averages on the same grid with the same $\phi_0$.
   
   Both use their own analytical increments, as in M3.

**Decision rule.**

- **GO** requires every M3 criterion on all four cases in both variants.
- **CONDITIONAL GO** applies if the operator is conservative, bounded and complete without clipping or rescaling in both variants, and one or more bounded accuracy or rate criteria fail. The decision then names each failing criterion and its attributed source.
- **NO-GO** applies on any conservation violation, temperature-bound violation, solver stop, or a failure that cannot be attributed.

**Disclosed pilot observation.** In the timing pilot, $\delta_V$ tracked the analytical front within 0.24 µm, while the $\phi=0.5$ crossing drifted behind $\delta_V$: about −12 µm on the coarse grid and −7.5 µm on the fine grid by 1.5 s. A labelled attribution diagnostic, not scored, will drive the same phase update with the exact analytical rate, the same kernel, the same mobility and the same width. It tests whether this lag belongs to phase transport rather than to the thermal operator.

**Budget.** The pilot measured 1.0 CPU s per simulated second on the coarse grid and 4.6 on the fine grid. Estimated cost: 56 CPU s for the primary four cases, 56 for the sensitivity and about 10 for attribution. The total is about 2 CPU min, below the five-minute approval threshold. Local CPU only.
