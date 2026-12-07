# Independent review of M14

Reviewed at `2bcbebd` on `research/heat-flux-closure`, before any M15 numerical comparison. This review does not modify the [M14 report](MILESTONE_14_REPORT.md), its [protocol](MILESTONE_14_PROTOCOL.md) or its [evidence](../../scripts/heatflux_audit/results/milestone_14.json). The recorded M14 **GO** and its acceptance criteria stand as preregistered. The findings below set the scope of M15. They do not reclassify M14.

Each finding is labelled:

- **Mathematical:** follows from the equations.
- **Empirical:** supported by finite numerical sampling only.
- **Unverified:** assumed, not demonstrated.

The only new computation in this review is a coefficient-norm tail evaluation of the M14 series (0.35 CPU s, charged to M15). No M14 campaign was rerun.

## 1. Inverse construction of the reference

M14 first chose $s(t)$, which fixes $v=s'$. It then set $Q_{1,2}=3\pm Hv/2$ so that the Stefan condition holds identically. It solved the two heat equations outward from the interface as a Cauchy problem with $U=0$ and a prescribed gradient there. Finally, it read the wall temperatures off the resulting fields.

- **Mathematical.** Wherever the series converges, the fields solve the unforced heat equation in each phase. They satisfy saturation and the dimensional Stefan jump. The resulting Dirichlet traces and initial data define a well-posed forward problem whose solution is this field, provided the forward two-phase Stefan problem with those data has a unique classical solution. That is standard for smooth data while the front stays interior and $s'$ is bounded, but M14 did not cite or check it. So the reference is a genuine physical solution. It is not a manufactured solution with source terms.
- **Limitation.** The wall data were back-computed from the chosen turns. Reversal times, turn positions and net-flux history were therefore design inputs, not predictions. The test shows that the production coupling reproduces a known free-boundary solution when given its exact boundary data. It cannot show that the reversal schedule follows from physically specified forcing, because the forcing was engineered to produce the schedule. Back-computed traces may also have structure, such as large time derivatives near the turns, that physically specified walls would not have. M14 did not characterise this.
- **Unverified.** M14 did not show that its forward problem has a unique solution. Uniqueness is what lets the coupled production run be compared against this particular reference trajectory.

## 2. Series convergence over the full interval

The M14 derivation says the series "converges on the central time interval" and relies on contraction "for sufficiently large $n$", without constants.

- **Mathematical.** The argument can be completed for the whole interval. In the monomial coefficient one-norm, $\|p\|_1$ bounds $|p(t)|$ on the complex disc $|t|\le1$, which contains $[0,1]$. Also, $\|p'\|_1\le\deg(p)\,\|p\|_1$. The recurrence gives $\deg p_{j,n}=2n$ (confirmed for $n\le44$). Both recurrence multipliers decay like $1/n$, so $a_n=\|p_{j,n}\|_1R^n$ is eventually super-geometrically decreasing for every finite radius $R$. The series is therefore entire in $y$ for $|t|\le1$, which covers all of $[0,1]$. The derivation's "central interval" wording understates what the argument supports, but the derivation does not prove this.
- **Computed bound** (floating point, not interval arithmetic). The radius $R=0.6$ covers both wall distances for both M14 starting positions. For the $s_0=0.515625$ start:

  | Phase | Largest $a_n$ | Tail beyond degree 32 | Tail beyond degree 44 |
  |---|---|---|---|
  | Liquid | 433 at $n=7$ | $7.0\times10^{-7}$ K | $3.3\times10^{-14}$ K |
  | Solid | 34 at $n=5$ | $8.3\times10^{-11}$ K | $2.5\times10^{-19}$ K |

  Gradient tails carry an extra factor of about $n/R$ and are of the same order.
- **Interpretation.** The large transient growth before contraction ($a_7\approx433$) means the series loses some floating-point precision through cancellation. The practical consequence is small, as section 3 explains.

## 3. Degree-32 versus degree-44 evidence

M14 required agreement between degrees 32 and 44 within $10^{-11}$, using 201 times and 21 points per phase.

- **Empirical.** The agreement holds only at the sampled points. The rigorous-in-exact-arithmetic tail for degree 32 in the liquid ($7\times10^{-7}$ K) is four orders larger than the observed $10^{-11}$. The coefficient-norm bound is loose on the real interval, and the samples show the true error is much smaller.
- **Combined.** The degree-44 tail is at most $3.3\times10^{-14}$ K everywhere in the domain. So the measured 32-versus-44 difference equals the degree-32 truncation error to within $3.3\times10^{-14}$ at the sampled points. Between samples, the computed $7\times10^{-7}$ K bound applies. That is still at least $10^5$ times below any M14 production tolerance, so the M14 acceptance decisions do not depend on this gap.
- **Unverified.** Rounding error in evaluating the degree-32 series near the walls, where $|y|$ is largest, was not bounded separately. The observed agreement suggests it is below $10^{-11}$.

## 4. Exact-face prescribed motion versus near-face coupled motion

- **Empirical.** Stage A placed the exact turns at, within 1/64 of, and midway between cell faces. Because the motion was prescribed, an exact face touch was tested deterministically there. In Stage B the free numerical turns landed $3.4\times10^{-4}$ to $1.9\times10^{-3}$ cells from the targeted faces. They never landed on them.
- **Limitation.** The coupled method was never tested with a turn exactly on a face. No physically meaningful forward problem places a turn there exactly in floating point, and M14 correctly did not force one. The coupled evidence is therefore near-face evidence. Its smallest face distance was 0.00034 cells, which brackets the degenerate case closely but not exactly.

## 5. Two resolutions

- **Empirical.** There were two spacings, $\Delta x=1/32$ and $1/64$. Both turn-time errors fell by about 4× under refinement. That is consistent with second-order behaviour but cannot establish an order: two points determine a slope only if the asymptotic range is assumed. M14 made no order claim, which is correct.
- **Unverified.** Whether the observed reductions are asymptotic. Whether the alignment spread keeps decreasing. Whether the 4× ratio holds at finer grids.

## 6. Single physical configuration

- **Empirical.** M14 used one material set, $C=(2,3)$, $k=(1,2)$, $H=4$, and one reversal family with fixed turn times 0.25 and 0.75 s. The two starting positions changed alignment and also, slightly, the physical problem.
- **Unverified.** Robustness to other diffusivity ratios, Stefan numbers, turn spacings, non-symmetric reversal shapes, or a wall-driven rather than interface-designed forcing.

## Consequences for M15

1. The reversal schedule must emerge from physically specified forcing. M15 uses fixed wall schedules and a separately implemented forward free-boundary solver, which addresses section 1.
2. Reference accuracy must be quantified across refinement in both space and time. It must not rest on a single truncation comparison. This addresses sections 2 and 3.
3. Alignment should vary without changing the physical problem. M15 does this by varying the cell count at fixed physics, and does not force turns onto faces. This addresses section 4 and the problem changes noted in section 6.
4. At least three resolution levels should be used where the budget allows. This addresses section 5.

M15 keeps the M14 material set. This allows direct comparison but leaves the single-configuration limitation of section 6 open.
