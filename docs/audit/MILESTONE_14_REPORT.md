# M14 repeated physical reversals and face-turn sensitivity

**GO for M15 matched-density planar verification, subject to approval.**

## Provenance

M14 started from `e23b4eb` on `research/heat-flux-closure`. The workspace contained only the pre-existing untracked `.DS_Store`. The baseline suite reproduced 108 passes and three strict expected failures. The protocol and derivation were committed at `b13649e` before numerical tests. Stage A evidence uses `34b68c3`. The production operators and M1–M13 evidence were preserved. [Derivation](MILESTONE_14_DERIVATION.md) · [Protocol](MILESTONE_14_PROTOCOL.md) · [Evidence](../../scripts/heatflux_audit/results/milestone_14.json)

## Independent reference

The moving-coordinate polynomial series satisfies the homogeneous heat equation in both phases with zero shifted temperature and a prescribed gradient at the interface. The gradient difference supplies the Stefan jump. The constructed temperature fields determine both time-dependent wall traces and the initial inventories. No volume forcing is used. At the independently differentiated flux roots, 0.25 and 0.75 s, both interface fluxes are 3 W/m². The jump changes from positive to negative and then back to positive, with slopes −6 and +6 W/(m² s). The first turn is 0.0625 m ahead of the start and the second is at the start. These are time-domain sign changes. When an exact turn lies on a cell face, the front can touch the face spatially without traversing it.

Reference checks at the extreme initial positions gave a maximum PDE residual of $9.11\times10^{-10}$ K/s, jump residual of $4.44\times10^{-16}$ W/m², and independently integrated global balance of $4.44\times10^{-15}$ J/m² across the turns and the endpoint. Degree 32 and 44 agreed to the recorded precision. The minimum individual interface flux was 1.875 W/m². Both saturation and phase signs passed, and cell-inventory quadrature agreed within $6.67\times10^{-16}$ J/m².

## Stage A, prescribed motion

All six cases passed. The reference turn distances from the nearest face were exactly 0, 1/64 and 1/2 of a cell for both turns. The table gives the signed numerical flux-turn delays at each alignment.

| dx (m) | Reference face distance (cells) | First delay (µs) | Second delay (µs) | Strict traversals, forward / backward |
|---:|---:|---:|---:|---:|
| 1/32 | 0 | +106.00 | +55.78 | 2 / 1 |
| 1/32 | 1/64 | +105.99 | +55.55 | 4 / 2 |
| 1/32 | 1/2 | +84.54 | +48.58 | 4 / 2 |
| 1/64 | 0 | +26.57 | +14.03 | 6 / 3 |
| 1/64 | 1/64 | +26.57 | +14.00 | 8 / 4 |
| 1/64 | 1/2 | +22.57 | +12.49 | 8 / 4 |

Peak individual relative flux errors fell from 1.175% liquid and 1.184% solid to 0.592% and 0.618%. The peak net error fell from 0.06390 to 0.03231 W/m². The finest-grid peak absolute net errors within the turn windows were $1.67\times10^{-4}$ and $9.32\times10^{-5}$ W/m², respectively. Across both grids, cumulative heat errors remained at or below $4.17\times10^{-4}$, $2.52\times10^{-4}$ and $6.55\times10^{-4}$ J/m² for liquid, solid and net. Maximum terminal normalized profile and sensible errors were 0.163%.

At the first exact face touch, the raw cell floor switched twice while the strict traversal count and both merged-group switch counts were zero in the turn window. The second exact face touch stayed on the same side of its raw floor index. At midcell, the left and right merged groups each switched twice near one of the two turns, with no strict traversal in those windows. The largest topology-linked error jump over the whole Stage A campaign was 0.01588 W/m². Near the turns it was $8.29\times10^{-5}$ W/m². All six cases preserved latent inventory on the prescribed trajectory and the shifted temperature bounds. The largest explicit prescribed-motion impulse was $4.37\times10^{-4}$ J/m² and the maximum residual accounting for it was $5.03\times10^{-14}$ J/m². No hysteresis or thermal correction was applied.

## Stage B, coupled repeated reversal

The stage gate passed at 112 tests and three strict expected failures. The opt-in driver initialized the exact thermal and logistic cell inventories and used the numerical thermal jump in the existing normalized logistic injection. The phase integral set the new thermal geometry. Analytical wall traces were external boundary data. The reference rate fed only a separate phase-control row. The half-height and local logit estimators had no feedback into the update.

Every case had two genuine computed flux reversals in order +, −, +. The phase-mass increments independently confirmed that order. No spurious turn or zero-speed contact was recorded. The table pairs each reference alignment with the actual numerical distance and signed time error at each flux turn.

| dx (m) | Reference face distance (cells) | Computed turn 1 / 2 face distance (cells) | Turn 1 / 2 signed error (µs) | Strict traversals, forward / backward |
|---:|---:|---:|---:|---:|
| 1/32 | 0 | 0.001920 / 0.0006868 | −27.28 / +54.53 | 3 / 2 |
| 1/32 | 1/64 | 0.017545 / 0.016311 | −27.32 / +54.35 | 4 / 2 |
| 1/32 | 1/2 | 0.498065 / 0.499332 | −41.87 / +52.16 | 4 / 2 |
| 1/64 | 0 | 0.0009583 / 0.0003411 | −6.790 / +13.612 | 7 / 4 |
| 1/64 | 1/64 | 0.016583 / 0.015966 | −6.793 / +13.586 | 8 / 4 |
| 1/64 | 1/2 | 0.499038 / 0.499664 | −9.246 / +13.372 | 8 / 4 |

The coupled front slightly overshot the first exact reference face and crossed it again while retreating. These were two spatial traversals around one physical turn. In that window neither merged group switched and the topology-linked flux error jump was at most $1.92\times10^{-7}$ W/m². The fine-grid near-face case also had two traversals in its first turn window, consistent with the closeness of that face on the approach and retreat. At midcell, both merged groups switched twice near the first turn without an extra velocity reversal. The largest topology-linked error jump near either coupled turn was 0.001305 W/m² at midcell. The whole-campaign maximum was 0.01589 W/m². Thus the face-aligned reference cases did not produce the worst topology-linked flux error or an apparent latent jump. The prescribed f=0 tests supply the exact-contact evidence. The free numerical turns approached those faces to within 0.002 cells.

| dx (m) | Max absolute half-height / logit / mass errors (mm) | Terminal half-height / logit / mass spreads (mm) | Turn 1 / 2 time-error spreads (µs) |
|---:|---:|---:|---:|
| 1/32 | 0.3066 / 0.2466 / 0.06170 | 0.05013 / 0.02831 / 0.01249 | 14.58 / 2.371 |
| 1/64 | 0.2059 / 0.1649 / 0.01541 | 0.02390 / 0.01051 / 0.001824 | 2.456 / 0.2399 |

Peak liquid and solid relative flux errors decreased from 1.175% and 1.180% to 0.592% and 0.617%. Peak net error fell from 0.06390 to 0.03231 W/m². On the finer grid its maxima near the two turns were $3.80\times10^{-4}$ and $8.70\times10^{-5}$ W/m². Over both grids, the cumulative absolute heat discrepancy envelopes were $2.24\times10^{-4}$, $2.36\times10^{-4}$ and $2.47\times10^{-4}$ J/m² for liquid, solid and net. The maximum terminal sensible and temperature profile errors were 0.164%. The peak latent error was $2.47\times10^{-4}$ J/m² against an exact 0.25 J/m² excursion. Phase signs and temperature bounds passed without clipping. The largest physical energy residual was $3.73\times10^{-14}$ J/m², computed directly from both wall heats and sensible plus latent change. The largest phase and local residuals were $4.07\times10^{-14}$ and $2.65\times10^{-17}$ J/m². All coupled cases passed. Refinement reduced the measured reversal errors, alignment spreads and flux error envelopes. Two tested spacings do not establish an asymptotic convergence order.

## Budget and regressions

The Stage A pilot projected 21.81 CPU seconds and the recorded Stage A campaign used 16.23. An initial Stage A pass took 15.34 CPU seconds. It was rerun to add evaluation of the flux at the terminal topology event when the front finishes on a face. The change affects diagnostic sampling and does not advance the state. Both attempts are in the ledger. Before Stage B, the projected cost was 73.03 CPU seconds and the final suite reserve was 89.00. The Stage B pilot projected 45.07 and the campaign used 26.93 CPU seconds including that pilot. Stage B ran from `7c3db24`.

The baseline, gate and final suites took 71.20, 74.49, and 81.79 CPU seconds. The final suite passed **113 tests with three strict expected failures**, preserving the expected-failure identities. Existing M10 isolated and M13 single-reversal regression tests passed, as did the prescribed-growth golden checks. Selected M4 and M6 replays matched all seven archived terminal fields exactly. Representative M11 advancing and M12 advancing and solidification replays reproduced their archived front, latent and energy metrics exactly. No historical results were rewritten. Total CPU use was **296.39 of 420 seconds**.

## Recommendation for M15

**GO**, subject to approval, for an independently solved matched-density planar benchmark with boundary-driven reversals and a longer run. M14 verifies two turns in one smooth constructed family with exact time-dependent wall traces, fixed material properties, two grid spacings and three nominal face distances. The exact face contact was verified with prescribed geometry. The closest coupled turn was 0.000341 cell widths from its nearest face. A separate wall-driven reference would test whether the observed robustness carries over to a reversal schedule obtained from an independently solved free-boundary problem.
