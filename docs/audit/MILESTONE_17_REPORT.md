# M17 matched-density planar verification closure

**GO: the matched-density planar verification campaign is formally closed** within the documented envelope and limitations. No new numerical campaign, reference-solver run or production-solver run was made.

## 1. Repository baseline

| Check | Result |
|---|---|
| Branch and HEAD | `research/heat-flux-closure` at `af333b1`, clean working tree apart from ignored caches |
| M1–M16 deliverables | All reports, protocols, derivations and result files present (`checks.deliverables_present`) |
| Historical integrity | 60 historical documents and result files byte-unchanged since their milestone closed. M1–M13 at `e23b4eb`, M14 at `2bcbebd`, M15 at `3d1ce61`, M16 at `af333b1`. SHA-256 values recorded |
| Production code | `src/` unchanged since the M10 operator commit `521a622` |
| Production defaults | `run_2d(heat_flux_closure="legacy")`, `MirroredStefanOptions.thermal_operator="legacy"`, `cut_source_kernel="logistic"` (the M7 amendment). The verified paths are opt-in |
| Archived regression | 126 passed, 3 strict expected failures (M16). The xfail identities are unchanged across M11, M13, M14, M15 and M16. The suite was not rerun |

Evidence: [milestone_17.json](../../scripts/heatflux_audit/results/milestone_17.json), produced by [m17_consistency.py](../../scripts/heatflux_audit/m17_consistency.py). The script only parses archived files and git metadata.

## 2. Inconsistencies found

| # | Finding | Severity | Disposition |
|---:|---|---|---|
| 1 | The M16 report (§2) says the B0L profile error at any turn or terminal is at most 0.11 %. The evidence maximum is 0.1199 % (coupled, N = 32); the prescribed maximum is 0.1120 %. | Documentation only; tolerance 3 %; no decision affected | Historical report left unchanged. Correct values used in the summary §9, and the check is recorded |
| 2 | The README quoted 5.7 %, 24 % and −0.97 K for the general path. Phase 0 had already shown these were unreproducible; the reconstruction gives −25.5 %, +23.7 % and −39 K. | Public documentation | README corrected, with provenance |
| 3 | The README test expectation read "45 passed"; the archived result is 126 passed and 3 strict xfail. | Public documentation | README corrected |
| 4 | The two-sided coupled method of M11–M16 runs through an audit-harness driver in `scripts/heatflux_audit/`, not a `src/` solver option. Earlier summaries did not state this. | Scope clarity | Stated in the summary, qualification, limitations register (item 16) and README |

No substantive scientific inconsistency was found. No finding requires new numerical experiments.

## 3. Deliverables

| Document | Content |
|---|---|
| [Verification summary](PLANAR_STEFAN_VERIFICATION_SUMMARY.md) | Progression from Phase 0 with failed and amended criteria; evidence matrix in seven categories, including phase-only kept separate; overlap flags; verified envelope with the actual configurations; consolidated accuracy table; flux-error mechanism; reference qualification; regression record |
| [Limitations register](PLANAR_VERIFICATION_LIMITATIONS.md) | 18 classified limitations plus a provenance note on failed and unexecuted criteria |
| [Qualification](PLANAR_VERIFICATION_QUALIFICATION.md) | **Strong to Discuss — conservative matched-density planar Stefan verification within the demonstrated benchmark envelope.** Separates numerical verification from physical validation and states that full 3D boiling is unverified |
| [Second-order reconstruction proposal](SECOND_ORDER_FLUX_RECONSTRUCTION_PROPOSAL.md) | Design only: quadratic one-sided fit, weights, truncation, stability and sign consequences, conservation, and the verification plan |
| [M18 curved-interface proposal](MILESTONE_18_CURVED_INTERFACE_PROPOSAL.md) | Radial benchmark against general Cartesian curved interfaces; metric-consistent reconstruction requirement; references; smallest first step |
| `README.md` | Scope-specific status replacing the blanket "pending" statement, with warnings retained and documents linked |

## 4. Envelope as verified

The brief's values were checked against `milestone_16.json` (`checks.envelope`):

| Brief value | Evidence |
|---|---|
| Stefan numbers 0.40–1.88 | Correct for the **liquid-side** $\mathrm{St}_1$ (0.398 to 1.875). The solid side is 0.179 to 0.609 |
| Conductivity ratio up to 4 | Correct ($k_2/k_1\in\{2,3,4\}$, with 3 from M12) |
| Diffusivity ratio up to 2.67 | Correct ($\alpha_2/\alpha_1\in\{1.33,2.0,2.67\}$) |
| 3.1 s horizon, three forcing cycles, six reversals | Correct, for B0L only |

Two qualifications that the brief's ranges do not carry:

- No case has a ratio below 1.
- The ranges are spanned by seven discrete property sets, not a tested continuum.

## 5. Acceptance criteria

| Criterion | Status |
|---|---|
| Consolidated numerical claims traceable to archived evidence | Met: claims cite report sections and JSON keys, and the key values are extracted in `milestone_17.json:claims` |
| Historical failed criteria remain visible | Met: summary §2 and the limitations provenance note |
| No unsupported validation or convergence claims | Met: verification is distinguished from validation, and orders are labelled benchmark-specific |
| Verified envelope accurately stated | Met, with the liquid and solid Stefan split and the ratio-below-1 gap stated |
| Limitations explicitly documented | Met (18 entries) |
| Production code and defaults unchanged | Met (`checks.src_unchanged…`, `checks.production_defaults`) |
| Historical evidence untouched | Met (`checks.historical_evidence_unchanged`) |
| Computational budget respected | Met: about 10 of 60 CPU s, ledger in the JSON |
| M18 proposal mathematically scoped and independently verifiable | Met: equations, discrete requirements, references with prerequisites, and a first step with its own gates |

## 6. Computational cost

All M17 computation was parsing and git queries. The ledger is in `milestone_17.json:cpu`. Untimed calls are charged at a conservative estimate. The total is well below the 60 CPU s ceiling.

## 7. Recommendation

**GO**: the matched-density planar verification campaign is closed.

The recommended next milestone, **M18a, subject to approval**, is a cylindrical two-sided cut-cell thermal operator on an annulus:

- isolated, with prescribed motion only
- a derived, curvature-consistent reconstruction that is exact for steady $\ln r$ profiles
- exact-volume remap and latent accounting
- a static identity, a geometric-conservation test and one analytical or inverse radial reference
- three resolutions, three alignments, and at least two front curvatures

Phase-field coupling, the forward radial reference, the spherical case and general Cartesian curved cut cells come later.

The second-order planar reconstruction is an independent optional milestone and should not be combined with M18a.

Stopped; awaiting approval.
