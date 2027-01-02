# All-campaign progress review — December 30, 2026

User-facing date/time zone: America/Cordoba (UTC−03). Machine receipts use UTC.
This review covers the previously submitted A, B, L1, D and E campaigns, and the
follow-ups authorized by the request to review their results and launch ready next steps.
Gab's checkout remains clean at `99e5f3b`. The jobs use their original frozen sources;
B remains pinned to `9c3a9d7`, whose B physics was unchanged by the later update.

**Outcome: 18 completed production trajectories reviewed, and seven follow-up jobs
submitted.** The scientific release decisions are in
[SCIENCE_RELEASE.json](../../Followups/2026-12-30/planning/SCIENCE_RELEASE.json).
The [follow-up record](../../Followups/2026-12-30/README.md) gives settings, gates,
resources and receipts; its [status snapshot](../../Followups/2026-12-30/STATUS.md)
distinguishes GPU qualification from production.

At the final snapshot, the new L1 dt=0.5 job had passed its actual GPU/native-restart
gate and started production; the other six follow-ups were queued, with no holds.

## Original campaign status at this review

| Family | Completed production | Running | Queued | Interpretation / next step |
|---|---:|---:|---:|---|
| A | 3 smooth-start Zp seeds | 2 slow ZA40 seeds | 0 | No clear mean start effect above the stated 0.03 trigger; await slow seeds |
| B | 7 holds | 1 hold, x=−0.92 | 0 | Quiet controls stay quiet; turbulent holds need a timestep-budget check |
| L1 | All 5 initial cases | 0 | 0 | Timestep comparison fails 3%; refine before slow ladder |
| D | All 3 D0 cases | 0 | 0 | D0 criteria pass; submit two unshifted twins |
| E | 0 | P1 seed 1 | P1 seed 2, H3 seed 1 | All three released after successful E GPU/native qualification |

All five original GPU qualification jobs passed. There were no held production jobs
in the reviewed queue. Successful completion is separate from scientific acceptance.
The status snapshots are [A](../../A/STATUS.md), [B](../../B/STATUS.md),
[L1](../../L1/STATUS.md), [D](../../D/STATUS.md) and [E](../../E/STATUS.md).

Approximate progress in sampled logs: ZA40 seed 1 was at 7.66 million of 20 million
time units, seed 2 at 1.88 million; B x=−0.92 at 284000 of about 387434; E P1 seed 1
at 18000 of 400000. These are saved observations, not completion forecasts. The E
trajectory had finite new energy diagnostics and was still early in the approach.

## Evidence and independent checks

[review.py](analysis/review.py) reads the returned full-precision histories, independently
recomputes the metrics below, verifies ordered/finite series, completion endpoints,
returned versus prepared manifests/configurations, configuration hashes where present,
and successful returned exit codes. Each result's SHA-256 is saved in
[metrics.json](analysis/metrics.json). Original result/status files are retained unchanged.

The [four-panel figure](analysis/review.png) ([PDF](analysis/review.pdf)) shows D convergence,
the L1 slide histories, B local energy residuals, and A matched seed comparisons.
The review does not claim independent reimplementation of the plasma equations.

The old collectors could omit completed jobs: `condor_history -since` stops scanning
at the first matching cutoff, rather than filtering every job by completion date.
This caused completed A/L1 children to look unsubmitted. The collectors now use bounded
history searches and reconcile final scheduler events with returned exit codes when
an older job falls outside the bounded scan. The evidence source is recorded in each
`scheduler.json`. The previous collectors are preserved under [before](../../../../data/EXTERNAL_ARTIFACTS.md).
This reporting fix did not restart, remove or duplicate any simulation.

## D: convergence passes; twins released

| D0 case | f | Change relative to local baseline | Final wave residual / absorbed work | Late Q range / final Q |
|---|---:|---:|---:|---:|
| dt=2, theta_tol=1e-4 | 0.08377817 | — | 0.03093% | 0.3655% |
| dt=1, theta_tol=1e-4 | 0.08412467 | 0.4136% | 0.03941% | 0.3793% |
| dt=2, theta_tol=1e-5 | 0.08389460 | 0.1390% | 0.02679% | 0.6291% |

Both changes are comfortably below the prescribed **3%**. Final wave budgets pass
the **0.1%** target and the late-work ranges pass the **1%** completion alternative.
The largest final heat-closure error relative to total loss is 1.43e-7, below 1e-6.
Transient heat residuals are larger (up to about 1.27e-4 of final loss); the final-time
test must not be described as an all-times bound. The local baseline differs from the
historical f=0.08346485 by about 0.38%, separately from the two refinement comparisons.

The original **dt=2/theta_tol=1e-4** settings can therefore be used for the next proposed
experiments. Submitted:

- **D1 unshifted twin, 12923288.0:** C=0.0027, N=3584, L=7168.
- **D3 unshifted twin, 12923289.0:** C=0.012, N=1536, L=3072.

Both preserve the committed sweep, seed, cooling and absence of thermal shift. Their
full-grid preflights test reference/restart equivalence and elevated-temperature operator
allocation before production. This is a resource/implementation check, not validation
of the provisional box sizes or hotter physics. Passing the cooler shifted D0 case
does not prove convergence of the twins; review their budgets, spectra and thermal
histories before accepting them.

**D2, D2 seed 1 and shifted D3 remain pending.** Their shift coefficients require measured,
accepted twin heating, with the original notebook 09 window and cooling-based definition
of D. No coefficient was guessed from a target, peak temperature or rounded scaling.

## L1: timestep sensitivity is material

| A_eff=3.3 pilot | c_core | c_wing | c_total | Final Q_in |
|---|---:|---:|---:|---:|
| dt=2, seed 0 | 1.805290 | 0.456929 | 2.262219 | 1.756359 |
| dt=1, seed 0 | 1.805272 | 0.270672 | 2.075945 | 1.629610 |
| dt=2, seed 1 | 1.836516 | 0.397318 | 2.233835 | 1.708404 |

All three ignite before the first switch and end stage 2 by reaching its target.
Their energy and late-work tests pass. But halving the timestep changes **c_total by
8.23% and Q_in by 7.22%**, using dt=2 seed 0 as the denominator. The core slide hardly
changes; the wing changes by **40.76%**. Core agreement is partly imposed by the
stage-end rule, so it cannot establish convergence of the total slide.

The dt=1 total lies inside the handoff's expected 1.9–2.1 interval, while both dt=2
totals lie above it. Agreement with an expectation is not a convergence test. With one
fine-step realization, systematic timestep dependence and chaotic trajectory variation
are not separated. Submitted **dt=0.5 seed 0 (12923290.0)** and **dt=1 seed 1 (12923291.0)**
to address those two issues. **The A_eff=10/30 ladder remains pending**, followed by
optional 100 only if its stated trigger is met. The heated larger-box case is also pending.
This is more cautious than immediately selecting dt=1 from the handoff's fallback;
the measured failure is substantial enough to justify one further refinement first.

The fixed Ti/Te controls have final wave residuals **0.3335% and 0.2966%**, both above
the 0.1% target. Using the same late-half window, their linewidths are 0.00149882 and
0.00120875: Ti/Te=0.5 is about **24% wider**. However, successive half-windows also move
substantially, especially for Ti/Te=0.5. This is evidence to investigate, not an accepted
profile correction. Submitted matched **dt=1 refinements (12923292.0/12923293.0)**.
A detuning scan is deferred until numerical accuracy and stationarity are assessed.

## B: ignition pattern is useful; area calibration needs more accuracy

| Completed hold | Final local budget error / local work | Late mean P_in | Difference of two late-half means / overall late mean |
|---|---:|---:|---:|
| x=−1.12 | 0.0000194% | −4.70e-8 | Not a turbulence stationarity diagnostic |
| x=−1.07 | 0.0000148% | +2.60e-9 | Not a turbulence stationarity diagnostic |
| x=−0.82 | 0.1507% | 5.76e-6 | 10.5% |
| x=−0.60 | 0.1666% | 7.29e-6 | 0.32% |
| x=−0.40 | 0.1761% | 7.37e-6 | 12.3% |
| hot x=+0.50 | 0.1715% | 1.126e-5 | 4.33% |
| hot x=+1.00 | 0.1997% | 6.85e-6 | 0.61% |

The two outer controls stay quiet (final Ws approximately 1e-13, negligible dissipation).
Their small signed mean powers represent reversible/coherent work over finite windows;
they must not be clipped into positive heating or given turbulence error bars. The inner
completed holds ignite and sustain dissipation. The x=−0.92 run is still evolving.

For the preliminary B1 averaging windows, the analysis uses the later of half the hold
and **Ws first exceeding 1e-4 plus 60000**. That is an explicit diagnostic ignition proxy,
not a replacement for fitting growth in the supplied lowest-mode histories. The reported
two-half differences are sensitivity indicators, not independent-sample statistical errors.
The 10–12% variations at −0.82/−0.40 require further window/correlation review before
adopting stationary means or deciding an extension. A longer run alone would not fix
their separate energy-budget failure.

All five completed turbulent holds exceed the prescribed **0.1%** local budget target.
The local ledger subtracts the initial hot-state work/loss offsets correctly. The residual
grows through the active evolution; it is not merely an inherited checkpoint offset.
Submitted **B2 x=+1.00 at dt=1, job 12923294.0**, from the identical verified Z3long
state and for the same duration. It has the largest failed residual and relatively stable
late means, making it a useful first accuracy check. Physical diagnostic and checkpoint
chunk intervals are retained by doubling the corresponding step counts.

The current holds support a provisional ignition/response picture, but do not yet support
an accuracy-qualified 3D line-area result. Optional B3/B4 are not automatically released.

## A: individual differences exceed the trigger; mean does not

All three smooth-start runs pass their final energy and completion checks.

| Seed | Historical abrupt-start f | New smooth-start f | Difference |
|---|---:|---:|---:|
| 0 | 0.715716 | 0.670220 | −0.045497 |
| 1 | 0.686682 | 0.718717 | +0.032035 |
| 2 | 0.632138 | 0.709845 | +0.077707 |

The mean paired difference is **+0.021415**, with sample standard deviation **0.062284**
across three pairs. All individual absolute differences exceed 0.03, but their signs
disagree and the mean does not exceed 0.03. These comparisons also retain the limitation
of historical controls versus our current GPU/runtime. Three pairs do not establish
either a systematic envelope effect or its absence.

We have **not launched the expensive smooth-start ZA40 follow-up** from an ambiguous
single-realization trigger. The two already-running slow seeds will improve the direct
slow-sweep comparison. A stronger envelope claim would benefit from matched local
controls or more pairs, rather than selecting whichever historical pair is largest.

## E and remaining labels

E qualification 12922953.0 passed its real CUDA checks and production-size checkpoint
transfer/relaunch, so E1/E2/E3 are submitted as **12923158.0/12923159.0/12923160.0**.
There is no completed E production absorption measurement yet. E0 was already complete
upstream; E4 remains optional. No additional kinetic job is justified by a new result yet.

C, L2 and the optional B3/B4/E4 studies were not submitted in the original sequence and
are not newly released by this review. Their scientific scope remains as previously
recorded. No completed result here establishes an observational constraint on epsilon(m).

## Confidence and next review

Confidence is high in the reported arithmetic, returned provenance, successful numerical
completion and identification of the failed/pass criteria. D0 supports the proposed next
experiments with the stated limits. Confidence in L1's asymptotic slide, B's accurate
line area, A's envelope systematic and the kinetic seed distribution remains provisional.

Next review should first check the seven follow-ups' GPU gates, then compare the new
L1/B refinements and examine the D twins before deriving shifted configurations. The
follow-up jobs do not automatically launch further scientific stages. Existing jobs and
all prior attempts remain intact; there is no automatic failure retry.
