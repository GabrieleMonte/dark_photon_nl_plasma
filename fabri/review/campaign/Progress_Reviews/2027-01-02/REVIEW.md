# January 2 audit: advance the L1 experiment; stop D production for diagnosis

**January 2, 2027, America/Cordoba.** Scheduler receipts and saved observations use UTC.

All five jobs from the [January 1 batch](../../Followups/2027-01-01_progression/README.md) completed normally. There are now **45 completed science trajectories**, excluding the archived failed original D1 attempt. No failure restart is needed. The decision is to submit **only the two planned L1 A_eff=30 runs**, at dt=0.25 and seeds 0/1. D's shifted cases and further full timestep refinements are not released.

The [new batch record](../../Followups/2027-01-02_l1_A30/README.md) contains configurations, qualification evidence and submission receipts. This is another exploratory measurement in the prescribed staged design, not acceptance of a calibrated cosmological bound.

## Submitted jobs

| Run | Job ID |
|---|---|
| L1_2_A30_dt0.25_seed0 | **12956104.0** |
| L1_2_A30_dt0.25_seed1 | **12956106.0** |

All 39 bounded qualification checks and both prepared-deck checks passed. Actual-grid GPU/native-transfer gates still precede production. No D or other-family jobs were submitted.

## Audit scope and evidence

The [all-campaign audit](analysis/review.py) independently checks all 45 returned compact histories against submitted manifests/configurations and zero exit codes, verifies ordered finite principal diagnostics, recomputes the reported quantities and records file hashes in [metrics.json](analysis/metrics.json). The [latest-round checks](analysis/audit_latest.py) also verify all five GPU/reference gates, grid/dt/seed metadata, recomputed status fields, D endpoints and L1 stage completion. [All passed](analysis/latest_audit.json). The collector confirms normal scheduler termination for all five jobs.

The [comparison analysis](analysis/compare.py) retains every realization, separates L1 core and wing contributions, and examines the existing archived D snapshots. [Comparisons and snapshot provenance](analysis/comparisons.json) record the arithmetic, snapshot-member hashes and limitations. These checks establish successful numerical execution and reproducible arithmetic; they do not establish continuum convergence, spatial adequacy or observational validity.

## L1: a clear change in this experiment, mainly in the exit contribution

| A_eff | Seeds | Mean c_core | Mean c_wing | Mean c_total | Sample SD of c_total |
|---:|---|---:|---:|---:|---:|
| 3.3 | 0–3 | 1.819007 | 0.352620 | 2.171628 | 0.105781 |
| 10 | 0–1 | 1.801116 | 0.075216 | **1.876332** | 0.002912 |

The two new c totals are **1.878391 and 1.874272**. Their mean is **13.60% lower** than the four-seed A3.3 mean. Using only the same baseline seeds 0/1 gives a **12.45%** decrease; the individual changes are -15.40% and -9.28%. Both comparisons are reported so the unequal ensemble sizes are explicit. Two close results do not determine a reliable population variance.

Both jobs enter stage 2 with turbulence and reach its prescribed endpoint. Final wave-budget residuals are **0.00001225% and 0.00001268%** of absorbed work. Final-tenth work ranges are **0.151% and 0.139%**. The runs finish at t=541180 and 560180 and take about 3.02 and 3.09 science hours, respectively, on A100 80-GB MIG 3g.40gb devices, with five production resumes each. Their short GPU/reference and real native-transfer checks passed. The largest late instantaneous power remains 25–30% of its peak, so small accumulated late work should not be described as uniformly negligible instantaneous power.

### The essential interpretation caveat

For a run that reaches stage 2's detuning endpoint, the specified interval from -0.3 to +1.5 forces **c_core approximately 1.8**, with chunk overshoot. Core agreement is therefore partly imposed by the design. The new result mainly measures a reduction in the extra heating accumulated during the fast exit: mean c_wing falls from 0.353 to 0.075. This is useful evidence about the prescribed experiment, but not proof that a fully self-detuned physical crossing saturates at c=1.88.

The approach deposit is excluded from c, while Q_in includes it. The heat capacity changes with A_eff by construction, so comparing the larger Q_in values (8.204 and 8.166 here) directly with A3.3 is not a measurement of an increased physical conversion fraction. The three-stage protocol, finite exit rate, switch point and small imposed temperature rise remain modeling choices. An eventual plateau near 1.8 may partly reflect the endpoint rule. A slower-exit or uninterrupted-self-sweep sensitivity test will be needed before interpreting such a plateau as a physical asymptote; the existing design should not silently be changed while building this comparison.

Within the provisional mapping epsilon proportional to c^(-1/0.70), replacing 2.1716 by 1.8763 would increase the inferred limit by **23.2%**, holding every other assumption fixed. This is an algebraic sensitivity illustration, not an updated bound. The original c=1.9 assumption is close to this new measurement, but neither its accuracy nor its conservativeness across the physical parameter range is established.

The earlier four-seed timestep comparison still does **not** certify 3% equivalence. A10 has not acquired its own timestep-pair ensemble. Hardware is matched at the A100-family level; A10 seed 1 used an 80-GB MIG partition whereas its A3.3 baseline used a full 40-GB A100. No cross-device trajectory identity is claimed.

### Why the next two runs are useful

The original handoff calls for A_eff=10 and 30. The observed change is large enough to make the second point informative: it can show whether the wing contribution continues to shrink, whether a different stage-2 end condition appears, and how much of the apparent plateau is imposed by the protocol. Run **A_eff=30, dt=0.25, seeds 0 and 1**, retaining all other physical and stage settings and the A100 family. The reference equations give kappa divided by 9 and heat capacity multiplied by 9 relative to A10; rel_shift is unchanged.

Compare both seeds, core/wing separately, stage end reasons, preparation, energy and endpoint behavior. Do not advance automatically to A100, the heated A30 case, or final bounds. The handoff's optional >10% A10-to-A30 trigger is a planning heuristic, not a statistical confidence test. Even less than 10% change would not establish physical or numerical convergence.

## D3: passing ledgers do not rescue a nonconverged prediction

All four members of the dt/seed comparison used full H100-family GPUs. The newest three report H100 80GB HBM3, CuPy 13.6.0, driver/runtime API versions 12080/12090. This removes the earlier H200-to-H100 family change from this comparison, though it does not guarantee identical boards or roundoff histories.

| dt | Seed | f | Peak theta | Final wave-budget error |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.750245 | 72.8785 | 0.098145% |
| 0.5 | 1 | 0.672271 | 68.1131 | 0.081755% |
| 0.25 | 0 | 0.901724 | 104.3441 | 0.088920% |
| 0.25 | 1 | 0.790008 | 78.7852 | 0.044579% |

The two-seed mean rises from **0.711258 to 0.845866 (+18.93%)**. Paired increases are **20.19% and 17.51%**. Sample SDs are 0.05514 and 0.07900, respectively. Both paired changes have the same sign, which is concerning, but n=2 cannot separate systematic timestep bias from chaotic ensemble variability with useful precision. Do not fit a continuum limit or infer a convergence order from this series.

Every trajectory reaches t=568800 with finite histories. Both final and maximum absolute budget errors normalized by final absorbed work pass 0.1%. Final-tenth work ranges are only 0.0225–0.0385%, so these discrepancies are not explained by jobs ending before the prescribed crossing finishes. The new dt=0.5 run takes 3.06 science hours; dt=0.25 takes about 6.00–6.01 hours. The physical absorption remains provisional despite these operational successes.

### Existing snapshots raise a spatial warning

We inspected all 200 saved density and intensity snapshots for each of the four trajectories. These are **256 by 256 strided samples of the 1536 by 1536 grid**, at stride six. They are not full complex electric-field sideband spectra and were not anti-aliased before decimation. Their Fourier transforms can flag large-scale structure but cannot certify spatial resolution or identify the exact sideband energy distribution.

For snapshots with interpolated temperature at least half the **snapshot-sampled** peak, the maximum density-variance fraction in the fundamental modes is **43–74%** across these runs; the maximum fraction within radial mode number two is **75–86%**. These maxima occur at different times and are not time-averaged fractions. Their concentration at the largest available spatial scales makes box sensitivity a concrete concern. The sparse snapshots also miss the sharpest thermal peaks: the dt=0.25 seed-0 sampled maximum is about 96.55, below the diagnostic peak 104.34.

This evidence does **not** prove that box size causes the dt discrepancy. Subsampling aliasing, sparse times and the distinction between density/intensity and E-field spectra prevent that conclusion. It does mean that another timestep halving alone would leave a substantial independent concern unaddressed.

### Decision: no new D production in this round

The previous [bounded accounting diagnosis](../2026-12-31_evening/REVIEW.md) already demonstrated a loss-quadrature error mechanism and thermal timestep sensitivity in the unchanged solver. Its tiny final heat closure is largely a telescoping endpoint identity, not an independent thermal-accuracy certificate. The present matrix adds a persistent large observable discrepancy and a spatial warning. There is no defensible basis to calibrate shifted D3 or the more expensive D1/D2 cases from it.

The next D work should first specify a controlled diagnostic design: retain full-grid shell statistics near the hot episode, distinguish the Euler thermal update/coefficient-refresh effects from work quadrature, and choose a box-size comparison at fixed dx and explicit numerical settings. A two-seed reference/modified pair is preferable to interpreting one chaotic difference as a measured bias. That design requires its own qualification and cost assessment. No solver correction, guessed ledger subtraction, dt=0.125 production, or larger box has been silently introduced here.

## Qualification, cost and the rest of the campaign

The A30 batch uses frozen reference sources from commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. Only case admission/configuration, output labels and the compute cap change. Qualification includes exact reference/restart comparisons, all stage-end paths and derived-parameter checks using the actual heat capacity and original noise in shortened fixtures. Actual-grid GPU and real scheduler checkpoint-transfer gates remain mandatory before production.

The original handoff estimate, scaled from dt=2 to 0.25, is **32 A100-equivalent science hours per A30 job, 64 total**, plus qualification, transfers and queueing. Actual throughput can differ; the completed A10 runs are faster than that original scaling. Each new job has a 48-hour science-time cap and regular resumable checkpoints. This is a resource estimate, not a completion deadline.

No new A/B/E results arrived. A remains a reasonable stopping point. B still needs targeted power/averaging convergence, and E4 remains useful for numerical-heating sensitivity; neither is claimed resolved. C, L2, optional B expansions, higher/heated L1 rungs, and all downstream D calibration runs remain deferred.

Confidence is high in provenance, successful execution and the reported arithmetic. Confidence is moderate that this staged L1 experiment has changed materially between the tested rate settings, but low in any precise asymptotic or bound interpretation. D3 is not calibrated. Source, decisions, metrics and figures remain separate from heavy archives for a later GitHub handoff; Gab's checkout is unchanged.

![Audit comparisons](analysis/summary.png)

[Printable figure](analysis/summary.pdf). Re-running `analysis/compare.py` requires the four archived D snapshot members as well as the compact histories; the metrics/figure themselves are small handoff artifacts.
