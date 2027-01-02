# Hot-twin refinement and matched L1 seed expansion

**All five jobs completed and were audited January 1.** See [the audit and next-round decision](../../Progress_Reviews/2027-01-01/REVIEW.md). The following preserves the original launch record.

Submitted after the [December 31 evening review](../../Progress_Reviews/2026-12-31_evening/REVIEW.md), under the user's instruction to evaluate completed work and launch justified follow-ups. User-facing date: December 31, 2026, America/Cordoba; machine receipts use UTC.

| Case | Job | Settings / purpose | GPU / host / disk, GB |
|---|---|---|---|
| D3_unshifted_twin_dt0.5 | **12943402.0** | Same N=1536, L=3072, C=0.012, seed 0; next timestep check | 15 / 16 / 40 |
| L1_0_A3.3_dt0.5_seed2 | **12943403.0** | Matched new seed at dt=0.5 | 4 / 4 / 20 |
| L1_0_A3.3_dt0.5_seed3 | **12943404.0** | Matched new seed at dt=0.5 | 4 / 4 / 20 |
| L1_0_A3.3_dt0.25_seed2 | **12943405.0** | Same seed 2 at dt=0.25 | 4 / 4 / 20 |
| L1_0_A3.3_dt0.25_seed3 | **12943406.0** | Same seed 3 at dt=0.25 | 4 / 4 / 20 |

[Saved scheduler status](STATUS.md) · [submission receipts](SUBMISSIONS.json) · [exact configurations](planning/cases.json) · [release decisions](planning/SCIENCE_RELEASE.json) · [comparison map](planning/comparisons.json).

Each requests one A100/H100/H200 GPU and two CPUs, admitting sufficiently large MIG partitions. Science work is roughly **15.2 A100 GPU-hours** by scaling the original handoff estimates, before qualification, transfers and queues. Compute caps are 24 hours for D3, 6 hours for the dt=0.5 L1 jobs and 12 hours for the dt=0.25 L1 jobs. No automatic downstream release or failure retry is configured.

## Scientific scope and preserved behavior

**D3** starts fresh with the original quiet seed 0 and all reference physical settings unchanged: 2D N=1536, L=3072, E_DP=3e-4, wdot=1e-8, t_cross=189600, endpoint 568800 (original floating-point representation), C=0.012, relaxation=2e-4, zero shift, theta_tol=1e-4, Ti/Te=1 and sideband energy 1e-12. Relative to the just-completed case, only dt=0.5 and the distinguishing dt0p5 output tag change the reference case. The inherited wrapper checks current/cached temperatures before and after steps and stops at 80% of the retained-mode linear ion stability limit: theta about 4606.35 at this dt. This is not a nonlinear-accuracy certificate. Native snapshot behavior is unchanged.

**L1** starts fresh seeds 2 and 3 at both existing finest timesteps. All four use A_eff=3.3, dtheta=0.03, switch detuning=-0.3, N=256, L=512 and the original drive/stage rules. These expand the existing seeds 0/1 to four realizations at each dt. They are not retries of unfavorable outcomes. All seeds will remain in the final comparison. No slower ladder or dt=0.125 trial is included.

The reference solvers and drivers are byte-identical to the previous batch, tracing to commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. Only adapter admission checks change to accept these cases; the thermal caches, stage-loop restart position and native reconstruction logic remain unchanged. No energy ledger or equation is corrected or replaced in this batch. The [bounded accounting diagnosis](../../Progress_Reviews/2026-12-31_evening/analysis/accounting_probe.json) is separate analysis, not worker code. No external scientific initial checkpoint is required.

## Qualification and execution

**57 bounded CPU/configuration checks passed:** 7 D, 24 L1 across the four cases, 15 ion-mode/guard checks including the new D timestep, and 11 stage-end/restart checks. See [source-bound validation](qualification/local_validation.json), [physical-setting checks](qualification/config_comparisons.json), and [prepared-input/deck checks](qualification/pre_submission_checks.json).

Each worker verifies input hashes and runs a shortened actual-grid test, forces a checkpoint exit 85, requires real scheduler transfer/relaunch, verifies the checkpoint hash, and compares the resumed fields/history with a fresh frozen reference on the GPU. D3 additionally requires a finite theta=400 resource probe and an explicit highest-retained-ion-mode comparison at dt=0.5. Only after this gate passes does the worker begin production from fresh initial conditions. Passing GPU gates do not imply final scientific acceptance.

Atomic production checkpoints retain thermal operator/integrating-factor caches and full histories; L1 also retains its position within the original stage-switch iteration. Passed GPU-gate evidence travels with later checkpoints. Error/cap exits retain evidence and hold the job for review. All prior attempts remain untouched.

## Planned assessment

D3 must be reviewed for wave-budget error (<0.1% target), f sensitivity, thermal history and endpoint completion against both dt=1 and dt=2. The small final heat residual is not an independent thermal-accuracy test: Euler heat and trapezoidal loss obey a telescoping endpoint identity. If dt=0.5 remains inadequate, inspect thermal evolution and ledger quadrature before expanding the large-grid study. Shifted cases and large D1 refinement remain gated.

For L1, report every seed's c_core, c_wing, c_total, Q_in, preparation/end flags and budgets. Compare all four paired changes and both ensemble means/scatters; do not discard outliers to match expectations. Four seeds do not automatically establish 3% equivalence. An inconclusive statistical comparison is not acceptance. The slow A_eff ladder remains gated on review.

## Files and handoff

`software/` contains frozen source, adapters and tests; `planning/` exact cases and decisions; `qualification/` compact evidence; `operations/` preparation, pre-submission verification, launch, collection and handoff scripts. `runs/<case>/attempt001/` contains the frozen config/input/manifest/deck and receipt, plus copied logs and returned products. `handoff/` separates small transferable files from excluded/optional artifacts.

`python operations/collect.py` refreshes the saved status and compact products. `python operations/build_handoff_index.py` refreshes the lightweight inventory without copying, deleting or publishing anything. `operations/check_prepared.py` verifies the prepared archives and expanded Condor settings. Do not rerun submission scripts casually; receipts protect against duplicate/uncertain submissions.

The shared vendor bundle and scientific container are reused with recorded hashes. Heavy archives and checkpoints remain on staging. Selected compact result histories can be carried over explicitly after size/relevance review. Site-specific scheduler paths remain provenance records and need adaptation/requalification for another site. See the [project GitHub handoff guide](../../GITHUB_HANDOFF.md) and [batch handoff notes](../../../../data/EXTERNAL_ARTIFACTS.md). Gab's checkout has not been modified or published.
