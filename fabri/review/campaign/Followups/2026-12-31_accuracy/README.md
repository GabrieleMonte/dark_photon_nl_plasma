# December 31 accuracy tranche: D3 and paired L1 refinement

**Completed and reviewed December 31 evening.** All three jobs returned normally. Their numerical/scientific assessment and subsequent submissions are in [the evening review](../../Progress_Reviews/2026-12-31_evening/REVIEW.md). The following sections preserve the launch record.

The user authorized these three checks after the [final submitted-batch review](../../Progress_Reviews/2026-12-31/REVIEW.md). Dates are December 31, 2026, America/Cordoba; receipts and scheduler snapshots use UTC.

| Case | Job | Matched comparison | GPU / host / disk request, GB |
|---|---|---|---|
| **D3_unshifted_twin_dt1** | **12939024.0** | D3 unshifted twin at dt=2, job 12923289.0 | 15 / 16 / 40 |
| **L1_0_A3.3_dt0.25_seed0** | **12939025.0** | L1 dt=0.5 seed 0, job 12923290.0 | 4 / 4 / 20 |
| **L1_0_A3.3_dt0.25_seed1** | **12939026.0** | L1 dt=0.5 seed 1, job 12930250.0 | 4 / 4 / 20 |

[Current saved status](STATUS.md) · [submission receipts](SUBMISSIONS.json) · [exact cases](planning/cases.json) · [comparison map](planning/comparisons.json) · [release rationale](planning/SCIENCE_RELEASE.json).

All three are independent one-GPU/two-CPU jobs. They accept suitable A100/H100/H200 devices, including sufficiently large MIG partitions. Expected total science work is roughly **9 A100 GPU-hours**, based on timestep scaling of the handoff estimates, not a local benchmark. Qualification, checkpoint transfers and queues add overhead. Compute caps are 24 hours for D3 and 12 hours for each L1 job. A cap or error preserves evidence and holds the job; there is no blind retry or automatic downstream release.

## Exact scope

**D3:** fresh quiet seed-zero initial conditions; 2D N=1536, L=3072, E_DP=3e-4, wdot=1e-8, t_cross=189600, T_end=568800 (the original floating-point representation is retained), C=0.012, relaxation=2e-4, zero relativistic shift, theta_tol=1e-4. The reference case differs only by **dt=1 instead of 2** and the distinguishing `dt1` tag. Reference defaults retain Ti/Te=1 and the initial sideband energy 1e-12.

The wrapper retains the D1 recovery's ion stability guard: it checks both current and cached-operator temperatures before/after every step and stops at 80% of the actual retained-grid RK4 ion limit. For this grid at dt=1 the limit is theta=1439.4833 and the guard is theta=1151.5866. It does not adapt the timestep or alter the evolution equations. Stability does not establish nonlinear accuracy. Existing native snapshots are retained; no new spectral estimator or integration scheme is introduced in this matched timestep experiment.

**L1:** fresh seeds 0 and 1; 2D N=256, L=512, A_eff=3.3, dtheta=0.03, switch detuning=-0.3, **dt=0.25**. All stage durations, switch/stall rules, drive and physical parameters retain the original driver settings. The normal reference diagnostic cadence changes with dt; its per-step work accounting and stage rules are preserved. Atomic restarts retain thermal coefficient caches and the location within a stage-switch iteration.

Neither experiment imports a completed or failed production prefix. Frozen solvers/drivers are byte-identical to the preceding batch and trace to Gab's commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. Gab's checkout is unchanged. Local adapter edits only admit the requested production cases. The D guard and all checkpoint mechanics are inherited from the qualified prior implementation.

## Qualification before production

**41 bounded CPU/configuration checks passed:**

- 7 D checks, including the production-case guard, exact reference table/fields/snapshots after a forced restart, finite ordered history and rejection of mismatched configuration.
- 12 L1 checks across the requested seeds, including production configuration, exact reference results/fields after a stage-switch restart, valid history and configuration rejection.
- 11 ion stability/guard checks at the actual maximum D3 retained wavenumber, represented on a small CPU grid.
- 11 additional L1 checks at dt=0.25, covering quiet/capped/reached stage endings and interruptions at the first switch, inside stage 2 and at the second switch where applicable. Native generated files are deleted before selected restarts to test their reconstruction. Quiet/capped qualification trajectories must be marked scientifically unqualified.

See [source-bound validation](qualification/local_validation.json), [physical-setting comparison](qualification/config_comparisons.json), [prepared-archive/deck checks](qualification/pre_submission_checks.json), and the individual JSON/log files under `qualification/`.

Each submitted job must additionally pass its **actual-grid GPU and native scheduler-transfer preflight**:

1. Write and hash an atomic checkpoint during the shortened qualification schedule; exit 85.
2. Require HTCondor to transfer/relaunch it, verify the hash and reconstruct native files.
3. Finish the test and compare fields/histories exactly with an uninterrupted frozen reference on the GPU.
4. For D3, require a finite theta=400 resource probe with at least 2 GiB free device-memory margin, and agreement/decay of the highest retained ion mode at theta=400 and dt=1.
5. Save `preflight.json` and start the real trajectory from its original initial conditions.

No GPU pass is claimed merely from submission. A returned `resume/PREFLIGHT.json` skips repeated qualification on subsequent ordinary production restarts. Preflight state and production state occupy separate directories. The manifest and archive hashes bind every worker to the reviewed source/configuration.

## What the results will decide

For **D3**, recompute the final wave budget (target <0.1%), heat closure, endpoint completion and f sensitivity to dt. Compare with the dt=2 result, but do not treat that inaccurate baseline as a converged truth. If dt=1 still fails, investigate the coupled thermal update/operator refresh/work integration before large D1 refinements. Neither shifted D3 nor D2 is automatically authorized by numerical completion.

For **L1**, compare both seeds' c_core+c_wing and Q_in with dt=0.5, retaining stage-preparation, stage-end, energy and endpoint checks. The nominal comparison target is 3%; two seeds still give limited ensemble information. A small budget alone is not convergence, and a stage-2 c_core near 1.8 is partly enforced by the chosen detuning endpoints. The slow A_eff ladder remains gated on review.

## Organization and eventual GitHub transfer

- `software/`: frozen reference source, adapters and bounded tests.
- `planning/`: exact cases, comparison paths and release rationale.
- `qualification/`: compact checks, source hashes and bounded test logs.
- `operations/`: preparation, duplicate-protected submission, collection and handoff-index scripts.
- `runs/<case>/attempt001/`: immutable submitted input/config/manifest/deck and receipt; copied logs and returned products are added here.
- `handoff/`: lightweight-file inventory and excluded/optional artifact index.

Heavy input/results archives and full state/checkpoint files stay local. Compact metadata are separate; selected result histories can be exported deliberately after their sizes and scientific relevance are reviewed. The shared CuPy archive and container are reused from the existing campaigns, with provenance in each manifest. These jobs require no external scientific initial-state file.

Read the project-wide [GitHub handoff guide](../../GITHUB_HANDOFF.md) and [batch handoff notes](../../../../data/EXTERNAL_ARTIFACTS.md). `operations/build_handoff_index.py` refreshes the inventories without copying, deleting or publishing anything. The scheduler paths remain the actual CHTC paths used; adapt site configuration and requalify before rerunning elsewhere. Preserve the original submitted records.

To refresh status, run `python operations/collect.py`; then run `python operations/build_handoff_index.py` for the handoff inventory. Neither command submits new work. Status snapshots are not continuous monitoring.
