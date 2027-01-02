# D1 recovery and remaining L1 seed comparison

Prepared and submitted **December 30, 2026, 12:27 UTC**, following the user's request to assess running/completed jobs and relaunch appropriately. See the [review and failure diagnosis](../../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md).

| Case | New job | Purpose | GPU / host / disk request, GB |
|---|---|---|---|
| D1_unshifted_twin_dt1 | **12930249.0** | Fresh dt=1 replacement for numerically failed D1 12923288.0 | 39 / 32 / 80 |
| L1_0_A3.3_dt0.5_seed1 | **12930250.0** | Complete the dt=0.5 seed pair after nonmonotonic seed-zero refinement | 4 / 4 / 20 |

Both are queued in the initial saved snapshot. See [STATUS.md](STATUS.md), [receipts](SUBMISSIONS.json), [exact cases](planning/cases.json), [scientific release decisions](planning/SCIENCE_RELEASE.json) and [prepared-input checks](qualification/pre_submission_checks.json). Each requests one suitable A100/H100/H200 GPU and two CPUs; D1 excludes MIG partitions. Approximate planning costs are 15 A100 GPU-hours for D1 at half the original dt, and 1.2 A100 GPU-hours for the new L1 seed, plus preflight/transfers. Device-dependent runtime can differ substantially. Compute caps are 48 hours and 6 hours, respectively.

## Changes and preserved reference behavior

D1 keeps the committed grid, heat capacity, relaxation, drive, window, seed, zero relativistic shift and theta tolerance. Only **dt=1** and a distinguishing `dt1` tag change the reference case. The new run begins at t=0; no failed prefix is imported. Its full old archive remains under [the previous attempt](../2026-12-30/runs/D1_unshifted_twin/attempt001). The [removal receipt](../2026-12-30/runs/D1_unshifted_twin/attempt001/retirement.json) records retirement of 12923288.0 after the replacement was confirmed queued.

The local D wrapper additionally checks the scalar and cached-operator temperatures before and after each step. It fails at 80% of the frozen-temperature linear ion RK4 limit, approximately theta=1152.9 for this dt/grid. This is a guard, not an adaptive solver or a proof of nonlinear accuracy. Failure preserves the last complete checkpoint. All thermal caches and native histories continue to use the previously qualified exact restart path.

The L1 adapter and reference are unchanged. Its only experimental difference from the completed dt=0.5 seed-zero check is **seed=1**. It retains the same stage settings and checkpoints, including thermal caches and the position within a stage-switch iteration. The slow A_eff ladder remains deferred.

All frozen reference files are byte-identical to the prior batch and ultimately Gab's commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. The repository itself is untouched. Existing B/D3/E jobs are untouched.

## Qualification and production gate

**11 CPU reference/restart checks passed:** six D checks and five staged L1 checks. They compare resumed histories and fields with the frozen reference, require finite ordered diagnostics, force an interruption, delete native generated files before reconstruction, and reject a wrong configuration hash. See [D results](qualification/cpu_D.json), [L1 results](qualification/cpu_L1.json) and [source-bound validation](qualification/local_validation.json).

**15 ion-mode/guard checks passed.** A small grid with the exact D1 maximum retained wavenumber reproduces the RK4 amplification at theta=372.9745 and 400, for dt=2, 1 and 0.5, to better than 1e-14 relative error over twelve steps. Guard checks exercise both scalar and cached-operator temperatures. See [reproducer](software/check_ion_stability.py), [helper](software/D/ion_stability.py), and [evidence](qualification/ion_stability.json).

Each job must then pass these in-job GPU gates before production:

1. Run the shortened test at the actual grid and timestep, write an atomic checkpoint, hash it, and exit 85.
2. Require a real HTCondor transfer/relaunch, verify that hash, reconstruct native files and finish the test.
3. Compare fields and histories exactly against an uninterrupted frozen reference on that GPU.
4. For D1, test the actual full grid at **theta=400** with heating active and require finite histories plus memory margin. Separately exercise the highest retained ion mode at theta=400 with zero electric field/fixed temperature, require agreement with RK4 and decaying amplification. Models are freed between these tests.
5. Save the gate evidence and start the production trajectory from its original initial conditions.

Passing a GPU gate is an implementation/resource check; it does not certify the final energy budget, thermal resolution or box size. No GPU pass is claimed until the returned evidence exists. Production resumes preserve `resume/PREFLIGHT.json`, so ordinary restarts do not repeat a passed gate.

## Files and operations

`runs/<case>/attempt001/` contains the frozen config, manifest, input archive, submit deck, expanded dry-run ad and submission receipt. The archive defines the executable science input. `operations/launch_prepared.py` verifies prepared hashes and refuses duplicate or uncertain submissions. `operations/collect.py` refreshes copied logs, compact returned products and scheduler status without resubmitting.

The container and shared CuPy bundle are the same as the previous campaigns; their provenance is recorded in each manifest. `results.tar` retains full restart evidence, with compact result/status/runtime/preflight files extracted by the collector. Error exits hold the job for diagnosis rather than retrying blindly.

The new D1 result must pass energy, endpoint, spectral and convergence review before measuring D or choosing D2's shift. The new L1 seed will complete the paired table; two seeds may still be insufficient to distinguish stochastic scatter from systematic discretization error. Neither submission automatically releases downstream jobs.
