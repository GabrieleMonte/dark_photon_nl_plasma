# B campaign: required 3D holds

**Latest assessment — December 31, 2026 (America/Cordoba):** All nine trajectories are complete. The x=+1 dt=1 refinement passes the budget but shifts late mean power by 6.47%. Further targeted convergence/averaging precedes accepting the full profile. See [the final-batch review](../Progress_Reviews/2026-12-31/REVIEW.md). Earlier entries below are historical.

**Latest progress update: December 30, 2026, around 12:30 UTC.** All eight initial holds are complete. The last x=-0.92 hold ignited, but its local budget error is 0.1692% and its late-window power difference is 8.39%. The turbulent holds still fail the 0.1% local budget target. Existing x=+1 dt=1 refinement 12923294.0 remains queued; calibration awaits numerical/stationarity checks.

See [the current review and held-job diagnosis](../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) and [the new recovery/check batch](../Followups/2026-12-30_0915/README.md). The sections below document the original launch.

Prepared 2026-12-29 from Gab's commit `9c3a9d74f89d0279cc0a0af579c471273cdcf4fc`.
Scope: the **six required B1 ramp-and-holds and two required B2 hot holds** in
[the frozen run plan](../../../data/EXTERNAL_ARTIFACTS.md).
B3/B4 are optional follow-ups and are not included in this batch.

## Status and where to look

Production release is gated on a short GPU/scheduler qualification. **Pilot
12920427.0 completed successfully**, including all thirteen numerical/reference checks
and one real scheduler checkpoint/relaunch. See
[qualification/qualification.json](qualification/qualification.json) and
[the captured log](../../../data/EXTERNAL_ARTIFACTS.md).
Production submission receipts are under `runs/<case>/attempt001/submission.json` once
the scheduler creates each child job;
qualification attempts have their own directory under `qualification/qualification/`.
`STATUS.md` records the most recent observed scheduler state, not a live monitor.

**All eight production jobs were submitted at 14:11 CST on December 29:**
**12920472.0–12920479.0**, initially queued for GPUs. The managed batch controller is **12920462.0**; its
[workflow](../../../data/EXTERNAL_ARTIFACTS.md) adopts the completed pilot, verifies its returned
evidence, and releases the eight independent production nodes. Every child also checks
its frozen input hash before submission. The controller enforces at most eight
production jobs at a time. See [workflow/submission.json](workflow/submission.json),
[the preparation checks](workflow/pre_submission_checks.json), and
[the passing release receipt](qualification/RELEASE.json).

The GitHub checkout, older reviews, and independent campaigns are not modified.
Every attempt has its own frozen input archive, configuration, file hashes, submit
description, and submission receipt. The submitted archive, rather than a later edit
of `software/`, determines what actually executes.

## Exact cases

All use **3D, N=256, L=512, dt=2, E_DP=1e-4, zeta_ref=4.64e-4**, with the reference
electron/proton mass ratio, Ti/Te=1, Gamma_c=4, k_c=0.25, nu_s=0.5.
The case registry is [planning/cases.json](planning/cases.json).
Times are in inverse plasma-frequency units; x=Delta/zeta_ref.

| Case | Initial preparation | Hold time |
|---|---|---:|
| B1_x-1.12 | Reference two-stage approach, seed 1 | 150000 |
| B1_x-1.07 | Reference two-stage approach, seed 1 | 150000 |
| B1_x-0.92 | Reference two-stage approach, seed 1 | 300000 |
| B1_x-0.82 | Reference two-stage approach, seed 1 | 250000 |
| B1_x-0.60 | Reference two-stage approach, seed 1 | 200000 |
| B1_x-0.40 | Reference two-stage approach, seed 1 | 200000 |
| B2_x+0.50 | Verified final Z3long fields, clock reset to zero | 300000 |
| B2_x+1.00 | Same verified final Z3long fields | 300000 |

B1 seeds Ws=1e-12, ramps x=-6 to -1.5 at wdot=3.45e-8 and then to the target at
wdot=1e-8. The exact upstream continuous phase function is used, including transitions
inside a timestep. The reference global 2000-step chunk endpoints and rounded final
timestep are preserved. The six lowest longitudinal sideband-pair energies are saved
at the reference chunk cadence, and ordinary diagnostics every 10 steps.

B2 starts from the materialized 1,342,179,026-byte LFS object whose SHA-256 is
`c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a`.
It preserves the fields and inherited work/loss counters and resets only the clock,
exactly as Gab's driver does. Constant detuning starts with phase zero. The upstream
monolithic evolution is divided into 2000-step chunks; this divides evenly by the
diagnostic cadence and preserves the reference time series in the bounded test.

## What changed around the reference code

[The solver](software/reference/python/zakharov.py) and
[both](software/reference/review/run_ramp_hold.py)
[drivers](software/reference/review/run_offresonance_long.py) are byte-for-byte frozen
copies; [planning/source.json](planning/source.json) records their provenance.
[run_b.py](software/run_b.py) executes the reference definitions and adds:

* Atomic restart files containing the three Fourier fields, clock, work/loss counters,
  initial energy ledger, configuration hash, next chunk, and **all diagnostic history**.
* Approximately hourly [native HTCondor self-checkpointing](https://htcondor.readthedocs.io/en/main/users-manual/self-checkpointing-applications.html)
  using exit code 85 and `transfer_checkpoint_files`. An eviction can lose work since
  the last successfully transferred checkpoint. Subsequent execution continues from
  that checkpoint; it never reseeds a saved trajectory.
* Full work/loss histories, including the quantities omitted from the original B2
  compact output. For a hot hold the useful budget is the **difference from the loaded
  state**: `(W-W_initial) - (Q_in-Q_in_initial) + (Q_loss-Q_loss_initial)`.
  The original cumulative counters and diagnostic budget are also retained. Their
  inherited offset must not be mistaken for an error in the new hold.
* Explicit failure on missing GPU, wrong input hash, mismatched restart configuration,
  nonfinite diagnostics, or the registered total compute-time cap. A completed
  trajectory is labelled scientifically pending, not automatically accepted.

No equations, damping, drive history, initial fields, timestep, grid, noise strength,
or requested physical duration are changed. Container/runtime choices can still cause
floating-point differences from Gab's original GPU execution; long turbulent paths
are not claimed to be bitwise reproducible across different hardware/library versions.

## Qualification and runtime

[qualify_b.py](software/qualify_b.py) compares actual executions of the two upstream
drivers with the wrapper, using matched, explicitly shortened test settings on N=16.
It checks exact diagnostics, exact state/history after interruption and restart, and
rejection of an incompatible restart. This is a wrapper equivalence check, not a
production-resolution accuracy/convergence study.

The GPU qualification additionally compares identical CPU/GPU initial Fourier states,
loads and evolves the full N=256 hot state, measures device memory and short-run speed,
tests checkpoint replay, and forces a genuine HTCondor exit-85/restart cycle.
Production requires a passing `qualification/RELEASE.json` tied to the adapter hash.

The pilot used an **A100 80 GB MIG 3g.40gb partition**, with 42.14 GB reported device
memory. The hot-state probe allocated 13.82 GB in the CuPy pool and took 5.70 seconds
for 20 steps. These are a short-probe allocation/speed sample, not a peak-memory
guarantee or a whole-A100 production benchmark. Production excludes MIG partitions.
The full forced-restart trajectory reached t=80 with four diagnostic rows and one
resume. Exact small-grid reference comparisons and GPU hot-state replay passed.

**Accuracy qualification:** that very short hot probe has local budget residual
`-1.104e-6`, or `1.323e-3` of its local work. This is slightly above the plan's `1e-3`
**final-production** target. It does not certify production accuracy or trigger a
change to Gab's dt=2 reference setup. Check the full-run local budget and averaging
windows before using any result; a persistent excess would need convergence work.

Runtime: the existing Python 3.11, cu128-tagged container
`/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif`,
NumPy 2.3.5, and an isolated CuPy 13.6.0/fastrlock 0.8.3 bundle. Nothing is installed
globally. In the actual pilot, CuPy reported CUDA runtime 12.9 and driver 12.8; these
observed values are preserved in `runtime.json` rather than inferred from the image
filename. The container SHA recorded in manifests comes from its existing sidecar;
the whole 4.1 GiB image has not been independently rehashed in this preparation.
Each worker verifies all bundled source/configuration files, the vendor archive,
and, for B2, the hot-state input before evolving.

Each job requests one A100/H100/H200 GPU with at least the advertised memory of an
A100 40 GB, two CPUs, 24 GiB host memory and 30 GiB disk. Gab estimates about **57
A100 GPU-hours** for these eight production cases. Local timings are a calibration,
not a promise about queue time or full-run cost. The compute-time safety cap is
18 hours per production trajectory; hitting it preserves state and requires review.

Submit decks and streamed logs reside under
`/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/B/<case>/<attempt>/`.
Durable input/output archives and receipts reside here on staging. Outputs return as
`results_<cluster>_<process>.tar`. Scheduler tag: `GabBCampaign="Gab_B_20261229"`.
Do not resubmit an existing case without reconciling its receipt, queue/history and
output; the launcher deliberately refuses to duplicate an active or held case.

## Scientific review after completion

These are fixed-detuning holds. They should not be rejected because late power remains
positive: persistent absorption is the quantity they measure. Apply stationarity and
window checks rather than the plan's generic requirement that a sweep deposit finish.

1. Verify final time, finite diagnostics, restart joins, input hashes and the local
   energy budget. Compare the plan's 1e-3 budget target where local work is appreciable;
   near-zero signed work can make that relative ratio misleading. Retain absolute
   residuals and assess any failure before using the means.
2. For B1 identify ignition from sideband growth; inspect pump, Ws and low-mode histories.
   Use the later of half the hold and ignition+60000 as the first candidate averaging
   time, as in Gab's recipe. Inspect multiple late windows/block means, drift and
   correlated fluctuations. Do not force an ignition label onto the two quiet controls.
3. For B2 retain the reference twenty 15000-unit power block means. Examine ageing,
   changes of branch, and sensitivity to the averaging window. Keep the signed power;
   do not convert coherent reversible oscillations into positive heating by clipping.
4. A state that ignites too late or has not settled needs an explicit extension decision;
   a successfully finished job alone does not establish the asymptotic mean. These
   seed-1 runs do not measure seed scatter or grid/box/timestep convergence.
5. Only after those checks combine the holds with the existing 3D on-resonance and hot
   scan data to reconstruct the line area. The 3D area-analysis routine remains to be
   developed. Without optional B3 there is no direct slow 3D crossing comparison, and
   these eight runs alone do not deliver observational constraints on epsilon(m).

Retain every attempt, including failed qualification attempts and their explanation.
Compact products can later be exported with Gab's expected filenames; do not overwrite
his archive or regenerate its global manifest during this launch.

## Operational history

The first controller submission was rejected because its working directory was on
staging; no job was created. Controller 12920460.0 then exited while parsing an incorrect
`SCRIPT DEFER` keyword order, before creating any production child. Both records and
logs are retained under `workflow/`. Controller 12920462.0 uses the corrected documented
syntax and a home-directory working directory. Qualification `attempt002` was prepared
as a possible replacement while the first pilot queued, but was **never submitted**:
the original pilot started and completed successfully. These operational attempts did
not repeat any production evolution.

The dependency behavior follows [HTCondor's DAGMan specification](https://htcondor.readthedocs.io/en/latest/automated-workflows/dagman-introduction.html).
To refresh archived logs, child receipts and the status snapshot, run
`python Expensive_Runs/B/operations/collect_b.py` from the project directory on the access
point. This command observes and collects; it does not submit, release or remove jobs.
