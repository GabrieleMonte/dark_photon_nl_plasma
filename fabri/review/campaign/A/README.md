# A campaign: slow-sweep seeds and smooth-start controls

**Latest assessment — December 31, 2026 (America/Cordoba):** All five runs are complete. No additional A job is recommended immediately; the slow-sweep seed result remains encouraging. See [the final-batch review](../Progress_Reviews/2026-12-31/REVIEW.md). Earlier entries below are historical.

**Latest progress update: December 30, 2026, around 12:30 UTC.** All five initial cases are complete. The slow ZA40 seeds give f=0.58062 and 0.57379; including historical seed zero gives mean 0.57568 and sample standard deviation 0.00432. Both new seeds pass final budget/completion checks. The faster smooth-start comparison remains inconclusive about a mean effect; slow smooth-start work remains deferred.

See [the current review and held-job diagnosis](../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) and [the new recovery/check batch](../Followups/2026-12-30_0915/README.md). The sections below document the original launch.

Prepared December 29, 2026 from Gab's clean commit
`99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`.
Scope: the **five initial A1/A2 runs** in
[the current run plan](../../../data/EXTERNAL_ARTIFACTS.md).
The user authorized this launch after the [update review](../Updates/99e5f3b/REVIEW.md).

## Status and records

Controller **12922879.0** is submitted. The batch is gated on a bounded GPU
qualification, job **12922877.0**. The small CPU
reference comparisons and the actual-timescale envelope forcing/work checks passed.
See [STATUS.md](STATUS.md) for the latest saved scheduler observation,
[workflow/submission.json](workflow/submission.json) for the controller receipt,
and [qualification/RELEASE.json](qualification/RELEASE.json) when the gate passes.
This file and the status snapshot are records, not a promise of continuous monitoring.

Every attempt has its own configuration, input archive, source/runtime hashes, submit
description and scheduler receipt under `runs/<case>/attempt001/`. Logs are copied there
by `operations/collect_a.py`. Home-directory streamed logs and the live DAG records are
under `/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/A/`.

## Exact runs and comparisons

All are unheated 2D Zakharov runs, **N=256, L=512, E_DP=1e-4**, with the reference defaults
`Ws0=1e-12`, `nu_s=0.5`, `Gamma_c=4`, `k_c=0.25`, `Ti/Te=1`, and the proton/electron
mass ratio. Each starts from freshly seeded quiet plasma. No external checkpoint is needed.

| Cases | Seeds | wdot | t_cross | T_end | dt | T_on | Existing comparison |
|---|---|---:|---:|---:|---:|---:|---|
| A1_ZA40_seed1, A1_ZA40_seed2 | 1, 2 | 2e-10 | 1e7 | 2e7 | 2 | 0 | ZA40 seed 0 |
| A2_Zp_Ton_seed0/1/2 | 0, 1, 2 | 1e-8 | 2e5 | 4e5 | 1 | 50000 | Zp, Zp-s1, Zp-s2 |

Times are in inverse plasma-frequency units. Both sweeps cover detuning −0.002 to +0.002.
A2 uses the existing `sin²(pi t/(2 T_on))` envelope before T_on, then unity. The envelope
multiplies both the forcing and the instantaneous drive-work diagnostic. Each family
retains its reference timestep; A1 and A2 do not constitute a matched sweep-rate comparison.

The five cases were extracted from the committed `CASES` registry without executing
the driver: [planning/cases.json](planning/cases.json). The four existing compact control
products were copied from our materialized review snapshot after verifying their complete
hashes against the current repository LFS pointers. Their settings and hashes are in
[inputs/controls/manifest.json](inputs/controls/manifest.json). Those comparisons therefore
do not depend on access to Gab's raw archive. Historical GPU/library versions may differ;
matching a seed does not promise an identical long chaotic trajectory across runtimes.

The [control summary](inputs/controls/summary.json) confirms complete, strictly ordered
diagnostic histories and reproduces the following final values:

| Control | Seed | f = Q_in/Q_lin | Final absolute budget residual / abs(Q_in) |
|---|---:|---:|---:|
| ZA40 | 0 | 0.57263949 | 6.26e-4 |
| Zp | 0 | 0.71571644 | 6.76e-5 |
| Zp-s1 | 1 | 0.68668249 | 6.28e-5 |
| Zp-s2 | 2 | 0.63213819 | 7.04e-5 |

These are historical controls, not new A results. End-time and energy checks alone do
not establish that the deposit has settled; compare the late-window histories as well.

## Implementation and checkpoint protection

[zakharov.py](software/reference/python/zakharov.py) and
[run_zakharov.py](software/reference/python/run_zakharov.py) are unchanged frozen copies;
[planning/source.json](planning/source.json) identifies their hashes and commit.
The wrapper [run_a.py](software/run_a.py) calls the upstream `run_case` function directly.
It retains the original stepping, chunk boundaries, seeding, diagnostic and snapshot
cadences, final table formatting and filenames.

The only production hook intercepts the driver's partial-diagnostic save **after** its
matching field checkpoint has been written. It combines the full fields, clock, work/loss
ledger, diagnostic and snapshot history, configuration hash and elapsed time into one
atomically replaced `restart.npz`. A resumed worker validates that hash and reconstructs
the exact checkpoint/partial-file pair expected by the original driver. The driver also
checks their matching times. Once per approximately one wall-clock hour, at a reference
chunk boundary, the worker exits 85 so HTCondor transfers the checkpoint and relaunches it.
An eviction can lose computation since the last successful checkpoint transfer.

Reference output cadence:

| Family | Chunk duration | Diagnostic interval | Snapshot interval | Final diagnostic rows |
|---|---:|---:|---:|---:|
| A1 | 400000 | 100 | 100000 | 200000 |
| A2 | 10000 | 10 | 2000 | 40000 |

Both have 200 field snapshots. The A1 cadence means the hourly checkpoint transfer occurs
at the next native chunk boundary; it is not an exact one-hour guarantee. Native state
and history are saved every chunk in worker scratch.

Returned `results_<cluster>_<process>.tar` contains the reference `.dat`, snapshot NPZ and
final field checkpoint under `native/`, the combined restart, a full-precision diagnostic
`result.npz`, runtime information and a numerical-completion status. Results remain marked
scientifically pending until the checks below. No global upstream manifest is rebuilt.

## Qualification

[qualify_a.py](software/qualify_a.py) compares the actual driver with the wrapper for both
timesteps/envelope variants: exact fields, reference tables, snapshots, and interrupted
versus uninterrupted histories. It also rejects a mismatched restart configuration.
CPU tests use N=16; GPU tests use the production N=256. Bounded qualification cases shorten
T_end to 600 and the envelope to 400, and lower the chunk floor to 200 in both compared
executions. **These test-only changes are absent from production.**

The actual T_on=50000 envelope is separately checked at t=0,12500,25000,50000,60000:
both its force and work agree with a constant drive of the corresponding instantaneous
amplitude. See [CPU results](qualification/cpu_checks.json) and
[envelope results](qualification/envelope_checks.json). A boolean-conversion typo in the
isolated envelope-check script was corrected and the check rerun; both logs are retained.
It did not affect any simulation code or submitted input.

The GPU pilot additionally forces a real scheduler restart midway through switch-on.
Its completed fields, table and snapshots must equal a fresh uninterrupted reference
execution. The batch gate checks all fourteen GPU comparisons, that native-restart
comparison, final time/rows, transfer/relaunch evidence, and matching source/runtime hashes
for every production input. Each child rechecks its own frozen archive before submission.
The scheduler releases all five independent children only after this gate succeeds.

These checks validate implementation and restart equivalence, not production convergence,
the final deposit, or the ultimate observational constraints. In particular, the existing
reference's dt=2 approximation is preserved, not newly certified by the short tests.

## Runtime and cost

The campaign reuses B's isolated CuPy 13.6.0/fastrlock 0.8.3 bundle and the same Python
3.11 container. The vendor archive is a declared input at
`../B/software/vendor_bundle.tar.gz`; its SHA is checked by each worker. The image is
`/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif`.
Its recorded SHA comes from the existing sidecar. Actual library/driver versions and
GPU identity are recorded inside each job; the image filename alone does not determine
the CUDA runtime version (B's pilot reported runtime 12.9, driver 12.8).

Each job requests one A100/H100/H200 GPU, allowing MIG partitions for these small 2D
grids, with at least 4 GiB advertised GPU memory, two CPUs, 4 GiB host RAM and 20 GiB disk.
The GPU pilot tests the same requests. Unlike 3D B, these runs need little device memory;
partition throughput can still affect elapsed time. Compute-time caps are 24 hours for
each A1 trajectory and four hours for each A2, checked at chunk boundaries. Hitting a
cap retains state and stops for review, rather than silently truncating the science run.

Gab's planning budget is **about 30 A100 GPU-hours** for A. The existing ZA40 seed-0
record is 10.842 GPU-hours, so the two new slow seeds dominate. Queue time, transfers,
checkpoint overhead and the device assigned can change elapsed completion time.

## Scientific acceptance and the conditional follow-up

1. Verify final times, all diagnostic/snapshot joins and finite values. Assess the final
   energy residual against Gab's 1e-3 target; retain the full residual history.
2. Check completion of each swept deposit using the last 10% of its window: late power
   below 1% of peak or Q_in flat to 1%, with oscillations and signed work visible. The
   wrapper records both conservative late-window metrics; a successful job exit alone
   does not mean the deposit has finished. Do not clip negative work or stop near a peak.
3. A1: compare f=Q_in/Q_lin for seeds 0,1,2 at identical physical settings. Report all
   three values, range and scatter. Three seeds provide a limited uncertainty estimate,
   not a precisely known distribution or a timestep/box convergence study.
4. A2: compare each smooth-start result with its same-seed abrupt-start control, then
   report the paired differences and their mean/scatter. Separate start-history effects
   from random-realization variation. Do not transfer PIC's reduced-box scatter to A.
5. The handoff's trigger is a change in f larger than **0.03**. Interpret it transparently
   using the matched comparisons and their scatter. Such a result motivates the separate
   smooth-start ZA40 follow-up; it is **not included in these initial five jobs**. Its exact
   settings and cost should be recorded when the initial results justify it.

Next analysis destinations are Gab's notebooks 03 (deposit versus adiabaticity) and 05
(statistics), with SUMMARY updated only after acceptance. A does not by itself resolve
the heated response, kinetic convergence or spectral-distortion forward calculation.

Refresh status and collect returned products from the access point with:
`python Expensive_Runs/A/operations/collect_a.py`.
This collector does not submit, release, remove or otherwise alter simulation jobs.
