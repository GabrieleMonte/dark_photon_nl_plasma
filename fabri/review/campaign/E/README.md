# E: kinetic seed runs and energy diagnostics

**Latest assessment — December 31, 2026 (America/Cordoba):** All three production runs completed. P1 seed ensemble mean f=0.5980, H3 mean f=0.4893. New energy ledgers close, but numerical heating remains nonzero and convergence is untested. E4 is scientifically motivated; it has not been submitted. See [the final-batch review](../Progress_Reviews/2026-12-31/REVIEW.md). Earlier entries below are historical.

**Latest progress update: December 30, 2026, around 12:30 UTC.** All three production jobs (12923158.0, 12923159.0, 12923160.0) are running after qualification. Last copied log samples reached approximately 75.5%, 45.0% and 18.6% of their simulated time windows; these are not final results or wall-time forecasts. Accounting residuals are small while accumulated numerical heating is nonzero. E4 remains deferred.

See [the current review and held-job diagnosis](../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) and [the new recovery/check batch](../Followups/2026-12-30_0915/README.md). The sections below document the original launch.

Prepared and authorized on December 29, 2026 (America/Chicago; submission timestamps are UTC).
Source: Gab's clean checkout at **`99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`**.

**E0 is already complete upstream. This campaign submits E1, E2 and E3**, with a local
GPU qualification dependency. E4 remains optional and is not included. The qualification
job is **12922953.0**, under workflow controller **12922973.0**; production is released
automatically only after qualification passes.
See the [saved scheduler snapshot](STATUS.md), [qualification submission](qualification/qualification/attempt001/submission.json),
and [workflow receipt](workflow/submission.json). A submitted controller does not mean
its production children are already running. The status snapshot distinguishes these states.

## Cases and scope

All three runs use the unchanged electrostatic PIC solver, a square **512 × 512** grid,
`L=512`, `dx=1`, **256 macroparticles per cell per species**, `dt=0.1`, physical proton/electron
mass ratio, initial `Ti/Te=1`, no particle sorting, no electron thermostat, and
`wdot=1e-8`. Each species has **67,108,864 particles**, or 134,217,728 in total.
These are fresh realizations; none needs an old P1/H3 particle checkpoint.

| Case | Upstream label | Drive E_DP | Seed | Crossing time | End time | Steps | Reference estimate |
|---|---|---:|---:|---:|---:|---:|---:|
| E1_P1_seed1 | P1-s1 | 1e-4 | 1 | 200000 | 400000 | 4,000,000 | 19 A100 GPU-h |
| E2_P1_seed2 | P1-s2 | 1e-4 | 2 | 200000 | 400000 | 4,000,000 | 19 A100 GPU-h |
| E3_H3_seed1 | H3-s1 | 3e-4 | 1 | 189600 | 568800 | 5,688,000 | 27 A100 GPU-h |

The source's floating-point H3 endpoint is retained exactly (`568799.9999999999`).
Total anticipated production work is **about 65 A100 GPU-hours**, excluding queue time,
qualification and checkpoint/transfer overhead. This is a planning estimate from Gab's
runs, not a benchmark of our runtime. All three production jobs can be scheduled independently
after qualification, subject to available GPUs. E4 (`P1-ppc512`, roughly 38 additional hours)
has only a [deferred definition](planning/deferred_E4.json).

The exact definitions are in [cases.json](planning/cases.json), checked against the frozen
driver's case registry. [Source manifest](planning/source.json) records hashes of the solver,
driver, handoff and E0 test. Originals are copied unchanged under [software/reference](software/reference).
The GitHub checkout and other campaigns' prepared inputs are unchanged.

## What E0 established, and what it did not

Gab already ran E0 (job 64160186, approximately 0.47 GPU-h). We rechecked its local,
hash-verified output instead of repeating that simulation. The [control check report](qualification/control_checks.json)
reproduces these ratios to final absorbed work:

| E0 diagnostic | Recomputed value |
|---|---:|
| Old final energy-budget residual | +5.1424% |
| Accumulated numerical heating Q_num | +5.2062% |
| New final residual budget_res | −0.03847% |
| Largest absolute new residual over the run | 0.21576% |
| Largest residual after the heuristic dt² centering correction | 0.006248% |

The decomposition of the old residual into `budget_res`, `Q_num`, and the change in
`U_grid-U_int` closes to **1.32e-15** in the stored units. The original E0 job failed its
original all-times 1e-3 residual criterion. The later final-time and centered checks pass
on that same output; they are not a second successful simulation. See the earlier
[update review](../Updates/99e5f3b/REVIEW.md) and the frozen
[E0 explanation](../../../data/EXTERNAL_ARTIFACTS.md).

This supports the new bookkeeping. It does **not** establish convergence of absorption
with particle number, grid spacing or time step. Numerical heating can alter the plasma
response even when its contribution is identified exactly. We preserve the external-work
definition of `Q_in`; subtracting `Q_num` from it would not repair a modified trajectory.

The E0 repeated-GPU trajectories diverged in a small L=128 box. That demonstrates a
reproducibility limitation, but their scatter is not a measured error bar for L=512.
E1/E2 add two realizations to P1's seed-zero control; E3 adds only one to H3's control.
These are still small samples. Scatter overlapping the fluid/kinetic difference does
not establish that there is no kinetic systematic. E4 or other convergence evidence
would address a different question from seed scatter.

## Local qualification and preservation of the reference

**34/34 bounded CPU checks passed.** They use the serial NumPy particle-pusher port from
Gab's E0 test, on N=8 with four particles per cell per species. The container lacks numba,
so the port runs without JIT; it is explicitly a stand-in, not evidence of CUDA correctness.
For each of the three amplitude/seed combinations, we compare the original driver with
our wrapper and compare uninterrupted evolution with two checkpoints/resumes. Native
particle state, snapshots, the diagnostic table and history agree exactly. Additional
checks cover the energy identity, finite values in all 14 columns, diagnostic time stamps,
rejection of mismatched configurations, and distinct initial random realizations.

Evidence: [checks](qualification/cpu_checks.json), [metrics](qualification/cpu_metrics.json),
[log](../../../data/EXTERNAL_ARTIFACTS.md), [code/configuration receipt](qualification/local_validation.json),
and [test implementation](software/qualify_e.py).

The submitted GPU pilot then performs two separate tasks:

1. Repeat the 34 functional checks using real CuPy/CUDA at N=32 and ppc=32. Independent GPU
   trajectories use a predefined short-test tolerance: maximum absolute difference divided
   by `max(1, max(abs(reference)))` must be at most 1e-10 per array. CPU checks are exact.
   The GPU tolerance is suitable only for these 300-step tests, not long chaotic trajectories.
2. Run a short trajectory at the **actual N=512, ppc=256** production particle count.
   At step 100, save the complete state/history, hash it, and exit with HTCondor checkpoint
   code 85. The scheduler transfers it and relaunches the job. The resumed worker verifies
   the whole-file hash and exactly compares every restored particle array, deposited density
   grid, mean velocity, uniform field and energy accumulator before continuing to step 300.
   The gate also requires the actual transfer/relaunch evidence in the scheduler logs.

The full-size pilot is deliberately short in physical time. Its purpose is GPU memory,
serialization and transport qualification; it is not another resonance-crossing measurement.
Its configuration is [here](planning/qualification_config.json). A failure stops the
workflow before any of the three expensive seed runs is released.

Our [local wrapper](software/run_e.py) calls Gab's frozen `run_case` directly. It preserves
his equations, CUDA kernel, particle loading, forcing, time step, diagnostics, 20 chunk
boundaries and 100 production snapshots. It adds an atomic checkpoint containing the
native particle state, partial histories, configuration hash and cached deposited densities.
The [streaming checkpoint code](software/restart_io.py) avoids buffering the full archive
again while packaging it.

Preserving the deposited densities matters: the upstream loader ordinarily reconstructs
them from particle positions. That can change the floating-point summation order from
the fused particle-push/deposition kernel. We restore the saved grids instead, and bypass
the unnecessary allocation of a fresh particle realization before loading a checkpoint.
All eight particle arrays and the five new energy accumulator/reference values are retained.
Atomic GPU deposition still prevents a guarantee of bitwise-identical long trajectories,
even with an exact state restore. No randomness is generated after loading in these
unsorted, uncooled runs.

## Resources, restart and outputs

Each job requests one A100/H100/H200 GPU with at least 39 GB advertised GPU memory and a
name excluding MIG, two CPUs, **24 GB host RAM and 60 GB scratch disk**. The threshold
admits whole nominal 40 GB A100s. Initial particle loading, native saving, the packaged
restart and final archive all need memory/disk headroom; the full-size pilot checks this
on a real worker. GPU production jobs use the long-job class. P1 compute-time caps are
48 hours each; H3's is 72 hours. A cap produces retained failure evidence, not an accepted
truncated result or an automatic retry.

The eight double-precision particle arrays alone occupy **4,294,967,296 bytes**.
A restart is slightly larger than 4.3 GB; the final archive retains both the restart and
the native final checkpoint, totaling roughly 9 GB per completed run. Both native and
packaged checkpoints are written at the unchanged 20 driver chunk boundaries. Scheduler
checkpoint exit 85 is requested at the first boundary after one hour of execution;
with the reference runtimes, that can mean roughly 1–2 hours between exits. Eviction can
lose work since the last successfully transferred checkpoint.

The runtime uses the same existing Python 3.11 / CUDA 12.8 container and verified
CuPy 13.6.0 bundle as campaign B. Per-attempt manifests record the inputs, container path,
recorded image digest and actual worker software/GPU versions. The image digest comes
from the existing image record; it was not independently recomputed for E. The frozen
vendor archive is verified by SHA-256 before use.

Each returned archive contains the native `.dat`, final `.ckpt.npz`, snapshots, atomic
`restart.npz`, all 14 diagnostic arrays in `result.npz`, `status.json`, provenance and runtime
records. Failure and restore-audit files are retained when present. The compact collector
does not unpack the multi-GB particle files automatically.

The diagnostics are at **pre-step time t^n**, while the final particle state is at the
end of the last step. P1 uses 200,000 rows (every 20 steps), ending near 399998; H3 uses
203,143 rows (every 28 steps), ending near 568797.6. The old P1 control contains 400,000
rows, so direct row-index comparison would be wrong. We follow the current committed
cadence. Completion checks require exact step counts and the expected whole diagnostic
time grid, allowing the reference clock's accumulated floating-point roundoff.

Absorption is calculated from the final **diagnostic** `Q_in/Q_lin`, with
`Q_lin=pi*E_DP**2/(2*wdot)`. The raw checkpoint work accumulator is staggered in time and
has a reference offset; it must not be silently substituted for diagnostic `Q_in`.

## Result review after completion

Historical compact controls are available in [inputs/controls](inputs/controls), with
their [LFS hashes and original run metadata](inputs/controls/manifest.json). Recomputed
seed-zero values are P1 **f=0.603690**, H3 **f=0.504496**, and the contextual cooled H3
control **f=0.454034**. None contains the new energy diagnostics. A final particle checkpoint
cannot reconstruct their missing time-integrated grid work; that limitation does not block
fresh E1–E3 runs. H3-cool is contextual, not a new cooled seed in this batch.

Before scientific acceptance, inspect complete trajectories, finite diagnostics, the
energy decomposition and raw/centered residuals, numerical heating and electron/ion
warming, late-time absorbed power, saturation of cumulative work, and sensitivity of
reported f to the endpoint and diagnostic cadence. The status file reports these quantities
where available and labels numerical completion separately from scientific acceptance.
It does not turn the short E0 centering estimate into a universal convergence guarantee.

Then combine P1 seeds 0/1/2 and H3 seeds 0/1, compare with the appropriately matched fluid
cases in [notebook 05, robustness](../../../data/EXTERNAL_ARTIFACTS.md), and
report the small-sample limitation. Retain the distinction between stochastic scatter,
PIC discretization/heating, heating physics, and genuine fluid/kinetic model differences.
This submission alone does not establish a cosmological constraint or justify reducing
the conservative absorption allowance.

## Operations and file map

- [workflow/batch.dag](../../../data/EXTERNAL_ARTIFACTS.md): qualification dependency and three production nodes.
- [workflow/pre_submission_checks.json](workflow/pre_submission_checks.json): frozen-input,
  registry and failed-pilot gate checks.
- [operations/gate_e.py](operations/gate_e.py): release criteria; writes `qualification/RELEASE.json`
  only after the actual GPU pilot passes.
- [runs](runs): separate case and attempt directories, inputs, submit decks and receipts.
- [operations/collect_e.py](operations/collect_e.py): read queue/history, save logs and collect
  compact products; it does not submit or restart jobs.

Refresh the saved status from the project root with:

```bash
python3 Expensive_Runs/E/operations/collect_e.py
```

Submit descriptions and live scheduler logs are under
`/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/E`; large inputs/products and the
review record live here on staging. Submission receipts guard against duplicate launches.
No automatic scientific acceptance, E4 submission or failure retry is configured.
