# L1: initial self-limited-heating pilots and matched temperature-ratio controls

**January 2 update:** A10 seeds 0/1 completed with c=1.878391/1.874272. Their mean falls 13.60% from the four-seed A3.3 mean, mainly through the wing. Core c near 1.8 is imposed by the stage endpoint. The exploratory A30 pair at dt0.25 is submitted as **12956104.0 / 12956106.0**; precision and physical-asymptote claims remain unaccepted. See the [audit](../Progress_Reviews/2027-01-02/REVIEW.md) and [new batch](../Followups/2027-01-02_l1_A30/README.md).

**Latest audit and launch — January 1, 2027:** The four-seed c/Q mean shifts are -0.313%/-1.339%; uncertainty still precludes claiming 3% equivalence. Only an exploratory A_eff=10 pair at dt=0.25 (seeds0/1) is released, as **12944102.0/12944103.0**. Higher rungs and final calibration remain deferred. See [the audit](../Progress_Reviews/2027-01-01/REVIEW.md) and [new round](../Followups/2027-01-01_progression/README.md). Earlier entries are historical.

**Latest evening review, December 31 (America/Cordoba):** Both dt=0.25 seeds completed, giving c=2.22022 and 2.06608. The mean shifts -4.28% from dt=0.5. Four matched new-seed runs at dt=0.5/0.25 (seeds 2/3) are submitted as **12943403.0–12943406.0**; no further timestep halving or slow ladder is released. See [the evaluation](../Progress_Reviews/2026-12-31_evening/REVIEW.md) and [new follow-ups](../Followups/2026-12-31_ensemble/README.md). Earlier entries below are historical.

**Latest launch — December 31, 2026:** The paired dt=0.25 pilot checks are now submitted as **12939025.0** (seed 0) and **12939026.0** (seed 1). They preserve the existing stage settings and gate the slower ladder. See [the accuracy tranche](../Followups/2026-12-31_accuracy/README.md) and [its saved status](../Followups/2026-12-31_accuracy/STATUS.md). Earlier assessments below are historical.

**Latest assessment — December 31, 2026 (America/Cordoba):** All ten trajectories are complete. The dt=0.5 seeds give c=2.23284/2.24500; the two-seed mean remains 3.68% above dt=1. Recommend a dt=0.25 seed pair before the slow ladder. See [the final-batch review](../Progress_Reviews/2026-12-31/REVIEW.md). Earlier entries below are historical.

**Latest progress update: December 30, 2026, around 12:30 UTC.** Nine trajectories are complete (five initial and four refinements). Budgets improve strongly, but seed-zero dt=1 to 0.5 changes c by 7.56% and Q by 6.72%, with nonmonotonic timestep response. New dt=0.5 seed 1 job 12930250.0 completes the pairing. Both fixed Ti/Te controls now pass the budget target at dt=1 but their averages remain window-sensitive. The slow ladder remains deferred.

See [the current review and held-job diagnosis](../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) and [the new recovery/check batch](../Followups/2026-12-30_0915/README.md). The sections below document the original launch.

Prepared and authorized December 29, 2026 (America/Chicago), from clean upstream commit
`99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. The handoff is preserved in
[RUN_PLAN.md, section L1](../../../data/EXTERNAL_ARTIFACTS.md).

## Launch status and scope

The GPU qualification job is **12922905.0**, and controller **12922907.0** is submitted.
The workflow releases five
initial science jobs only after its bounded GPU comparisons and actual scheduler
checkpoint/relaunch pass. See the [controller receipt](workflow/submission.json),
[saved scheduler observation](STATUS.md), [preparation checks](workflow/pre_submission_checks.json)
and, once qualification succeeds, `qualification/RELEASE.json`.

This is the initial L1 tranche, not the entire 21–41 GPU-hour L1 program. The
`A_eff=10,30` ladder, optional `A_eff=100`, and the larger-box strongly heated case
are **not submitted**. They require the initial physical pilot/convergence review.
No automatic rule in this workflow can release them.

All five cases use 2D, `N=256`, `L=512`, `E_DP=3e-4`, reference dissipation and freshly
seeded plasma (`Ws0=1e-12`). Times are in inverse plasma-frequency units.

| Case | Parameters | Purpose | Handoff estimate, A100 GPU-h |
|---|---|---|---:|
| L1_0_A3.3_dt2_seed0 | A_eff=3.3, dtheta=0.03, dt=2, seed 0 | Reference three-stage physical pilot | 0.3 |
| L1_0_A3.3_dt1_seed0 | Same, dt=1 | Timestep comparison at the same seed | 0.6 |
| L1_0_A3.3_dt2_seed1 | Same, dt=2, seed 1 | Initial seed sensitivity | 0.3 |
| L1_5_TiTe0.5_seed0 | Fixed resonance, Ti/Te=0.5, dt=2, T_end=30000 | Planned temperature-ratio control | 0.3 |
| L1_5_TiTe1_seed0 | Identical fixed run, Ti/Te=1 | Added matched comparison | ~0.3, inferred from equal work |

Total anticipated initial work: **about 1.8 A100 GPU-hours**, plus qualification,
checkpoint/transfer overhead and queues. This is an upstream estimate, not a local
throughput measurement. MIG partitions and other allowed devices may take longer.

The additional Ti/Te=1 control resolves a concrete comparison problem: the handoff's
`Z3d-2d-fixed` has **L=768**, while L1-5 has **L=512**; `Zh` is a sweep, not a fixed
hold. No existing 2D fixed-resonance table at this drive and the matched N/L was found.
The new control changes only Ti/Te relative to L1-5 and runs the original `run_case`
function. It is explicitly identified as a local control, not an upstream registry case.
The original comparisons remain available as context.

## Reference implementation and restart adaptation

[planning/cases.json](planning/cases.json) contains the exact configurations.
[planning/source.json](planning/source.json) identifies the unchanged frozen
[solver](software/reference/python/zakharov.py),
[staged driver](software/reference/review/run_self_limited.py) and
[fixed-run driver](software/reference/python/run_zakharov.py).

For the three staged pilots, the driver retains its physical parameters, heating,
three-stage phase, stage decisions and cadence:

1. Approach from −1.5 to −0.3 linewidths at bare rate 1e-8, heating on and shift off.
   The first switch is at t=151680 for both timesteps.
2. Hold the bare detuning; enable the thermal shift relative to the switch temperature.
   The stage ends at effective detuning +1.5 linewidths, or on the original stall,
   quiet or cap criterion.
3. Resume the bare sweep until effective detuning reaches +3 linewidths.

The reference linewidth is 1.264e-3, heat capacity about 35.7, shift coefficient about
0.1053, temperature-refresh tolerance 1e-5, and relaxation rate zero. The self-sweep
rate is **kappa times P_loss**, as implemented in the solver. Replacing P_loss with
P_in requires negligible change in stored wave energy.

Stage decisions occur every 500 simulation-time units, with the exact first-switch
time respected. Diagnostics are every ten steps (20 or 10 time units), with a final
row at each chunk endpoint. Reference checkpoints occur every 50000 time units and
at both switches. No field snapshots are added to the staged reference driver;
the full diagnostic histories and final field state are retained.

The adapter [run_staged.py](software/run_staged.py) executes the frozen driver's
original setup, evolution and output blocks. Its checkpoint hook combines the matching
native state and partial history into atomic `restart.npz`, with configuration hash,
elapsed time and additional restart state:

- Actual temperature-dependent coefficient arrays, their last refresh temperature,
  and the integrating-factor cache. The upstream loader normally rebuilds at the
  checkpoint temperature, which need not equal the last refresh temperature.
- The control-flow position at a switch checkpoint. The uninterrupted driver advances
  one chunk after writing that checkpoint. A resume must complete that same advance
  before reconsidering stage transitions.

These additions preserve uninterrupted reference evolution; they do not change the
heating or stage criteria. They passed exact comparisons on the tested CPU paths.
GPU equivalence is an enforced launch prerequisite, not assumed from CPU results.
Equivalence on a tested device does not promise identical chaotic trajectories across
different GPU hardware or library versions after an eviction.

The adapter [run_fixed.py](software/run_fixed.py) invokes the original fixed-run
`run_case` directly. The Ti/Te=0.5 case matches the upstream registry, including its
default seed; the Ti/Te=1 control is explicitly validated against the same settings.
The original fixed cadence gives three 10000-unit chunks, 1500 diagnostic rows and
198 snapshots (the 150-unit snapshot interval restarts within each native chunk).
There is no Landau–Zener Q_lin or crossing fraction for these zero-sweep-rate runs.

Both adapters request native HTCondor checkpoint/relaunch approximately every 30
wall-clock minutes, at the next reference checkpoint. Atomic restart combines fields
and history so a torn native pair cannot be transferred. An eviction may lose work
since the last successful transfer. Native state is retained on errors or time caps.
Compute caps are two hours for each dt=2 staged pilot, four hours for dt=1, and one
hour per fixed hold, enforced at reference checkpoint boundaries. These caps are
operational protections; capped trajectories are not complete physical results.

## Qualification evidence and limitations

- [Bounded CPU results](qualification/cpu_checks.json): **46/46 passed**. Tests compare
  the original driver and adapter, then uninterrupted and repeatedly resumed fields,
  histories and operator caches at both stage switches and inside stage 2. They cover
  dt=1/2, quiet/cap/reached outcomes, phase continuity, the stall helper, configuration
  mismatch rejection, both fixed controls and their snapshots.
- [Longer small-grid check](qualification/ignited_checks.json): **8/8 passed**. It uses
  Gab's N=32, L=128 shortened smoke-test schedule with the original noise and heating
  coefficients. Full results and fields match the original driver exactly, including
  three interrupted segments.
- [Local source/test receipt](qualification/local_validation.json) binds passing tests
  to the submitted adapters and worker. The workflow also verifies every prepared
  input, executable and submit-description hash before release.
- GPU qualification uses N=256 and the same container/vendor bundle as production.
  It repeats the bounded checks, then forces a real scheduler checkpoint in stage 2.
  Returned results must equal an uninterrupted reference execution; transfer and
  relaunch evidence must also be present. A failed or held pilot blocks all five jobs.

The bounded tests intentionally shorten schedules and increase initial noise/change
heat capacity; one also lowers the stage-2 endpoint to exercise an immediate transition.
These are explicitly qualification-only. The longer test keeps Gab's small-grid smoke
parameters. **Neither supplies a physical estimate of c for the production grid.**

In particular, the longer test is quiet at its first switch (Ws about 2.2e-13), ignites
later, and overshoots the stage-2 target substantially within one chunk. The adapter
reproduces that behavior and flags its preparation as scientifically unqualified.
The test therefore verifies restart and failure classification, not the production
assumption that the approach is turbulent. The full-size physical pilots must check
that assumption and their own chunk overshoot.

Development logs are retained. The initial parser check failed before evolution; a
stage-switch test exposed the missing resume control-flow position; both were corrected
before submission. An initial longer-test assertion incorrectly expected turbulence
already at the switch; the final check instead verifies the observed late ignition
and rejection of the quiet preparation. The reference trajectory was not altered.

## What to assess before the slower ladder

1. Require finite, ordered histories, complete joins and the intended stage sequence.
   Inspect Ws at the first switch, stage-2 end reason and overshoot. A `quiet`/`cap`
   ending or a quiet initial switch is not an accepted turbulent slide even if the
   program exits successfully.
2. Compare **c_core+c_wing**, and final Q_in, between seed 0 at dt=2 and dt=1. Gab's
   initial criterion is a change below 3%; report the denominator and both values.
   If it fails, investigate/refine before selecting the ladder timestep. A single
   pair does not prove convergence, and passing it does not test every refresh tolerance.
3. Compare the dt=2 seeds without treating two realizations as a precise uncertainty
   distribution. Check the pilot expectation c_total approximately 1.9–2.1 against
   matched observables from the R=30 histories. A discrepancy requires design review
   before L1-1, not automatic parameter tuning to the expected value.
4. Assess wave-energy residuals against the 1e-3 reference target and show the full
   residual history. Compute heat closure as C(theta−1)+Q_cool−Q_loss. Here relaxation
   is zero, but Euler temperature stepping and trapezoidal loss integration still
   differ; the handoff's 1e-6 target is not guaranteed by construction. Use the dt
   comparison to assess this error rather than silently imposing equality.
5. Examine signed P_in and Q_in through the wing; the endpoint is not proof of a
   completed deposit. Check late power/plateau and any remaining stored wave energy.
   Assess the 500-unit stage decision interval if its overshoot affects c materially.
6. For fixed controls, assess stationarity and late-time P_in and linewidth using the
   same estimator/window for both. These are continuously driven holds, so power is
   not expected to vanish. If the linewidth changes by more than 10%, the handoff
   calls for considering a separate detuning scan, not inferring the full profile
   from one fixed point.

The approach deposit is excluded from reported c, and the wing includes a forced
bare sweep. Neither fact alone establishes a conservative cosmological bound: the
preparation also changes the state. Compare compatible windows; c_core alone is capped
near 1.8 plus chunk overshoot and cannot be compared directly with the untruncated
quasi-static total near 2.5. The effective adiabaticity is a target derived from a
profile estimate, so also inspect the measured kappa*P_loss evolution.

The later strongly heated run still assumes fixed Ti/Te. These two fixed-temperature
controls test sensitivity but do not implement separately evolving electron/ion
temperatures. The eventual conversion to a Lyman-alpha constraint remains conditional
on that physical model and the observational pipeline. This launch does not certify
the handoff's bound or resolve the previous conceptual critiques.

## Files and operations

Each case/attempt has a frozen input archive, configuration, source/runtime hashes,
submit deck and receipt under `runs/<case>/attempt001/`; qualification has its own
attempt directory. Returned `results_<cluster>_<process>.tar` contains the full result,
native products, restart, runtime, numerical/scientific status and failure evidence
when applicable. `status.json` deliberately distinguishes numerical completion from
scientific acceptance. Small products/logs are copied by the collector; full archives
remain available for later analysis.

[inputs/controls/manifest.json](inputs/controls/manifest.json) records four historical
context products copied from our materialized review snapshot after complete SHA-256
and size verification against current LFS pointers: both acc_Zh_R30 seeds, Zh, and the
unmatched-box fixed control. The simulation jobs start from fresh noise and need no
external field checkpoint.

Runtime: the existing B campaign's isolated CuPy 13.6.0/fastrlock 0.8.3 bundle,
`../B/software/vendor_bundle.tar.gz`, and Python 3.11 container at
`/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif`.
The vendor archive hash is checked in every worker; the recorded image hash is from
its existing sidecar. Actual device, CUDA driver/runtime and library versions are
recorded in each job. Requests: one A100/H100/H200 GPU (MIG allowed), at least 4 GiB
advertised GPU memory, two CPUs, 4 GiB host RAM and 20 GiB disk.

Home-directory job logs/controller files are under
`/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/L1/`.
Refresh the saved status and collect returned compact products with:

```sh
python Expensive_Runs/L1/operations/collect_l1.py
```

The collector does not alter jobs. Status files are saved observations, not a promise
of continuous monitoring. The GitHub checkout and the A/B job inputs are unchanged.
