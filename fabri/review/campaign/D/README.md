# D: heated-solver convergence before the high-heating FIRAS tests

**January 2 update:** the full H100-family two-seed dt0.5/dt0.25 matrix completed. Mean f rises from 0.711258 to 0.845866 (+18.93%) despite all wave budgets passing 0.1%. Strided snapshots flag lowest-mode density concentration; they cannot certify full E-field spatial resolution. **No new D production is released.** Thermal/coefficient-update and spatial diagnostics need a controlled design before more full runs or shifted calibration. See the [January 2 audit](../Progress_Reviews/2027-01-02/REVIEW.md).

**Latest audit and launch — January 1, 2027:** D3 dt=0.5 completed with f=0.750245 and 0.098145% wave-budget error: the budget passes narrowly but f changes -13.15%. New jobs **12944099.0–12944101.0** complete a dt0.5/0.25, seed0/1 matrix on full H100-family GPUs. Shifted cases remain deferred. See [the audit](../Progress_Reviews/2027-01-01/REVIEW.md) and [new round](../Followups/2027-01-01_progression/README.md). Earlier entries are historical.

**Latest evening review, December 31 (America/Cordoba):** The dt=1 D3 twin completed with f=0.863887 and a 0.2024% wave-budget error, still above target. A fresh dt=0.5 refinement is submitted as **12943402.0**. Bounded accounting tests qualify earlier interpretations of small heat closure. Shifted runs and large D1 refinement remain deferred. See [the evaluation](../Progress_Reviews/2026-12-31_evening/REVIEW.md) and [new follow-ups](../Followups/2026-12-31_ensemble/README.md). Earlier entries below are historical.

**Latest launch — December 31, 2026:** The matched D3 dt=1 refinement is now submitted as **12939024.0**, with the inherited ion stability guard and actual-grid GPU/native-restart gate. Shifted cases remain deferred. See [the accuracy tranche](../Followups/2026-12-31_accuracy/README.md) and [its saved status](../Followups/2026-12-31_accuracy/STATUS.md). Earlier assessments below are historical.

**Latest assessment — December 31, 2026 (America/Cordoba):** All three D0 tests and both twins completed. D1 dt=1 is stable but has 0.616% wave-budget error; D3 dt=2 has 0.452%. Recommend the cheaper D3 dt=1 test before expensive D1 refinement or shifted runs. See [the final-batch review](../Progress_Reviews/2026-12-31/REVIEW.md). Earlier entries below are historical.

**Latest progress update: December 30, 2026, around 12:30 UTC.** The three D0 tests passed in their cooler regime. D1 12923288.0 failed after its saved temperature crossed the dt=2 explicit-ion stability boundary; its last valid budget error is 0.6294%. It is archived/removed and replaced by fresh dt=1 job 12930249.0 with stronger hot-mode checks and a temperature guard. D3 twin 12923289.0 remains queued. Shifted cases await accepted twin heating.

See [the current review and held-job diagnosis](../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) and [the new recovery/check batch](../Followups/2026-12-30_0915/README.md). The sections below document the original launch.

Authorized December 29, 2026 (America/Chicago), against clean upstream commit
`99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`.
The frozen [run plan, section D](../../../data/EXTERNAL_ARTIFACTS.md) requires
heated-solver convergence **before D1**, followed by unshifted twins whose measured
heating determines the shifted cases. This launch implements the first step.

## Submitted scope and status

Controller **12922915.0** is submitted; GPU qualification **12922914.0** gates its
three D0 convergence jobs. The
[controller receipt](workflow/submission.json), [saved scheduler observation](STATUS.md),
[prepared workflow](../../../data/EXTERNAL_ARTIFACTS.md) and [preparation checks](workflow/pre_submission_checks.json)
record the launch. Once the pilot passes, `qualification/RELEASE.json` records its evidence.

All three science cases use the original `run_zakharov.py` driver: 2D, N=768,
L=1536, E_DP=3e-4, wdot=1e-8, t_cross=189600, intended T_end=568800, seed 0,
Ws0=1e-12, heat capacity C=0.025, relaxation rate 2e-4 and rel_shift=0.0017081.
Other defaults are unchanged, including Ti/Te=1 and the reference dissipation.

| Local case | Upstream case | dt | theta_tol | Purpose |
|---|---|---:|---:|---|
| D0_Zrel10_baseline | Zrel, R=10 member | 2 | 1e-4 | Baseline under the local software/runtime |
| D0_Zrel10_dt1 | Zrel-conv, tag dt1 | 1 | 1e-4 | Timestep refinement |
| D0_Zrel10_ttol1e-5 | Zrel-conv, theta_tol override | 2 | 1e-5 | Thermal-coefficient refresh refinement |

The two refinements are explicitly requested by the handoff. The additional baseline
is useful because a comparison only against Gab's historical trajectory would mix
numerical-setting changes with different software, GPU and restart histories. The
local baseline uses an existing upstream case, not a new physical configuration.
It does not guarantee identical chaotic trajectories across different GPU models.

The handoff assigns about one A100 GPU-hour to each refinement; the historical baseline
is recorded as 1.021 hours. Thus approximately **3 A100 GPU-hours is the nominal sum**;
**3–4 hours is a practical planning estimate**, since dt=1 doubles the step count and
tighter refreshes add work. These are not local benchmarks. Qualification, queues,
transfers and device assignment add elapsed time.

The D1 and D3 twins are recorded in [deferred_twins.json](planning/deferred_twins.json)
but are **not submitted**. Neither are D2, D2 seed 1 or shifted D3. This workflow has no
nodes that can launch them automatically.

## Implementation and preservation of the reference

[planning/cases.json](planning/cases.json) was extracted directly from the committed
CASES expression. [planning/source.json](planning/source.json) records hashes of the
unchanged frozen [solver](software/reference/python/zakharov.py) and
[driver](software/reference/python/run_zakharov.py).

[run_d.py](software/run_d.py) invokes the original `run_case` function. A small subclass
captures the instantiated heated model and restores saved coefficient caches after
the normal loader; it does not override the stepping, heating or wave equations.
The partial-history save is intercepted after the matching native field checkpoint.
One atomic `restart.npz` combines fields, temperature, cooling/work/loss ledgers, full
diagnostics and snapshots, configuration hash, elapsed time and operator-cache state.

The [thermal cache helpers](software/thermal_restart.py) reuse L1's CPU-tested policy:
save the actual coefficient arrays, last refresh temperature and integrating factors.
Rebuilding at the instantaneous checkpoint temperature would change the reference's
refresh schedule. Preserving the arrays avoids that change. D has a single sweep,
so L1's special stage-switch control-flow handling is not needed here.

The wrapper retains **all heated diagnostics**, including theta and Q_cool, and adds
the full heat-residual series

`C*(theta-1) + Q_cool - Q_loss`.

It does not force that residual to zero. Temperature uses explicit Euler while the
loss ledger uses trapezoidal integration, so a small discrepancy is expected and
must be assessed under refinement. Cooling cannot be omitted for these runs.

Reference output cadence is unchanged: fifty 11376-unit chunks, diagnostics every
ten steps plus each chunk endpoint, and 200 strided field snapshots at N=256.
The final tables have 28450 rows at dt=2 and 56900 at dt=1. The upstream expression
for T_end evaluates to 568799.9999999999, while integer stepping reaches 568800.
The wrapper preserves those values and permits only 1e-8 absolute endpoint roundoff;
it does not change the physical window or silently truncate a step.

Approximately every thirty wall-clock minutes, at a native checkpoint boundary,
the worker exits 85 for HTCondor checkpoint transfer/relaunch. An eviction can lose
work since the last successful transfer. Caps are four compute hours for baseline
and tolerance refinement, eight for dt=1, checked at chunk boundaries. A cap retains
the state and records failure; it is not a completed result. Extending a window or
changing numerical settings requires a separately recorded configuration/restart
migration, not editing a submitted attempt in place.

## Qualification

[CPU results](qualification/cpu_checks.json): **31/31 passed**. Bounded tests cover all
three numerical settings, original-driver tables/fields/snapshots, twice-interrupted
versus uninterrupted histories and caches, configuration mismatch rejection, active
heating and cooling, and the floating-point endpoint convention. They explicitly
exercise a checkpoint at which theta differs from the last refresh temperature.
The [source/test receipt](qualification/local_validation.json) binds the frozen inputs
to the passing adapter tests.

GPU qualification repeats those comparisons at the actual N=768 grid and then forces
one real HTCondor restart. Its returned fields, table and snapshots must equal a fresh
uninterrupted reference; completed transfers and resume evidence are also required.
Every science input archive, executable and submit deck is checked before release.
Failures or holds block the science jobs.

Qualification shortens the sweep to 1200, uses three short chunks/six snapshots and
increases seed noise to 1e-3 to exercise thermal evolution promptly. These are
qualification-only overrides. **Passing these tests establishes functional fidelity,
not convergence of the long physical trajectories or the later hotter twins.**

## Historical controls and findings

Five complete compact histories were copied from our materialized December 29 review
snapshot after full SHA-256 and size verification against the current LFS pointers:
[manifest](inputs/controls/manifest.json), [recomputed summary](inputs/controls/summary.json),
[check script](qualification/check_controls.py). All have ordered histories ending
at t=568800. No external field checkpoint is required for the new runs.

Notebook 09 defines its common unheated normalization as the mean of `Zheat-ref` and
`Zheat-ref-s1`, not the heated `Zheat-C10` run. Recomputed values:

| Historical control | f=Q_in/Q_lin | Final abs(budget_err)/abs(Q_in) | Peak theta |
|---|---:|---:|---:|
| Zrel-10 | 0.08346485 | 3.1023e-4 | 4.6275 |
| Zheat-C10 | 0.76767548 | 3.7612e-3 | 34.2254 |
| Zheat-C10-s1 | 0.79036355 | 5.1711e-3 | 29.7922 |
| Zheat-ref | 0.57518504 | 6.4853e-4 | 1, fixed temperature |
| Zheat-ref-s1 | 0.56969718 | 6.4148e-4 | 1, fixed temperature |

Thus common f_ref=0.5724411106 and historical Zrel-10 gives
**f/f_ref=0.1458051317**, reproducing the notebook's quoted 0.146.

Two qualifications matter for the later high-heating runs:

- The shifted baseline meets the handoff's final 1e-3 wave-budget target, but the two
  unshifted C10 histories do not: their residuals are 0.38% and 0.52%. Their heat closure
  is much tighter. Closing the temperature/cooling ledger therefore does not establish
  a sufficiently accurate wave-energy deposit.
- The handoff's provisional hot-box estimate assumes peak theta approximately 1.4 D.
  The archived unshifted C10 peaks are about 30–34 at nominal mean heating D about 7.2.
  That simple peak/mean relation is not demonstrated by these controls. Transient
  peaks alone do not determine a sufficient box either; inspect actual thermal
  histories, spectra and convergence before certifying the large D1 grid.

These observations do not invalidate the useful D0 convergence experiment. They limit
what passing its relatively cool shifted test can establish about much hotter twins.

## Review required before the twins and shifted runs

For each refinement, report `abs(f_variant/f_local_baseline - 1)`, with the baseline
as denominator, alongside both raw f values and f/f_ref. The fixed common f_ref cancels
from the relative change. Gab's initial criterion is **below 3% for both refinements**.
Also compare the local baseline with its historical counterpart separately. Do not
silently replace the baseline or change the denominator to make a threshold pass.

Inspect the full wave/heat residual histories, temperature maxima and signed work.
Check completion of the deposit using late power and Q_in plateau behavior; a job's
successful exit is not scientific acceptance. One realization per setting cannot
separate all chaotic realization sensitivity from systematic discretization error.
If a comparison fails, further refinement or realization checks may be needed;
choosing the finer of two settings alone does not prove convergence. Passing separate
dt and theta_tol tests also does not test their simultaneous refinement.

Then choose the numerical settings and qualify the larger grids/memory costs:

| Later case | Current upstream proposal | Dependency |
|---|---|---|
| D1 unshifted twin | C=0.0027, N=3584, L=7168; target D about 68 | D0 review; resource and provisional-grid qualification |
| D3 unshifted twin | C=0.012, N=1536, L=3072; target D about 15 | D0 review; larger-grid qualification |
| D2 and seed 1 | D1 settings, rel_shift=33.3*zeta0/D_D1 | Measured, accepted D1 twin |
| Shifted D3 | D3 twin settings, rel_shift=16.7*zeta0/D_D3 | Measured, accepted D3 twin |

The targets are the updated per-curve FIRAS values, not the superseded common D≈43.
Keep the total shift/linewidth distinct from the shift coefficient per unit theta.
For calibration, notebook 09 measures D from
`Q_cool(end)/(C*relax_rate*t_window)`, where
`t_window=prerecomb_estimates.WINDOW*zeta_Zh/wdot`, WINDOW=2.4 and zeta_Zh is its
chosen unheated measured linewidth. It is not simply the final or peak temperature;
do not substitute the rounded `0.2330*f/C` estimate without checking the work/loss
balance and the adopted window. Later scalar calibration points do not validate an
entire D/shift rectangle or complete a spectral-distortion observable calculation.

Physical limitations remain fixed Ti/Te, an artificial relaxation rate and reduced
heat capacity used to fit heating into a tractable crossing. Those qualifications
survive numerical convergence and should accompany any eventual constraint estimate.

## Operations and outputs

Each attempt has immutable inputs/configuration/hashes, submit description and receipt
under `runs/<case>/attempt001/`. Returned `results_<cluster>_<process>.tar` preserves
the original `.dat`, snapshots and final checkpoint under `native/`, full-precision
`result.npz`, combined restart, runtime details and numerical/scientific status.
The collector copies compact products and logs; the full archive remains available.

The runtime is B's isolated CuPy 13.6.0/fastrlock 0.8.3 bundle at
`../B/software/vendor_bundle.tar.gz`, with the Python 3.11 container
`/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif`.
The bundle is hashed in each job; the recorded image hash comes from its existing
sidecar. Actual library/CUDA/device versions are saved. Each D0 job requests one
A100/H100/H200 GPU (MIG allowed), at least 8 GiB advertised GPU memory, two CPUs,
6 GiB host RAM and 20 GiB disk. This qualifies N=768, not the deferred N=3584 grid.
Recorded CuPy pool reservations are not a measurement of all peak GPU memory use.

Home job logs/controller files are in
`/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/D/`.
Refresh the saved status and collect returned compact products with:

```sh
python Expensive_Runs/D/operations/collect_d.py
```

The collector does not alter jobs. Status records are saved observations, not continuous
monitoring. The GitHub checkout and the existing A/B/L1 job inputs remain unchanged.
