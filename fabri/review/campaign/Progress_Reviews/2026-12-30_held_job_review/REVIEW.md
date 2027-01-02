# Job review, held D1 diagnosis, and recovery — December 30, 2026

Reviewed around **12:30 UTC (06:30 America/Chicago)**. This is a saved assessment, not continuous monitoring. It supersedes the status, but preserves the evidence, of the [earlier December 30 review](../2026-12-30/REVIEW.md).

**25 science trajectories have finished. Three E jobs are running; four follow-ups are queued after this review. The failed D1 job was diagnosed, archived and replaced. No campaign job remains held in the saved final snapshot.** Qualification jobs and DAG controllers are excluded from these counts. A completed job is not automatically an accepted scientific calibration.

## Status and actions

| Group | Completed science trajectories | Current action/status |
|---|---:|---|
| A | 5/5 initial cases | Both slow ZA40 seeds have now finished; all three smooth-start controls were already complete. |
| B | 8/8 initial holds | The last hold, x=-0.92, finished. Existing x=+1, dt=1 refinement **12923294.0** remains queued. |
| L1 | 5 initial + 4 follow-ups | All returned normally. New dt=0.5, seed 1 check **12930250.0** submitted to complete the timestep/seed pairing. |
| D | 3 D0 convergence cases | D1 **12923288.0** failed numerically and was removed after replacement **12930249.0** was confirmed queued. D3 unshifted twin **12923289.0** remains queued. |
| E | 0 new production cases | **12923158.0, 12923159.0, 12923160.0** are all running. E0 was already done upstream. |

Queue analysis of the two older idle jobs found compatible GPU classes but no currently willing slots. They have not started and show no transfer/submission failure. Resubmitting them would create duplication without resolving availability. Their requests are unchanged.

Records: [queue before](../../../../data/EXTERNAL_ARTIFACTS.md), [final queue](../../../../data/EXTERNAL_ARTIFACTS.md), [final status summary](../../../../data/EXTERNAL_ARTIFACTS.md), [old follow-up status](../../Followups/2026-12-30/STATUS.md), [new submissions and implementation](../../Followups/2026-12-30_0915/README.md), and each family's `STATUS.md`. The final check around 12:33 UTC confirms three running and four idle science jobs, with none held. An unrelated running job in the all-user queue snapshot was left untouched.

## D1: a numerical failure requiring a fresh finer-step run

### What failed

Job **12923288.0**, `D1_unshifted_twin`, passed the actual GPU reference/native-checkpoint preflight and entered production. Its error was:

```text
FloatingPointError: non-finite energy at t = 234320.000/omega_p; reduce dt (= 2.0)
```

HTCondor held it because the worker returned exit code 1. This was not a GPU-memory, host-memory or file-transfer hold. The last complete atomic checkpoint is at **t=227520**, with **theta=296.2055**; its saved history had already reached **theta=372.9745**. The final checkpoint has `|budget_err|/|Q_in| = 0.0062940`, or **0.6294%**, above the **0.1%** target. Its earlier successful production restart and the failed time are separate events.

The full 2.1 GB result archive, returned exception, configuration, GPU preflight, native state and atomic restart remain in the [original attempt](../../Followups/2026-12-30/runs/D1_unshifted_twin/attempt001). The [saved scheduler ad](held_D1_before_removal.json), [checkpoint inspection](D1_checkpoint_inspection.json) and [compact partial history](../../../../data/failures/D1_partial_history.npz) preserve the diagnosis. The JSON inspection records an unset integrating-factor cache as NaN; that sentinel is distinct from the later non-finite physical energy.

### Why dt=2 is unsafe at the observed temperature

The unchanged [heated solver](../../Followups/2026-12-30_0915/software/D/reference/python/zakharov.py) advances the ion pair explicitly with RK4. At fixed temperature, its homogeneous Fourier-mode equations are

```text
nu_dot = u
u_dot  = -2 nu_s omega_s u - omega_s^2 nu
omega_s^2 = mu (1 + 3 Ti/Te) theta k^2 .
```

The electric integrating factor does not remove this ion timestep restriction. With `nu_s=0.5`, the eigenvalues are `omega_s(-0.5 ± i sqrt(3)/2)`. Applying the actual RK4 polynomial gives a stability boundary at `dt omega_s = 2.62254249` along this ray. On D1's exact retained Fourier grid, `N=3584`, `L=7168`, the largest retained index in each direction is 1194. This gives:

| dt | Frozen-temperature linear ion stability limit in theta |
|---:|---:|
| 2 | 360.2728 |
| 1 | 1441.0912 |
| 0.5 | 5764.3649 |

The old saved history first exceeds the dt=2 limit at **t=210988**. At its saved peak, the highest retained mode is amplified by **1.05713 per step**, whereas dt=1 gives **0.54441**. A test of the **actual unchanged solver**, with a small grid chosen to have exactly the same maximum retained wavenumber, reproduces the RK4 prediction to better than `1e-14` relative error over twelve steps. At theta=400, the same mode grows by a factor **8.1253** over twelve dt=2 steps and decays by a factor **0.0005911** at dt=1. See [reproducer](../../Followups/2026-12-30_0915/software/check_ion_stability.py) and [numerical evidence](../../Followups/2026-12-30_0915/qualification/ion_stability.json).

**Confidence is high that a real timestep instability is present.** This establishes an unsafe linear mode in the actual update, rather than proving the entire causal history of the eventual nonlinear overflow. The temperature peaks from the failed run must not be interpreted as converged physical heating.

The earlier D0 tests remain valid for their tested regime: their peak temperatures were only **4.62–4.78**. Passing them did not establish stability of the much hotter D1 twin. The previous D1 theta=100 resource probe also did not test the observed regime or explicitly excite the highest retained ion mode. This is a concrete limitation of that qualification, now addressed in the replacement.

### Recovery implemented

**12930249.0** starts D1 again from its original quiet initial conditions and seed 0 with **dt=1**. It preserves `N=3584`, `L=7168`, `C=0.0027`, relaxation `2e-4`, the drive, crossing window, zero shift and `theta_tol=1e-4`. A distinct `dt1` output tag prevents confusion with the failed run. The reference driver chooses its normal diagnostic cadence for the new timestep.

The failed prefix is **not spliced** into the new trajectory: its energy budget already fails and it has crossed the instability boundary. In addition to the normal full-grid reference and real scheduler checkpoint/relaunch comparison, the replacement must pass a **theta=400 full-grid resource test and an explicit highest-retained-ion-mode GPU test** before production. A local wrapper checks the scalar and cached-operator temperatures every step and stops at **80% of the new linear limit**, theta approximately **1152.9**. It does not change the equations or adapt dt silently. The last complete checkpoint is retained on failure.

Eleven CPU reference/restart checks across the two new jobs and fifteen ion-mode/guard checks passed. The source-bound validation, frozen input hashes, dry-run decks and receipts are under [the new batch](../../Followups/2026-12-30_0915/README.md). The original solver and drivers are byte-identical to the earlier frozen references; Gab's checkout remains clean at `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`.

This is a **justified recovery setting, not a convergence certificate**. Its energy budget, endpoint completion, timestep sensitivity and low-k spectral pile-up must still be reviewed. The high-temperature excursion also warns against treating the provisional box-size estimate as established. D3's unchanged queued twin has a different, larger heat capacity; its stability and budget will be assessed on its own returned temperatures. D2, D2-s1 and shifted D3 remain deferred until usable twin measurements exist.

## A: slow-sweep seeds now support a reproducible result near 0.576

| ZA40 seed | f = Q_in/Q_lin | Final relative wave-budget error |
|---:|---:|---:|
| 0, historical Gab control | 0.5726395 | Historical control; separate runtime |
| 1, new | 0.5806216 | 0.06065% |
| 2, new | 0.5737854 | 0.06067% |

Both new jobs reach `t=2e7`; their final-tenth work ranges are only **0.0509% and 0.0263%** of final work. Including the historical seed-zero control gives **mean f=0.5756822**, sample standard deviation **0.0043159**. This is useful seed reproducibility at the tested discretization and supports the previous approximate slow-sweep value. Three seeds do not determine all systematic errors, and the historical control used a different runtime.

The faster smooth-start comparison remains as previously reviewed: the paired mean shift is **+0.021415**, with sign-changing individual shifts and sample standard deviation **0.062284**. Individual magnitudes exceed 0.03, while the mean does not. Therefore the evidence does not establish that the envelope is irrelevant, nor justify presenting a significant mean effect from three heterogeneous historical pairs. The expensive slow smooth-start extension remains deferred. Notebook **03** and the run-plan A analysis are the relevant downstream contexts.

## L1: better budgets, but no demonstrated timestep convergence

Here `c` means **c_core+c_wing**, excluding the approach stage as in the supplied staged implementation. Q_in includes the complete stored trajectory.

| dt | Seed | c_core+c_wing | Q_in | Final relative budget error |
|---:|---:|---:|---:|---:|
| 2 | 0 | 2.262219 | 1.756359 | 0.08433% |
| 2 | 1 | 2.233835 | 1.708404 | 0.08129% |
| 1 | 0 | 2.075945 | 1.629610 | 0.005469% |
| 1 | 1, newly finished | 2.243106 | 1.655851 | 0.005370% |
| 0.5 | 0, newly finished | 2.232836 | 1.739133 | 0.0002535% |
| 0.5 | 1 | **New job 12930250.0** | pending | pending |

For seed 0, dt=1→0.5 changes c by **+7.56%** and Q_in by **+6.72%**, again beyond 3%. The response is nonmonotonic, and the two dt=1 seeds differ materially in c. Energy closure improves strongly, but this does not establish convergence of the physical output. The new staged results reached the intended second-stage endpoint with turbulence present at the first switch, have tiny heat-closure residuals, and have final-tenth work ranges under 0.5%.

The remaining dt=0.5 seed completes a useful two-seed comparison rather than treating one chaotic trajectory as a convergence extrapolation. Even two seeds may be insufficient to separate ensemble scatter from systematic timestep error. The slow A_eff ladder remains deferred; the handoff's expected 1.9–2.1 range is not a target to force the data into. This matters for the self-limited Lyman-alpha calibration in notebook **09** and `review/check_accumulated_shift.py`.

The two new matched fixed-resonance controls at dt=1 now pass the final 0.1% budget criterion:

| Ti/Te | Budget error | Mean P_in, 15000<t<=30000 | zeta estimator E_DP/(2 sqrt(mean W0)) |
|---:|---:|---:|---:|
| 0.5 | 0.03150% | 1.84969e-5 | 1.68209e-3 |
| 1 | 0.02668% | 2.78472e-5 | 1.07472e-3 |

The finite-window linewidth ratio is **1.565**, and the power ratio is **0.664**. These are not settled stationary calibrations: splitting that window into equal halves changes mean power by **32.6% / 7.7%** and the linewidth estimator by **27.9% / 12.1%**, respectively. The sign of a temperature-ratio sensitivity is worth following, but its magnitude is still window-sensitive. Do not translate the 56.5% finite-window ratio directly into a bound or commission a full scan on that number alone. Longer averaging at an accurate timestep, followed by convergence checks, is the appropriate next refinement after the current priority checks.

## B: all holds finished; calibration still awaits numerical and stationarity checks

The final **x=-0.92** hold finishes at `t=387434`, with substantial turbulence (`max Ws=0.03547`). Using the explicitly diagnostic `Ws>1e-4` ignition proxy gives `t=252880`, consistent with delayed ignition rather than a quiet branch. Its **local** energy-budget error is **0.1692%**. The post-ignition late window starts at the later of half the hold and ignition+60000; its two half-window mean powers differ by **8.39%** relative to the full-window mean.

All six turbulent holds have final local budget errors of roughly **0.151–0.200%**, above 0.1%. The x=-0.40 and -0.82 late-window power differences remain **12.3% and 10.5%**. The quieter x=-1.07 and -1.12 cases remain quiet over the simulated duration; their small budget errors do not prove perpetual stability. These results support the qualitative ignition/quiet distinction, but do not yet establish the accurate stationary line area required for a 3D f_infinity calibration.

The already submitted **B2 x=+1, dt=1 check (12923294.0)** addresses the most discrepant hot-hold budget. It remains queued. No duplicate or expensive area-calibration/direct-crossing job was launched. Once it returns, determine whether timestep refinement remedies the budgets before extending the drifting holds or accepting a line profile. The independent window definitions and individual values are in [metrics.json](analysis/metrics.json).

## E: all three production jobs are progressing

At the last copied log sample:

| Case / job | Last logged t / target | Approximate simulated-time progress |
|---|---:|---:|
| E1 P1 seed 1 / 12923158.0 | 302000 / 400000 | 75.5% |
| E2 P1 seed 2 / 12923159.0 | 180000 / 400000 | 45.0% |
| E3 H3 seed 1 / 12923160.0 | 106002 / 568800 | 18.6% |

These are log samples, not completion estimates or final absorbed fractions. Recent samples are finite; the new accounting residuals are of order `1e-5–1e-4` in simulation energy units. For example, E1 reports `Q_num` approximately **0.0362**, while `Q_in` is approximately **0.9491**. Thus the improved accounting is tracking numerical heating, not demonstrating its absence or irrelevance to absorption. Final seed statistics, completion and kinetic convergence still await the returned results. No E job required a restart; optional E4 remains deferred. Notebook **05** is the downstream kinetic comparison.

## Evidence and confidence

All 25 returned science products were checked against their submitted manifests and exit codes, and their principal histories were checked for finite, ordered samples. Energy, endpoint and comparison diagnostics were independently recomputed. The [original-family analysis](analysis/review.py), [new-results analysis](analysis/followups.py), [original-family metrics](analysis/metrics.json), [new metrics](analysis/followup_metrics.json) and [plot](analysis/new_results.pdf) make the numerical assessment reproducible. They do not certify every physical approximation or every mode of every trajectory.

![New results and failed D1 prefix](analysis/new_results.png)

Confidence is **high** in the status reconciliation, recovery provenance and identified D1 ion stability problem; **encouraging but limited to the tested settings** for A's slow-sweep seed consistency; and **provisional** for a converged L1 slide, stationary B/fixed-L1 calibration and E's eventual absorption distribution. D1's replacement remains an experiment, not an accepted high-heating result. No result here closes an observational constraint on epsilon(m).

The next review should inspect the two new GPU gates, then the B refinement and D twins, finish the L1 paired comparison, and assess E when its full histories return. The new jobs do not automatically release further scientific stages. C, L2 and optional B3/B4/E4 remain outside this launch.
