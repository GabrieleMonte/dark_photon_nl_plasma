# Evening review: D3 refinement and L1 ensemble expansion

**December 31, 2026, evening, America/Cordoba.** Machine receipts use UTC, which may show January 1. This review follows the [earlier December 31 assessment](../2026-12-31/REVIEW.md) and evaluates the [three-job accuracy tranche](../../Followups/2026-12-31_accuracy/README.md).

**All three jobs completed normally, bringing the campaign to 35 completed science trajectories. Neither branch yet meets the full acceptance criteria. Five targeted follow-ups have therefore been submitted under the user's authorization to launch justified next steps.** No failed job required a relaunch.

## Decision and new submissions

| New run | Job | Question |
|---|---|---|
| **D3 unshifted twin, dt=0.5** | **12943402.0** | Does the next refinement bring the hot wave budget and absorbed fraction under control? |
| **L1 pilot, dt=0.5, seed 2** | **12943403.0** | Expand the coarse member of the finest paired ensemble. |
| **L1 pilot, dt=0.5, seed 3** | **12943404.0** | Same, with a second additional realization. |
| **L1 pilot, dt=0.25, seed 2** | **12943405.0** | Match seed 2 at the finer step. |
| **L1 pilot, dt=0.25, seed 3** | **12943406.0** | Match seed 3 at the finer step. |

The L1 runs retain A_eff=3.3, N=256, L=512 and all stage/physical settings. D3 retains N=1536, L=3072, C=0.012, seed 0, zero shift and the original drive/window/thermal parameters. All start from their original fresh initial conditions. The solvers and evolution equations are unchanged. The D3 output has a distinct dt0p5 tag.

This is about **15 A100 GPU-hours** using the handoff's timestep-scaled estimates (approximately 8 for D3 and 7.2 for the four L1 checks), excluding qualification, transfers and queues. Local GPU runtimes may differ substantially. See [batch record](../../Followups/2026-12-31_ensemble/README.md), [receipts](../../Followups/2026-12-31_ensemble/SUBMISSIONS.json), [saved status](../../Followups/2026-12-31_ensemble/STATUS.md), and [release decision](../../Followups/2026-12-31_ensemble/planning/SCIENCE_RELEASE.json).

**57 bounded CPU/configuration checks passed** before submission, including exact reference/restart comparisons, stage-end paths and the D3 ion stability guard. Each job must still pass its actual-grid GPU/reference/native-transfer preflight before production. Submission is not a claim that a GPU gate or scientific acceptance test has passed.

## D3: real improvement, but not acceptance

| Quantity | dt=2 | Newly completed dt=1 |
|---|---:|---:|
| f=Q_in/Q_lin | 0.83340365 | **0.86388715** |
| Final wave-budget residual / absorbed work | 0.452165% | **0.202379%** |
| Peak theta | 90.8624 | **86.4590** |
| Final-tenth work range / final work | 0.03865% | **0.02606%** |
| Final time | 568800 | 568800 |

The wave-budget error falls to **44.76%** of its old value, but remains above the **0.1%** target. The absorbed fraction changes by **+3.66%**, also exceeding the nominal 3% sensitivity threshold. The run is finite, reaches the intended endpoint and has nearly settled deposited work. Its reference/GPU/restart checks passed. A small final heat-closure residual does not override the failed wave budget.

A further dt=0.5 comparison on this smaller hot grid is justified. Two chaotic runs do not determine a reliable convergence order, so extrapolating the present budget ratio is not a guarantee that the next run will pass. The three-way comparison should assess f, wave accounting, endpoint behavior and thermal history. D1's larger-grid refinement and all shifted D cases remain deferred. Spatial adequacy is still an independent unresolved check.

### Bounded diagnosis: why stable evolution and small heat closure are insufficient

Before choosing the next D step, we ran a [manufactured single-mode probe](analysis/accounting_probe.py) with the **unchanged** solver. It uses zero drive, an axial mode with the same wave number as D3 mode 23, theta initially 85, and a small grid. This is not a production trajectory or a measurement of the fraction of the production error attributable to each mechanism.

With fixed temperature, that mode is damped exactly by the electric integrating factor, while the solver accumulates the dissipated power using endpoint trapezoids. For constant damping Gamma and initial energy W_i, the exact wave energy is W_i exp(-2 Gamma t). The trapezoidal accumulated loss over an integer number of steps is the exact loss multiplied by

```text
x coth(x), where x = Gamma * dt.
```

The manufactured test reproduces this analytic result. Its normalized ledger errors are **0.31587, 0.08275, 0.02095 and 0.005253** for dt=2, 1, 0.5 and 0.25, while the field follows the analytic damping. **These fractions are relative to the manufactured initial wave energy, not the production absorbed work.** They demonstrate a quadrature error mechanism; they are not corrections to apply to the D3 result.

Activating the original Euler temperature update also changes the simulated temperature with timestep: in this short test, the final temperatures are **86.5969, 85.9841, 85.7225 and 85.6043** over the same dt sequence, versus **85.5014 at dt=1/64**. The last value is a much finer numerical reference, not an exact nonlinear solution. Therefore the issue cannot safely be treated as a bookkeeping-only correction.

There is a further important qualification to our earlier heat-closure checks. At constant dt, the implemented Euler heat source and trapezoidal loss ledger obey the telescoping identity

```text
C*(theta_final-theta_initial) + Q_cool - Q_loss
    = dt/2 * (P_loss_initial-P_loss_final),
```

up to floating-point accumulation, for this heat equation and its corresponding initial ledgers. The bounded test verifies it. Consequently, a tiny final residual when endpoint dissipation is small is largely expected from the discrete bookkeeping, even if intermediate thermal evolution is inaccurate. It is a consistency check, not independent evidence of physical thermal accuracy. This qualifies the emphasis placed on tiny heat residuals in earlier reports.

Evidence: [probe results](analysis/accounting_probe.json). We have not altered the production solver or its loss ledger, subtracted an estimated artifact from f, or claimed that this toy test proves the dominant production mechanism. The next D3 refinement measures the combined effect under the actual physical configuration.

## L1: the remaining issue is not solved by repeatedly halving dt on two seeds

| dt | Seed | c_core | c_wing | c_total | Q_in |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0 | 1.815752 | 0.417083 | 2.232836 | 1.739133 |
| 0.5 | 1 | 1.800427 | 0.444577 | 2.245004 | 1.665971 |
| 0.25 | 0 | **1.825257** | **0.394966** | **2.220223** | **1.776253** |
| 0.25 | 1 | **1.800444** | **0.265639** | **2.066083** | **1.559717** |

Seed 0 changes by **-0.565% in c** and **+2.134% in Q_in**. Seed 1 changes by **-7.970% in c** and **-6.378% in Q_in**. The two-seed mean c changes from **2.238920 to 2.143153 (-4.277%)**, while mean Q_in changes by **-2.030%**. The sample SD of c at dt=0.25 is **0.108994**, compared with only 0.008604 at dt=0.5. With two realizations, neither SD is well determined.

Both new runs are numerically well behaved by the existing checks: final wave-budget errors are **0.0000684% and 0.0000632%**, both enter the switched stage with turbulence, both reach the prescribed stage-2 endpoint, and their final-tenth work ranges are **0.505% and 0.709%**. They reach final times 316680 and 336680, respectively. The small seed-1 wing is not explained by a quiet/capped stage or an early job termination. c_core is almost unchanged for that seed; the difference lies primarily in the wing. Its longer exit duration is retained in the comparison.

The results support a slide of order two, but not a converged value at 3% precision. c_core near 1.8 is partly imposed by the chosen detuning endpoints, so apparent core agreement should not be overinterpreted. The small wave budgets do not establish convergence of the chaotic trajectory, its wing absorption or its ensemble mean. Changes in timestep/runtime can decorrelate a seeded realization; this review does not prove that all observed differences are statistical rather than systematic.

### Fixed next analysis plan

Add **seeds 2 and 3 at both dt=0.5 and dt=0.25**, retaining every previously obtained seed and its original status. After all four jobs return, compare the two four-seed ensembles and the four paired changes in c and Q_in, along with stage preparation, endpoint and energy checks. Report means and sample scatter; inspect the wing separately. Do not select realizations for agreement with c≈2.24, discard the low seed-1 result as an outlier, or claim equivalence merely because an underpowered difference test is inconclusive.

Four seeds may still be insufficient to demonstrate 3% ensemble convergence. This modest expansion is intended to identify whether the current two-seed impression is misleading before spending on slower sweeps. No dt=0.125 run or slow A_eff ladder is being launched now. If the uncertainty remains too large, the next choice should be an explicit statistical/design decision, not indefinite timestep halving.

## Other tracks and confidence

A, B and E have no new results since the earlier review. A remains a reasonable stopping point for now. B still needs targeted power/averaging convergence before accepting the line area. E4 remains scientifically useful but is not launched in this tranche; numerical heating is not resolved by more unchanged-resolution seeds. C1/C2, L2, B3/B4 and the other optional extensions remain deferred. The present five jobs address the immediate D/L1 validation obstacles at a more modest cost than a broad expansion.

Confidence is high in the completed-job reconciliation, provenance checks and reported arithmetic. The bounded damping test identifies an actual accounting mechanism and the heat-closure identity in the current implementation, but does not quantify production biases. Confidence in a precise L1 ensemble calibration, high-heating D prediction or resulting cosmological constraint remains provisional.

## Reproducibility and organization

The [analysis](analysis/review.py) checks all **35 completed science products** against submitted manifests/configurations and successful exit codes, and verifies ordered finite principal histories. [Metrics](analysis/metrics.json) retain hashes and per-run diagnostics; [decision metrics](analysis/decisions_metrics.json) record the new fractional comparisons. This does not replace a complete audit of spatial spectra or all physical assumptions.

![Completed-run comparisons](analysis/review.png)

[Printable figure](analysis/review.pdf). The new [batch directory](../../Followups/2026-12-31_ensemble/README.md) contains exact cases, source-bound qualification, per-attempt manifests/decks, receipts and a lightweight GitHub handoff inventory. Heavy data remain on staging. Gab's checkout is unchanged. All new jobs are independent and cannot automatically release further scientific stages.
