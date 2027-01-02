# January 1 audit and next-round decision

**January 1, 2027, about 04:40 America/Cordoba (07:40 UTC).**

**All five jobs in the last round completed normally. There are now 40 completed science trajectories. A new five-job round has been submitted:** a limited exploratory A_eff=10 L1 pair, and three D3 runs completing a two-timestep/two-seed matrix on the H100 family. No failure restart was needed.

The important distinction is between **permission to explore another parameter point** and **accepting a calibrated result at 3% precision**. The former is justified for L1; the latter remains unproven. D3's wave budget now passes narrowly, but its absorption result is not converged.

## Newly submitted work

| Run | Job | Purpose |
|---|---|---|
| D3 unshifted, dt=0.5, seed 1 | **12944099.0** | Add a second seed at the first budget-passing timestep. |
| D3 unshifted, dt=0.25, seed 0 | **12944100.0** | Finer comparison for the existing seed 0. |
| D3 unshifted, dt=0.25, seed 1 | **12944101.0** | Complete the matched two-seed/two-step comparison. |
| L1-1, A_eff=10, dt=0.25, seed 0 | **12944102.0** | Exploratory first slower-rate point. |
| L1-1, A_eff=10, dt=0.25, seed 1 | **12944103.0** | Second realization at that point. |

See [batch record](../../Followups/2027-01-01_progression/README.md), [receipts](../../Followups/2027-01-01_progression/SUBMISSIONS.json), [saved status](../../Followups/2027-01-01_progression/STATUS.md), and [release rationale](../../Followups/2027-01-01_progression/planning/SCIENCE_RELEASE.json). All five were queued in the first saved snapshot, with no holds.

This round is larger than the preceding seed expansion: approximately **51 A100-equivalent science hours** from the original handoff estimates, before qualification/transfers/queues (D3: 8+16+16; L1: 5.6+5.6). H100 D3 timings may be faster; the hardware restrictions may increase waiting time. This is a resource estimate, not a completion forecast. No other new campaigns were launched.

## Audit coverage

The [analysis](analysis/review.py) verifies all 40 returned science products against submitted manifests/configurations and successful exit codes, and checks ordered, finite principal histories. [Metrics](analysis/metrics.json) retain per-product hashes and independently computed comparisons. The [additional latest-round audit](analysis/audit_latest.py) checks all five new products' dt/grid/seed/physical metadata, GPU gates, recomputed status quantities and completed stage/endpoints; [all passed](analysis/latest_audit.json). The original failed dt=2 D1 attempt remains archived separately and is excluded from completed-result statistics.

This is not a full spatial-convergence or observational-constraint audit. In particular, it does not certify high-temperature box sizes or solve the kinetic numerical-heating issue.

## L1: close ensemble means, substantial remaining uncertainty

All four new L1 trajectories reached the intended stage-2 endpoint with turbulence present at the switch. Final-tenth deposited-work ranges are 0.58–0.64% for the newly returned seeds, below the 1% endpoint target. Final relative wave-budget errors are approximately 0.00019–0.00022% at dt=0.5 and 0.000058–0.000071% at dt=0.25. These functional/energy/endpoint checks pass; they do not determine ensemble precision.

| Seed | c at dt=0.5 | c at dt=0.25 | Q_in at dt=0.5 | Q_in at dt=0.25 |
|---:|---:|---:|---:|---:|
| 0 | 2.232836 | 2.220223 | 1.739133 | 1.776253 |
| 1 | 2.245004 | 2.066083 | 1.665971 | 1.559717 |
| 2 | 2.115734 | 2.296139 | 1.868352 | 1.861881 |
| 3 | 2.120230 | 2.104065 | 1.693868 | 1.676197 |
| **Mean** | **2.178451** | **2.171628** | **1.741831** | **1.718512** |
| **Sample SD** | **0.070024** | **0.105781** | **0.089573** | **0.130250** |

Here c=c_core+c_wing excludes the approach stage; Q_in covers the full stored trajectory. All predeclared seeds are retained. The mean shifts are **-0.313% in c** and **-1.339% in Q_in**, both below the nominal 3% comparison threshold. The new seed-2 c shift has the opposite sign to the previous seed-1 shift, explaining why the two-seed impression changed. This supports a provisional slide near **2.17**, rather than a consistently signed large step bias in these samples.

**This does not establish 3% equivalence.** The paired c changes are -0.01261, -0.17892, +0.18041 and -0.01616. Their standard error of the mean is 0.07348, about 3.37% of the coarse mean. An illustrative paired Student-t 95% interval spans approximately **-11.0% to +10.4%** relative to that mean; the corresponding Q interval is about **-6.8% to +4.2%**. These intervals assume independent, approximately normal paired differences; with n=4 those assumptions are weakly tested. They are included to show why close sample means cannot certify a narrow numerical-error bound, not as definitive error estimates.

Hardware is matched within these L1 timestep pairs: seed 0 used A100 80-GB MIG devices, seed 1 A100 40-GB devices, and seeds 2/3 H200s. The ensemble therefore also spans GPU environments; no claim of cross-device bitwise identity is made.

### Why advance only to A_eff=10

The enlarged pilot gives enough evidence to ask whether the slide changes materially with the intended self-sweep rate. Another large tranche at the same pilot point would improve its uncertainty but would not yet measure the rate dependence that motivates the programme. The next two jobs are therefore **explicitly exploratory**, using the finer dt=0.25 and the already planned A_eff=10 configuration. They do not mark the pilot's numerical precision closed and must not be used as an accepted 3% calibration for epsilon.

The original driver derives **kappa=3.20553610e-4**, **C=328.5981814** and **rel_shift=0.1053333333** at A_eff=10. The derivation and unchanged stage rules were checked directly. Seeds 0 and 1 use the A100 family, matching the family of their baseline realizations. Compare both the full four-seed pilot summary and the same-seed baseline pairs, label the unequal ensemble sizes, and do not interpret a small difference from two new realizations as a precise rate effect.

Only this first pair is released. A_eff=30, the strongly heated case, optional A_eff=100 and final bound recalibration remain gated. A disappointing or noisy result is to be retained, not replaced by favorable seeds.

## D3: the budget passes narrowly, while f remains unsettled

| dt | Seed | GPU family | f | Final wave-budget error | Peak theta |
|---:|---:|---|---:|---:|---:|
| 2 | 0 | H200 | 0.833404 | 0.452165% | 90.8624 |
| 1 | 0 | H200 | 0.863887 | 0.202379% | 86.4590 |
| 0.5 | 0 | H100 | **0.750245** | **0.098145%** | **72.8785** |

The newest run reaches t=568800, has finite histories, passes the actual GPU/native-restart gate, and has a final-tenth work range of **0.0362%**. Its maximum absolute wave-budget residual normalized by final absorbed work is also about 0.098145%. Thus it passes the stated 0.1% budget target, narrowly.

However, f changes by **-13.15%** from dt=1, far beyond the 3% sensitivity criterion. A passing ledger does not bound the error in f. The series is not monotonic in absorption, and the newest trajectory also changes GPU family. We cannot infer an accurate continuum limit or attribute the entire difference to timestep alone. The lower peak temperature is a consequence to examine, not evidence by itself that one run is more physical.

The next three D jobs complete this matrix:

| | Seed 0 | Seed 1 |
|---|---|---|
| dt=0.5 | Existing H100 result, 12943402.0 | New 12944099.0 |
| dt=0.25 | New 12944100.0 | New 12944101.0 |

All new D jobs require a **full H100-family device**, matching the latest baseline family and avoiding MIG partitions. The worker also checks the assigned family and full-device memory. This reduces a known hardware confound; it does not guarantee the same physical board, driver or FFT plan, or identical chaotic trajectories. Runtime metadata remain essential.

This is a minimal matched two-seed/two-timestep comparison, not a well-powered ensemble study. If it remains discrepant, do not keep halving dt indefinitely on one seed or use the passing wave budget to bypass the issue. Reassess discretization, the thermal update/work quadrature, stochastic variability and spatial resolution before accepting a shifted-configuration calibration. The [previous bounded accounting diagnosis](../2026-12-31_evening/REVIEW.md) remains relevant: exact field damping can coexist with loss-ledger quadrature error, and tiny final heat closure is largely a discrete endpoint identity. Neither observation permits post-hoc subtraction of a guessed bias from f.

D1's large-grid refinement, shifted D3, D2 and D2-s1 remain deferred. The new D3 matrix retains all original physical settings, including zero relativistic shift and the inherited ion stability guard; only the specified seeds/timesteps and distinguishing tags change.

## Qualification and provenance of the new round

**79 bounded CPU/configuration checks passed:** 21 D reference/restart checks, 12 L1 checks, 19 ion-mode/guard checks, 11 stage-end/restart checks at A_eff=10, and 16 checks of derived physical parameters plus shortened reference/restart trajectories without the qualification heat/noise override. All prepared archives and expanded scheduler decks were checked, including the hardware restrictions.

Every job must still pass its actual-grid GPU/reference comparison and real scheduler checkpoint-transfer/relaunch before production. The D probes include the highest retained ion mode at elevated temperature. Production uses fresh initial conditions; none is spliced onto a different-timestep prefix. Source, cache-preserving restart handling, gates and accounting conventions remain frozen and traceable. Gab's clean checkout at `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb` is unchanged.

## Other tracks and overall conclusion

There are no new A/B/E results in this round. A is still a reasonable stopping point for now. B's accurate line-area reconstruction needs its own targeted time/averaging checks; kinetic E4 remains useful for numerical-heating sensitivity. C1/C2, L2 and optional extensions are not released merely because this batch finished. The current choice advances L1's scientific design cautiously while improving the D comparison; it is not a declaration that the end-to-end constraint pipeline is validated.

Confidence is high in the reported provenance, completed endpoints and arithmetic. L1's mean agreement is encouraging but its precision is not certified. D3's absorption remains provisional despite its improved budget. Keep those limitations attached to every preliminary constraint interpretation.

![Audit summary](analysis/summary.png)

[Printable figure](analysis/summary.pdf). [Plotting script](analysis/plot_summary.py) uses only the compact metrics JSON, making this figure portable without heavy checkpoints. The new batch retains the [lightweight GitHub handoff structure](../../../../data/EXTERNAL_ARTIFACTS.md); no source or output has been pushed or copied into Gab's repository.
