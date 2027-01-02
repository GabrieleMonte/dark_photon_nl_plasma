# Summary of Fabri's run campaign

> **January 2, 2027 — preliminary results for collaborator review.** There are 45 completed science trajectories and two submitted A30 L1 follow-ups. Numerical completion and passing energy ledgers do not establish physical or numerical convergence. No final epsilon(m_A') curve is produced by this handoff.

These runs implement and stress-test Gab's [`next_runs` plan](../next_runs/RUN_PLAN.md), using frozen reference code and qualified restart adapters on CHTC GPUs. The [executed notebook](notebooks/00_campaign_overview.ipynb) recomputes the main comparisons from the delivered histories. The [manifest](data/manifest.csv) links every result to its configuration, source commit, job and hash.

## Current answer by run family

| Family | Completed trajectories | What we learned | Current decision |
|---|---:|---|---|
| **A: slow seeds and smooth starts** | 5 | The slow ZA40 samples support f≈0.576 at the tested settings. Smooth-start sensitivity is less clear. | Stop additional A work for now. |
| **B: 3D holds** | 9 | Ignition/non-ignition observations are useful. Refining the hot x=+1 hold improves its budget but changes late mean power by 6.47%. | No accepted 3D line-area calibration yet; targeted integration/averaging work precedes a broad rerun. |
| **L1: self-limited heating** | 18 | The A_eff=10 staged experiment gives mean c=1.876, below the A3.3 mean 2.172. The change is mainly in the exit contribution. | Two exploratory A30 runs submitted; precision and protocol dependence remain unresolved. |
| **D: heated sweeps** | 10 | The cooler D0 tests pass their local sensitivity checks. Hot D1/D3 results do not establish convergence. The matched D3 mean changes 18.93% under timestep halving. | Stop new D production pending a controlled numerical/spatial diagnostic design. |
| **E: kinetic repeats** | 3 | The corrected energy ledger closes, while numerical heating remains in the simulated plasma. | Useful seed evidence; particle/time/grid sensitivity remains open. E4 is motivated but not submitted. |

The failed original D1 attempt is retained as failure evidence and excluded from these counts. Historical controls, including seed zero in A and E, are separate from the 45 new trajectories. C, L2 and optional extensions have not been run in this campaign.

## A: consistent slow-sweep samples, limited systematic coverage

ZA40 absorption is **0.572640, 0.580622 and 0.573785** for historical seed 0 and new seeds 1/2. Mean **0.575682**, sample SD **0.004316**. Both new runs pass their budget and deposited-work endpoint checks. This supports reproducibility at these settings; the sample SD is not a total error bar or a proof of the asymptotic continuum limit.

The faster smooth-start comparison has mixed-sign individual changes and appreciable scatter. It does not establish a universal start correction. See the [all-family assessment](review/campaign/Progress_Reviews/2026-12-31/REVIEW.md).

## B: the response profile is not yet calibrated

For the hot x=+1 hold, dt=2→1 reduces the **local** final budget error from **0.19972% to 0.01880%**, but increases the mean power over the identical 150000<t≤300000 window by **6.467%**. The difference between the two half-window powers grows from 0.614% to 4.513%. These are sensitivity diagnostics for correlated time series, not formal independent-sample error bars.

The other turbulent holds remain at dt=2 and exceed the budget target; several drift across the averaging windows. The two quiet controls establish finite-duration non-ignition, not indefinite stability. Do not assemble the mixed-resolution values into a supposedly converged 3D line area. The next useful B work is a targeted x=+1 integration/averaging check, followed by selected refinements if justified.

## L1: slower self-sweep changes the staged result

At dt=0.25:

| A_eff | Seeds | Mean core slide | Mean exit slide | Mean total c | Sample SD of c |
|---:|---|---:|---:|---:|---:|
| 3.3 | 0–3 | 1.819007 | 0.352620 | 2.171628 | 0.105781 |
| 10 | 0–1 | 1.801116 | 0.075216 | **1.876332** | 0.002912 |

The total mean falls **13.60%** using all available seeds, or **12.45%** using only the same baseline seeds 0/1. Both A10 jobs enter stage 2 turbulently and reach the specified endpoint; their final budget errors are about 0.000012–0.000013%. Two very close samples do not establish a precise population variance.

**The stage endpoints impose c_core≈1.8 when reached.** Close core values are partly built into the experiment. The measured change is mainly in the heating during the fast exit, and a future plateau near 1.8 could partly reflect that protocol. The excluded approach deposit, switch location, exit rate, small imposed temperature rise and changing heat capacity remain part of the design. A slower-exit/uninterrupted-self-sweep check will be needed before interpreting the plateau as a physical asymptote.

At A3.3, four-seed means change by only -0.31% in c and -1.34% in Q_in between dt=0.5 and 0.25, but the paired uncertainty is too large to certify 3% equivalence. A10 has no independent timestep-pair ensemble. For a fixed provisional mapping epsilon∝c^(-1/0.70), the 2.172→1.876 change corresponds algebraically to a **23.2%** higher limit; this is a sensitivity illustration, not a revised observational exclusion.

**Submitted:** A_eff=30, dt=0.25, seeds 0/1, jobs **12956104.0 / 12956106.0**, using the same stage design and A100 family. The [batch record](review/campaign/Followups/2027-01-02_l1_A30/README.md) contains all 39 bounded checks and resource estimates. Actual-grid GPU/reference/native-transfer gates precede production. No A100 rung, heated A30 run or final constraint update is automatically released.

## D: passing an energy budget is insufficient

The matched full-H100-family D3 comparison is:

| dt | Seed | f | Peak theta | Final wave-budget error |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.750245 | 72.8785 | 0.098145% |
| 0.5 | 1 | 0.672271 | 68.1131 | 0.081755% |
| 0.25 | 0 | 0.901724 | 104.3441 | 0.088920% |
| 0.25 | 1 | 0.790008 | 78.7852 | 0.044579% |

The mean rises **0.711258→0.845866 (+18.93%)**. Both paired changes are positive (20.19%, 17.51%). All endpoints and budgets pass, but two seeds cannot separate systematic timestep bias from chaotic variability with useful precision. No continuum limit is established.

The [bounded accounting probe](review/campaign/Progress_Reviews/2026-12-31_evening/REVIEW.md) shows that exact field damping can coexist with an inaccurate trapezoidal loss integral, and the Euler thermal update can affect the trajectory. Tiny final heat closure largely follows a discrete endpoint identity; it is not an independent temperature-accuracy certificate. No guessed correction has been subtracted from f.

Existing strided density/intensity snapshots also show substantial lowest-mode concentration during hot intervals. They are **256² samples of a 1536² grid**, not full complex E-field spectra; aliasing and sparse times prevent spatial certification. This is a warning to design a box/spectral check, not proof of the cause of the timestep discrepancy. Full-grid spectral statistics near hot episodes, controlled thermal/coefficient-refresh tests, and an explicit box comparison should precede more full production.

D1's valid replacement reaches peak theta≈449 with a 0.616% wave-budget error. Its original dt=2 attempt failed through an ion-mode instability; the later guarded dt=1 completion fixes that operational failure but does not validate the absorption or box size. **Shifted D3, D2/D2-s1 and a high-heating FIRAS calibration remain withheld.**

## E: bookkeeping repaired; numerical heating remains

| Configuration | Seed-zero history + new seeds | Mean f | Sample SD |
|---|---|---:|---:|
| P1 | 0, 1, 2 | 0.598008 | 0.023366 |
| H3 | 0, 1 | 0.489279 | 0.021520 |

The new signed ledger residuals / absorbed work are about **-7.04e-6, -7.72e-6 and -1.52e-6** for E1/E2/E3. Numerical heating is still **4.81%, 5.18% and 1.09%** of absorbed work. Closing the ledger explains the prior gap; it does not remove that heating or establish the accuracy of the subsequent plasma response. Subtracting Q_num from Q_in is not a validated physical correction.

A P1 seed-zero 512-particles/cell E4 comparison is a useful next sensitivity test; time or grid refinement may also be needed. More unchanged-resolution seeds alone cannot settle this issue. Controls have historical runtimes, and these kinetic settings differ from the slow fluid A runs.

## What this means for the paper and bounds

Confidence is high in the delivered provenance, successful execution and arithmetic. The qualitative evidence for sustained absorption is stronger than any precision claim for a universal f, a 3D line area, high-heating self-detuning, or a final mixing limit. L1's change is material within the staged experiment; D3 is not calibrated. Numerical, seed, closure and astrophysical uncertainties should remain separate.

The old Hubble/implicit-solve normalization issues must not be recycled as current defects: Gab corrected them, and `99e5f3b` addressed further per-curve normalization and E0 accounting concerns. Read the [historical-context guide](review/context/README.md) before the earlier critique. The current transfer deliberately leaves Gab's own summary and notebooks unchanged for his review.

![Campaign overview](figures/00_campaign_overview_v1.png)

[Full January 2 audit](review/campaign/Progress_Reviews/2027-01-02/REVIEW.md) · [Executed notebook](notebooks/00_campaign_overview.ipynb) · [Run manifest](data/manifest.csv) · [Data access](data/README.md).
