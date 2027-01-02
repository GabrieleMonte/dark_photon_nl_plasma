# Final submitted-batch review and recommended next steps

**December 31, 2026, approximately 12:45 America/Cordoba (15:45 UTC).**

**Recommendation: continue with a small accuracy tranche, not the entire remaining programme.** There are no queued, running or held jobs. We have **32 completed science trajectories**, plus the archived failed original D1 attempt. All seven jobs outstanding at the previous review have completed successfully as numerical trajectories. That does not mean their scientific acceptance criteria all pass.

No new simulations were submitted during this review: the current request is to take stock and recommend a direction.

## The next submission I recommend

| Priority | Proposed run | Why it earns its cost | Decision it enables |
|---|---|---|---|
| 1 | **D3 unshifted twin at dt=1**, same grid, physics and seed as the completed dt=2 twin | Its current 0.452% wave-budget residual fails the 0.1% target. This is the cheaper hot twin on which to test whether refinement fixes the heated integration. | Whether to refine further or inspect/repair thermal integration and work quadrature before rerunning the very large D1 grid. |
| 1 | **L1 A_eff=3.3 at dt=0.25, seed 0** | The previous seed-zero response was nonmonotonic; dt=0.5 now has a second seed but no finer comparison. | Whether the dt=0.5 calibration is stable enough for the slower ladder. |
| 1 | **Same L1 dt=0.25 case, seed 1** | A paired comparison avoids treating one chaotic realization as a deterministic convergence curve. | Separates an obvious timestep shift from the observed seed variability, although two seeds still give weak ensemble statistics. |

This is **three jobs**, roughly **9 A100 GPU-hours** by extrapolating the handoff's D3 and L1 costs, excluding qualification, transfers and queues. Actual devices have substantially different runtimes. These are recommendations, not prepared or submitted decks.

Require final energy/endpoint checks and compare both c and Q_in, not just budget closure. Retain the existing exact-reference/native-restart qualification. For the hot D test, use the temperature-dependent ion stability guard introduced in the D1 recovery. Add compact spectral diagnostics during hot epochs if feasible; they would improve the eventual box-size decision without changing the equations.

**Do not automatically release the ladder or shifted D runs when these jobs exit successfully.** If D3 dt=1 still fails its budget, investigate the thermal update/operator-refresh/work integration on bounded tests before further expensive production. A dt=0.5 D3 test may be justified by that diagnosis. The large D1 dt=0.5 refinement is likely necessary eventually, but is roughly 30 A100 hours on the original estimate and should follow the cheaper investigation. Stability alone did not solve D1's accuracy problem.

## What has completed and what it says

| Family | Completed science trajectories | Assessment |
|---|---:|---|
| A | 5 | Slow-sweep seed consistency is encouraging. No immediate additional A run is needed. |
| B | 8 original + 1 refinement | The tested refinement fixes the local budget, but mean power changes enough that the whole line profile cannot yet be accepted. |
| L1 | 5 original + 5 follow-ups | Fine-step slide values agree well across two seeds; timestep/ensemble convergence and fixed-control stationarity remain unresolved. |
| D | 3 D0 tests + 2 valid-endpoint twins | D1's former instability is avoided, but both hot twins fail the wave-budget target. |
| E | 3 | Seed results and improved accounting are useful; numerical heating and discretization sensitivity remain open. |

### A: reasonable place to stop for now

The slow ZA40 absorption values are **0.5726395** (historical seed 0), **0.5806216** and **0.5737854**. Their mean is **0.5756822**, sample standard deviation **0.0043159**. Both new slow runs pass the final budget and deposited-work endpoint criteria. This supports reproducibility of approximately 0.576 at these numerical settings, not a total systematic uncertainty or proof of an asymptotic continuum value.

The faster smooth-start comparison remains ambiguous: its paired mean shift is +0.0214 but the individual changes have both signs and substantial scatter. The slow smooth-start extension is not the next priority. See the [previous review](../2026-12-30_held_job_review/REVIEW.md) for those unchanged comparisons.

### B: refinement works for accounting, but changes the quantity we need

For the hot **x=+1** hold:

| Quantity | dt=2 | dt=1 |
|---|---:|---:|
| Local final wave-budget error / local absorbed work | 0.19972% | **0.01880%** |
| Difference between the two late-half-window mean powers / their combined mean | 0.614% | **4.513%** |

The mean P_in over the identical **150000<t<=300000** window increases by **6.467%** at dt=1. The budget improves by more than a factor of ten, but budget closure does not guarantee a converged power estimate. These are chaotic, correlated time series; the two half-window difference is a sensitivity diagnostic, not a formal statistical error bar. We cannot attribute the entire 6.5% shift to timestep error alone.

The five other turbulent holds remain only at dt=2 and exceed the budget target. Some also have substantial late-time drift. The two quiet holds remain valid finite-duration observations of non-ignition, rather than proof of indefinite stability.

**Next B decision:** a further targeted x=+1 dt=0.5 comparison, with longer matched averaging if needed, is preferable to immediately repeating the entire expensive profile. Once a satisfactory timestep and averaging rule are established, refine the other turbulent points: **B1 x=-0.92, -0.82, -0.60, -0.40 and B2 x=+0.50**. Extend the drifting windows where justified. Do not silently mix those unqualified dt=2 values with the new dt=1 value and call the assembled line area converged. B3/B4 remain optional and lower priority than this issue.

### L1: c near 2.24 is encouraging; the ladder is not yet released

Here c=c_core+c_wing excludes the approach stage, whereas Q_in covers the stored trajectory.

| dt | c, seed 0 | c, seed 1 | Mean c | Mean Q_in |
|---:|---:|---:|---:|---:|
| 2 | 2.262219 | 2.233835 | 2.248027 | 1.732381 |
| 1 | 2.075945 | 2.243106 | 2.159525 | 1.642731 |
| 0.5 | 2.232836 | **2.245004** | **2.238920** | **1.702552** |

The completed fine-step pair differs by only **0.54% in c**, and its mean is close to the dt=2 mean. That supports the provisional scale c≈2.24, but is not monotonic convergence: the mean changes **3.68% in c and 3.64% in Q_in** from dt=1 to dt=0.5, just beyond the handoff's 3% criterion. Seed-zero changes were substantially larger; seed-one c barely moves. Two seeds cannot securely determine the ensemble error.

Both dt=0.5 budgets are excellent: **0.0002535% and 0.0002292%**. The new seed reached the intended stage endpoint with turbulence at the switch, and its final-tenth work range is 0.718%. Its heat closure is also small. Nevertheless, c_core is largely fixed by the prescribed switch/end detunings: its values near 1.8 are not independent evidence for the physical line profile. The wing, Q_in and design dependence remain important. Do not tune the result to the handoff's anticipated 1.9–2.1 range.

If the proposed finer pair supports the existing scale within the specified accuracy and sampling limits, **L1-1 (A_eff=10, seeds 0/1)** is the first production expansion. Review it before committing to **L1-2 (30, seeds 0/1)** and **L1-4 (strong heating)**. Optional A_eff=100 should still depend on the 10-to-30 comparison.

The matched fixed Ti/Te controls at dt=1 pass their energy budgets but have window-sensitive powers and linewidth estimators. Their finite-window linewidth ratio 1.565 is not a stationary calibration. Longer averaging is a sensible subsequent short study; it does not justify a full temperature-ratio detuning scan yet.

### D: stable completion, but the hot-solver accuracy problem remains

| Twin | dt | f | Peak theta | Final wave-budget error | Final-tenth work range |
|---|---:|---:|---:|---:|---:|
| D1 replacement, N=3584 | 1 | **0.970318** | **449.385** | **0.61585%** | 0.0170% |
| D3, N=1536 | 2 | **0.833404** | **90.862** | **0.45217%** | 0.0386% |

Both reach t=568800 with finite histories and nearly settled deposited work. D1 passed its stronger full-grid theta=400 ion-mode GPU check; the measured amplification matches the RK4 prediction to approximately 1.7e-15 relative error. Production remained below the guard. Thus the original non-finite failure has been successfully avoided.

**Both twins still fail the 0.1% wave-budget target.** Their tiny final heat-balance residuals do not rescue the separate wave-energy equation. In fixed reference units the solver's stated identity remains d(W0+Ws)/dt=P_in-P_loss; thermal-operator changes do not remove that check. The heated implementation combines RK4 waves, an explicit Euler temperature update, thresholded coefficient refreshes and trapezoidal work/dissipation accumulation. Their coupled accuracy merits investigation; this review does not prove which component dominates the residual.

The earlier passing D0 tests sampled theta near 5, not 90–450. Their success cannot be generalized to these twins. Nor is the failed dt=2 D1 prefix a valid convergence partner for the completed dt=1 run.

Peak heating is also much larger than the approximately 93 assumed in D1's provisional box estimate. This is a warning about spatial adequacy, not proof of a box artifact. Existing strided intensity/density snapshots can reveal large structures but are not full electric-field spectra; a final cooled checkpoint cannot exclude transient low-k pile-up at peak heating. Spatial acceptance remains open.

Do **not** use these preliminary f values as accepted measurements to fix the shifts for D2, D2-s1 or shifted D3. The cheaper D3 accuracy test should come first; then the large D1 refinement and a meaningful spatial assessment. The near-unity D1 f is neither a validated result nor, by itself, evidence of a physical impossibility.

### E: useful kinetic evidence, not a numerical-convergence certificate

| Configuration | Historical seed 0 f | New seed 1 f | New seed 2 f | Mean ± sample SD |
|---|---:|---:|---:|---:|
| P1 | 0.603690 | **0.618008** | **0.572325** | **0.598008 ± 0.023366** |
| H3 | 0.504496 | **0.474062** | — | **0.489279 ± 0.021520** |

These are very small ensembles, including historical seed-zero runtimes. Their sample SDs are not confidence intervals or discretization-error estimates. They support substantial absorption suppression relative to the linear normalization at the tested kinetic configurations. They do not establish equality with a fluid result at a different drive or sweep rate.

The final new energy-ledger residuals divided by absorbed work are approximately **-7.04e-6, -7.72e-6 and -1.52e-6** for E1/E2/E3. Their numerical-heating integrals are respectively **4.81%, 5.18% and 1.086%** of absorbed work. The ledger now explains the formerly missing energy, but that heating is still in the simulated plasma and may affect subsequent absorption. It is not legitimate to subtract Q_num from Q_in and call the answer a corrected physical result.

All three complete their intended step counts. Diagnostics stop one interval before the final state, as designed; this is not early termination. Final-tenth work ranges are **0.332%, 0.587% and 0.120%**. Instantaneous power remains oscillatory (late maxima 14–30% of peak), so these are deposited-work completion checks, not a demonstration of a vanishing instantaneous tail. Returned restore audits pass.

**E4 is now scientifically well motivated**, although it remains optional in the original plan. Prefer the planned **P1, seed 0, 512 particles/cell** check as the first particle-number test, holding the other settings fixed and comparing with the historical seed-zero control. It tests sensitivity, not guaranteed removal of numerical heating; dt or grid refinement may still be needed, and atomic GPU trajectories can diverge even at a fixed seed. A single difference comparable to the present scatter will not settle convergence. At roughly 38 A100 hours, this belongs after the small accuracy tranche, or alongside it only if kinetic validation is the chosen immediate priority. More seeds at unchanged settings alone would not answer this numerical question.

## What to defer, and when stopping would be reasonable

- **Stop additional A work for now:** useful seed reproducibility is already established at the tested settings.
- **Keep L1's slow ladder and shifted D cases gated:** their numerical prerequisites are unresolved.
- **Do not launch all B reruns at once:** first choose accurate integration and averaging from the targeted hot-hold comparison.
- **Defer C1/C2:** independent and worthwhile tests of weak-drive universality, but they do not resolve these current calibration problems.
- **Defer L2, B3/B4, L1-3 and other optional extensions:** they broaden the study rather than fix the immediate bottlenecks.
- **Prioritize E4 next if the aim is a defensible kinetic cross-check**, rather than more qualitative seed evidence.

It is reasonable to stop now **if the deliverable is a preliminary review with explicit unresolved numerical/systematic errors**. It is not reasonable to label the L1, 3D line-area, hot FIRAS or kinetic pipeline fully validated. The project has progressed enough to motivate targeted tests; broad new parameter scans or final epsilon(m) plots would get ahead of the validation.

## Records and verification

The [analysis script](analysis/review.py) independently checks all 32 returned science products for agreement with submitted manifests/configurations, successful returned exit codes, ordered histories and finite principal diagnostics; it recomputes budget, late-window and comparison quantities. [Metrics](analysis/metrics.json) retain per-result hashes and status records. This is not an exhaustive audit of every stored field or of every physical approximation. The main unresolved spectral checks are explicitly identified above.

The scheduler reports **zero jobs** as of this review. Two E jobs initially fell outside the collector's bounded history search; after collecting their returned exit codes, normal-termination events reconciled them as completed. No simulation was resubmitted because of this reporting issue. The original D1 failure remains archived and removed.

![Final comparisons](analysis/review.png)

[Printable figure](analysis/review.pdf). Source context remains Gab's frozen run plan and the earlier campaign reviews. No scientific acceptance is inferred solely from scheduler completion or a passing functional GPU test.
