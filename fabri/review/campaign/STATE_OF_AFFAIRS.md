# Expensive runs: current state and feasibility

**Latest audit and launch — January 2, 2027 (America/Cordoba).** All five January 1 jobs completed normally, bringing the campaign to **45 completed science trajectories**. All returned-product/provenance checks pass. The A10 L1 mean c is **1.87633**, 13.60% below the four-seed A3.3 mean; the change is mainly in the wing, while the stage endpoint imposes c_core near 1.8. This remains an exploratory staged-design result, not a precision calibration or final bound.

**Only two new jobs are submitted:** L1 A_eff=30 at dt=0.25, seeds 0/1, **12956104.0 / 12956106.0**. All 39 bounded checks and the prepared-deck checks passed. Actual-grid GPU/reference/native-transfer qualification still gates production. Planning cost is 64 A100-equivalent science hours from the original handoff scaling, before overhead/queues; actual time may be shorter.

**D production stops pending diagnostic redesign.** The matched H100 dt0.5/dt0.25 two-seed mean f changes **+18.93%** despite all budgets passing 0.1%. Strided snapshots also flag strong density variation in the lowest spatial modes; this is a box-sensitivity warning, not proof of the cause. No more D timestep halving or shifted calibration runs are released. Higher/heated L1 and other campaign expansions remain deferred.

Read the [January 2 audit](Progress_Reviews/2027-01-02/REVIEW.md), [new batch](Followups/2027-01-02_l1_A30/README.md), and [saved status](Followups/2027-01-02_l1_A30/STATUS.md). Earlier entries below are historical.

**Latest audit and launch — January 1, 2027 (America/Cordoba).** All five jobs from the previous round completed normally: **40 science trajectories are now complete**. The L1 four-seed means differ by -0.313% in c and -1.339% in Q between dt=0.5 and 0.25, but their uncertainty does not establish 3% equivalence. D3 dt=0.5 narrowly passes the wave budget (0.098145%) while f shifts -13.15%; it remains uncalibrated. Its GPU family also changed from H200 to H100.

**Five new jobs are submitted:** the exploratory first **L1 A_eff=10 pair at dt=0.25, seeds 0/1 (12944102.0/12944103.0)**, and **D3 dt=0.5 seed 1 plus dt=0.25 seeds 0/1 (12944099.0–12944101.0)**. D uses full H100-family devices to match the most recent baseline; L1 uses A100-family devices to match its seed0/1 baseline family. All 79 bounded checks and prepared-deck checks passed. Actual-grid GPU/reference/native-transfer gates still precede production. Planning cost is about 51 A100-equivalent science hours plus overhead and queues.

L1 is released only for exploratory A10 measurements, not as an accepted 3% calibration. Higher rungs, shifted D cases, large D1 refinement and other campaign expansions remain deferred. Read the [January 1 audit](Progress_Reviews/2027-01-01/REVIEW.md), [new batch record](Followups/2027-01-01_progression/README.md) and [saved status](Followups/2027-01-01_progression/STATUS.md). Older entries below are historical.


**Latest evaluation and launch — December 31 evening, America/Cordoba.** The preceding accuracy tranche completed, bringing the total to **35 completed science trajectories**. D3 dt=1 improved the wave-budget error to **0.2024%**, still above 0.1%, while f changed by +3.66%. The L1 dt=0.25 pair gives c=2.22022/2.06608; the two-seed mean shifts -4.28% from dt=0.5. Tiny wave/heat residuals do not establish convergence of the wing or ensemble mean.

**Five justified follow-ups are submitted:** D3 dt=0.5 (**12943402.0**), and L1 seeds 2/3 at dt=0.5 (**12943403.0/12943404.0**) and dt=0.25 (**12943405.0/12943406.0**). All 57 bounded CPU/configuration checks and prepared-deck checks passed; actual GPU/reference/native-transfer gates remain mandatory. No slow ladder, shifted D case, large D1 refinement or other campaign expansion is released.

A bounded unchanged-solver probe identifies a real trapezoidal damping-ledger error even for exact field damping, and shows thermal timestep sensitivity. It also verifies that the small final Euler-heat/trapezoidal-loss closure is largely an endpoint telescoping identity, not independent evidence of thermal accuracy. No production correction or solver change has been applied.

Read the [evening evaluation](Progress_Reviews/2026-12-31_evening/REVIEW.md), [new batch](Followups/2026-12-31_ensemble/README.md), [current saved status](Followups/2026-12-31_ensemble/STATUS.md), and [GitHub handoff guide](GITHUB_HANDOFF.md). Earlier entries below are historical.


**Latest launch — December 31, 2026 (America/Cordoba).** The three recommended accuracy checks are now submitted: **D3 dt=1 (12939024.0)** and **L1 dt=0.25 seeds 0/1 (12939025.0 / 12939026.0)**. All 41 bounded CPU/configuration checks and prepared-deck checks passed. Each job must pass its actual-grid GPU/reference/native-transfer preflight before production; no GPU pass or scientific acceptance is inferred from submission.

See the [new batch record](Followups/2026-12-31_accuracy/README.md), [saved live status](Followups/2026-12-31_accuracy/STATUS.md), and [GitHub handoff plan](GITHUB_HANDOFF.md). Source, configurations, evidence and compact summaries are organized separately from heavy archives/checkpoints. Nothing has been copied into or pushed to Gab's repository. The empty-queue statements in the earlier assessment below are historical.


**Latest assessment — December 31, 2026 (America/Cordoba).** All submitted work has ended: **32 completed science trajectories**, plus the archived failed original D1 attempt. The queue is empty. No new jobs were submitted during this assessment.

**Recommendation: three targeted checks next** — D3 unshifted at dt=1, and L1 A_eff=3.3 at dt=0.25 for seeds 0 and 1. The hot D twins are stable but fail the 0.1% wave-budget criterion (D1 0.616%, D3 0.452%). L1's fine pair gives c≈2.24, but the two-seed mean still shifts about 3.7% between dt=1 and 0.5. These checks precede the slow L1 ladder and shifted D runs.

The B hot x=+1 refinement passes its budget (0.0188%) but changes late mean power by 6.47%; targeted convergence/averaging should precede wholesale profile reruns. E gives P1 f=0.5980 ± 0.0234 and H3 f=0.4893 ± 0.0215 (sample SDs, historical seed zero included). Its new ledger closes while numerical heating remains 4.8–5.2% of absorbed work for P1 and 1.09% for H3; optional E4 is now well motivated. A's slow-seed result remains encouraging.

Read the [full final-batch assessment and ranked recommendations](Progress_Reviews/2026-12-31/REVIEW.md). The entries below are historical snapshots, not the current queue state.


**Latest review: December 30, 2026, around 12:30 UTC (06:30 America/Chicago).**
**25 science trajectories are complete**: all five A cases, all eight B holds,
nine L1 trajectories and the three D0 tests. All three E production jobs are running.
The existing B dt=1 refinement and D3 unshifted twin remain queued for compatible GPUs.

**Held D1 diagnosed and replaced.** Job 12923288.0 became non-finite at t=234320.
Its saved history crossed the explicit ion RK4 stability limit (theta=360.27 at dt=2),
and its last valid checkpoint already had a 0.6294% wave-budget error. A fresh **dt=1
D1 job, 12930249.0**, was submitted; the old attempt and full failure archive are
preserved and the held job removed. The replacement has a temperature stability guard
and stronger high-temperature/full-grid mode checks before production. This is a
recovery experiment, not demonstrated final convergence.

**L1 dt=0.5 seed 1, 12930250.0, is also submitted.** The newly finished dt=0.5 seed 0
improves the budget but differs from dt=1 by 7.56% in c and 6.72% in absorbed work.
The response is nonmonotonic; the extra seed completes a matched comparison. Both fixed
Ti/Te controls now pass the budget target at dt=1 but retain substantial window dependence.
The slow L1 ladder remains deferred.

**A's slow seeds give f=0.58062 and 0.57379**, agreeing with historical seed zero 0.57264;
the three-seed mean is 0.57568 with sample standard deviation 0.00432. This is seed
scatter at the tested settings, not a total uncertainty. All B holds have finished,
including delayed ignition at x=-0.92, but the turbulent holds' 0.151–0.200% local
budget errors and some late-time drift still preclude an accepted line-area calibration.
No E production result has finished; its improved accounting tracks numerical heating
without establishing that it leaves absorption unchanged.

Read the [full current review and diagnosis](Progress_Reviews/2026-12-30_held_job_review/REVIEW.md),
[new recovery/check batch](Followups/2026-12-30_0915/README.md),
[new-job status](Followups/2026-12-30_0915/STATUS.md), and
[earlier follow-up status](Followups/2026-12-30/STATUS.md).
Shifted D tests, the slow L1 ladder, B calibration and optional E4 still require the
specified scientific checks. No accepted cosmological constraint follows yet.

The [earlier December 30 review](Progress_Reviews/2026-12-30/REVIEW.md) and launch
records below are historical; use the latest review/status links for current state.

**E launch authorized and workflow submitted (December 29, 2026, local time).**
E0 is already complete upstream. The remaining required E1/E2/E3 runs are P1 seeds
1 and 2 and H3 seed 1, all at the committed N=512, L=512, dx=1, ppc=256 per species,
dt=0.1, with no thermostat. Expected production work is about **65 A100 GPU-hours**.
GPU pilot **12922953.0** gates their release under controller **12922973.0**.
The initial scheduler snapshot has the pilot queued and the three production nodes
waiting for qualification; the DAG will release them automatically if it passes.
E4 remains optional and is not submitted.

**34/34 CPU reference/restart checks passed**, and the frozen historical control
products were hash-verified. The pilot repeats the bounded checks with actual CUDA
and tests an actual scheduler transfer/relaunch of a full production-size particle
checkpoint (over 4.3 GB). The adapter preserves deposited density grids and every
new energy accumulator, avoiding an extra summation-order change during loading.
This qualifies implementation and restart handling, not long-trajectory bitwise
reproducibility or physical convergence. See [the E record](E/README.md),
[controller receipt](E/workflow/submission.json), and [saved status](E/STATUS.md).

The rechecked seed-zero controls have f=0.603690 (P1), 0.504496 (H3), and 0.454034
(H3-cool, contextual only). E0's accounting identifies numerical heating but does
not show that it leaves absorption unaffected. The new realizations retain all
14 diagnostics; seed scatter, heating, energy closure and crossing completion
will need scientific review. Missing old particle checkpoints do not block these
fresh runs or permit retrospective recovery of the old grid-work histories.

**D convergence launch authorized and workflow submitted (December 29, 2026, local time).**
The initial D0 tranche contains the two requested Zrel-10 refinements (dt=1, and
theta_tol=1e-5 separately), plus a local baseline at dt=2/theta_tol=1e-4 so that runtime
changes are not conflated with the refinements. All use N=768, L=1536 and the exact
committed case definitions. GPU qualification **12922914.0** gates their release
under controller **12922915.0**;
**31/31 CPU reference/restart checks passed**, including active heating/cooling,
thermal-cache restoration and the reference endpoint's floating-point roundoff.
See [the D record](D/README.md), [controller receipt](D/workflow/submission.json) and
[saved status](D/STATUS.md). The initial work is nominally about 3 A100 GPU-hours;
3–4 hours is a planning estimate before qualification/overhead and queues.
D1/D3 twins await convergence and larger-grid qualification, then shifted D2/D3
require the measured twins. They are not in this submitted workflow.

Historical controls reproduce notebook 09's Zrel-10 f/f_ref=0.145805. The two
unshifted C10 controls have final wave-budget residuals 0.38%/0.52%, above the
handoff's 0.1% target, despite small heat-closure residuals. Their peak temperatures
also qualify the provisional large-box scaling assumption. These findings are
documented in the D record; passing the relatively cool shifted convergence case
will not by itself certify the hotter twins or a FIRAS constraint.

**Initial L1 launch authorized and workflow submitted (December 29, 2026, local time).**
The initial tranche contains L1-0 at A_eff=3.3 (seed 0 at dt=2/1, seed 1 at dt=2),
the planned fixed Ti/Te=0.5 control, and an additional matched Ti/Te=1 control.
The named historical fixed comparison has L=768 rather than the required L=512;
the extra short run removes that box-size confound. GPU qualification **12922905.0**
gates release of all five jobs under controller **12922907.0**. All 46 bounded CPU comparisons and eight longer
small-grid checks passed, including exact reference/restart fields and histories.
The local adapter preserves thermal coefficient caches and the position within a
stage-switch iteration across restart; Gab's solver and drivers remain unchanged.
See [the L1 record](L1/README.md), [controller receipt](L1/workflow/submission.json)
and [saved status](L1/STATUS.md). Expected initial work is about **1.8 A100 GPU-hours**,
excluding qualification/overhead and queues. The A_eff=10/30 ladder, optional 100 and
strongly heated larger-box case await physical pilot/convergence review and are not
submitted. Quiet/capped or unprepared trajectories are explicitly unqualified for
calibration. These functional checks do not establish production convergence or a bound.

**A launch authorized and workflow submitted (December 29, 2026).** The five initial
A1/A2 cases are frozen at `99e5f3b`: two additional ZA40 seeds and three smooth-start
Zp seeds. Controller **12922879.0** will release these production jobs after GPU pilot
**12922877.0** passes reference-equivalence and actual scheduler-restart checks.
At submission the pilot was queued; fourteen bounded CPU comparisons, ten
actual-timescale forcing/work-envelope checks and all eleven preparation checks passed.
The four historical control products are locally available and hash-verified. See
[the A campaign record](A/README.md) and [saved scheduler snapshot](A/STATUS.md)
for current launch status and provenance. The anticipated work is about **30 A100
GPU-hours**, excluding queues and overhead. The conditional smooth-start ZA40 follow-up
awaits the initial results. B jobs are unaffected; C remained unlaunched locally.
The subsequent initial L1, D convergence and E seed launches are recorded above.

**Latest upstream review: `99e5f3b` (December 29, 2026).** See
[the update review and independently reproduced numbers](Updates/99e5f3b/REVIEW.md).
Gab corrected per-curve FIRAS normalization, unified the linewidth exponent, improved
root finding and replaced the clipped “lower bound” with a conditional estimate. E0's
new diagnostics identify numerical heating as the dominant PIC residual; this is not
proof that its effect on absorption is negligible. The D targets are now about 68 and
15, D costs about 29 GPU-hours, and the minimum package is about 174–194 A100-hours.
A and B scientific configurations are unchanged. The update review itself launched
no simulations; the subsequent authorized A launch is recorded above. The detailed assessment below records the earlier
9c3a9d7 handoff/B launch; the linked review supersedes its D/E and constraint-calculation
readiness statements.

**Updated December 29, 2026, against `9c3a9d74f89d0279cc0a0af579c471273cdcf4fc`.** Supersedes the assessment of `f0af313`, preserved under `history/f0af313/`. The initial assessment inspected source/documents and verified the checkpoint without running simulations. **All eight required B1/B2 production jobs are now submitted**, IDs **12920472.0–12920479.0**, under controller **12920462.0**. Pilot **12920427.0** passed the bounded CPU/reference, GPU and actual scheduler-restart checks before release. See the [B campaign record](B/README.md), [qualification receipt](B/qualification/RELEASE.json) and [scheduler snapshot](B/STATUS.md). Other families were unlaunched at that assessment; the subsequent A submission is recorded above. B3/B4 were not included.

**The Z3long checkpoint is now available locally and verified.** Gab added it to LFS in `fb7e6ca`; `9c3a9d7` adds drivers, safeguards, tests and a revised plan. The minimum package is now **L1 + B1/B2 + D + E0–E3**, about **165–185 A100 GPU-hours**, replacing the old 90–140-hour package. E is no longer optional; the direct 3D crossing B3 now is. Much of the implementation work we identified is done upstream. Local GPU/HTCondor qualification and several scientific/operational issues remain.

## 1. Checkpoint access: confirmed by an actual download

Repository path:

```text
next_runs/checkpoints/zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz
```

Our [materialized copy](../../data/EXTERNAL_ARTIFACTS.md) is **1,342,179,026 bytes**. Its complete SHA-256 matches the committed LFS pointer:

```text
c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a
```

File-header inspection confirms complex128 electric fields of shape `(3,256,256,256)`, density and velocity-response fields of shape `(256,256,256)`, and time **300000**. Saved work is 3.344991281718685 and loss 3.299419723847268 in repository units. This verifies bytes and metadata, not solver replay.

`.lfsconfig` deliberately excludes this object from ordinary pulls. Gab's selective command is:

```sh
git lfs pull --include="next_runs/checkpoints/*" --exclude=""
```

Git LFS is unavailable in our current shell. We fetched the same commit-pinned object through GitHub's LFS media endpoint and checked it against the pointer. The original checkout remains unchanged, including its pointer file. A future isolated run checkout must receive our copy at the driver's expected path; the driver will not find `Expensive_Runs/inputs` automatically.

Evidence: [verification receipt](../../data/EXTERNAL_ARTIFACTS.md), [retrieval script](checks/fetch_z3long_checkpoint.py), and [file inventory](FILE_AVAILABILITY.json). The previous 175 compact NPZ references are unchanged in this commit and match the previously hash-verified review snapshot. There are now **176 locally available LFS-path counterparts**, including Z3long.

**New dependency qualification:** E0 adds conditional retrospective recomputation of old P1/H3 energy residuals from particle checkpoints. Those two states are not supplied by this update. They are not needed for E0's new short test or E1–E4, which start afresh, but may be needed for that historical reanalysis. See [FILE_REQUIREMENTS.md](FILE_REQUIREMENTS.md). The earlier single-file statement applied to the old plan, not this newly added conditional task.

## 2. Sources and wider project state

Frozen sources and documents are in [handoff/2026-12-29_9c3a9d7](../../data/EXTERNAL_ARTIFACTS.md): [SUMMARY](../../data/EXTERNAL_ARTIFACTS.md), [next-runs overview](../../data/EXTERNAL_ARTIFACTS.md), [RUN_PLAN](../../data/EXTERNAL_ARTIFACTS.md), [test report](../../data/EXTERNAL_ARTIFACTS.md), [diff](../../data/EXTERNAL_ARTIFACTS.md), and [inspection manifest](../../data/EXTERNAL_ARTIFACTS.md). Unlike the previous documentation-only update, this revision changes the solver and drivers.

| Component | Contribution and remaining boundary |
|---|---|
| Gab's repository | Substantial absorption in the tested fluid models remains well supported: direct slow 2D work about 0.573 of the linear reference, hold estimate about 0.56. This revision prepares future experiments; it does not add their production results. |
| [Reviews_of_Gabs_Work](../../data/EXTERNAL_ARTIFACTS.md) | Chronological reviews, raw-data checks and [ranked critiques](../context/2026-12-29/CRITIQUES_AND_NOTEBOOK_GUIDE.md). Several operational critiques are addressed here; normalization, profile, physical and observable qualifications remain. |
| [Independent_Validation_Campaign](../../data/EXTERNAL_ARTIFACTS.md) | Nineteen parent questions; substantial bounded matching, solver, response, expansion and kinetic-reference work. The five active parent questions remain open; no complete independent cosmological pipeline is established. |
| [Analytic_f](../../data/EXTERNAL_ARTIFACTS.md) | Conditional response-area theorems and calibrated closures, not a universal kinetic deposit. The general mean-field bound does not prove the separate clipped-input constraint guarantee. |
| [Sweep_Discrepancy_Investigation](../../data/EXTERNAL_ARTIFACTS.md) | Its recorded 22-job closeout establishes preparation, ion-state, sink and finite-window sensitivities. Extending an endpoint can reverse a preparation contrast. These results motivate matched histories and completion tests. |
| End-to-end example | The [baseline placeholder](../../data/EXTERNAL_ARTIFACTS.md) still awaits a selected physical configuration and observable. Plasma runs do not supply FIRAS visibility, an IGM likelihood or CMB anisotropy response themselves. |

Gab's improvement over Li concerns integration across the nonlinear absorption band, not superior solver accuracy alone. The weak HHS swept discrepancy remains unresolved. The corrected Hubble constant and heating-drive scaling are retained.

## 3. Revised run package

Costs are upstream A100 estimates, not local benchmarks or queue guarantees.

| Family | Revised scope | GPU-hours | Readiness |
|---|---|---:|---|
| **L1, priority 1** | Staged heating at effective A=3.3, 10, 30; optional 100; heated and temperature-ratio controls. First compare dt=2/1. | 21–41 | Staged phase, shift reference, stage checkpoints and timestep-specific filenames implemented. Physical interpretation still needs matched controls. |
| **B1+B2, priority 1** | Six negative-side 3D holds plus two hot positive-side holds, N=256, L=512. | ~57 | Eight jobs submitted after GPU qualification; local wrapper adds restart and full ledgers around unchanged reference physics. 3D area analysis and scientific acceptance remain pending. |
| **D, priority 1** | Timestep/temperature-refresh convergence first, then twins near D=15/43 and shifted cases. | ~18 | Convergence cases and twins registered. Shifted D2/D3 cases await measured twin heating. |
| **E0–E3, now priority 1** | Consistent PIC energy accounting, then two P1 seeds and one H3 seed. | ~67 | Seed support implemented; E0 work and GPU qualification outstanding. Conditional historical reanalysis may need two further states. |
| **A, priority 2** | ZA40 seeds and smooth-start controls; conditional slow repeat. | ~30 | Cases and envelope implemented in forcing and work diagnostic. |
| **C, priority 2** | Weaker-drive crossings at A about 12. | ~50 | Registered, not run; completion, resolution and seed qualifications remain. |
| **L2, optional** | Fixed weak drives 1e-6 and 3e-7. | ~120 | Registered, not run. |
| **B3, optional** | Direct 3D crossing, A about 8.5, possible extension. | +17–23 | Registered; first optional 3D check recommended by Gab. Not an asymptotic measurement. |
| **B4, optional** | Third 3D drive or larger-box comparison. | ~+25 | Final configuration outstanding; N=384 needs 80 GB per handoff. |
| **E4, optional** | Doubled particles or finer timestep. | ~+38 | Doubled-particle case registered; memory/performance qualification needed. |

The [new 3D threshold calculation](../../data/EXTERNAL_ARTIFACTS.md) gives x=-1.019 in 3D linewidth units. B1 now brackets it at **-1.12, -1.07, -0.92, -0.82, -0.60, -0.40**, for durations **150000, 150000, 300000, 250000, 200000, 200000**. This replaces four points all inside the estimated threshold and gives slowly igniting states longer to settle. These linear predictions still require nonlinear verification.

B2 is required at x=+0.5/+1 for 300000 each. With B3 optional, the minimum package's 3D limit rests on a hold reconstruction, without a direct slow 3D crossing for comparison. Gab now acknowledges this limitation explicitly.

## 4. Feedback incorporated and remaining issues

### Changes confirmed by source inspection

- L1 now compares the pilot expectation to **c_core+c_wing**, acknowledging the stage-2 cap near 1.8 on c_core. Both quantities and stage records are saved. The dt=1 pilot has a distinct filename; there is no timestep filename collision.
- Thermal convergence is included: L1 varies dt; D separately varies dt and theta_tol, initially targeting changes below 3% in the specified observables. Production tests remain pending.
- Both production drivers now exit nonzero when a selected case fails.
- Production, accumulated-shift and staged drivers record checkpoint time/count and reject mismatched new pairs. Legacy partial files warn and remain accepted. This detects common torn pairs; it is not a transactional multi-generation archive.
- Loader tolerances, dt/seed comparisons and join/time-order checks improve. Some checks remain conditional on metadata presence.
- Per-case PIC seeds, forcing/work envelope, switchable shift reference, 3D hold options and many production labels exist. D shifted cases and 3D area analysis remain outstanding by design.

### Remaining qualifications before launch

1. **L1 analysis still compares unlike quantities in one paragraph.** Although the pilot uses the sum, the analysis instruction still compares c_core alone to an untruncated quasi-static value near 2.5. Match endpoints and observables. Forced stage-3 exit is not identical to a purely heat-driven exit; excluding approach heating does not prove conservative bias when preparation also changes.
2. **Actual self-sweep rate is kappa*P_loss.** The handoff still writes kappa*P_in. The solver heats from loss; equality requires negligible changing wave storage. Measure both and qualify the target effective adiabaticity.
3. **Generic heat closure still omits cooling.** For D use `C*(theta-1)+Q_cool-Q_loss`, or initial-state differences, and a suitable nonzero normalization. Euler temperature stepping versus trapezoidal loss does not justify a universal 1e-6 tolerance. Define tolerances using refinement. Distinguish total shift/linewidth 24.9 from the helper's per-temperature sigma.
4. **The upstream B1/B2 drivers remain non-restartable; the local launch now addresses this.** [The B wrapper](B/software/run_b.py) adds atomic state/history checkpoints and full work/loss ledgers; bounded reference equivalence and actual HTCondor relaunch passed. The inherited hot-state counters are preserved, with additional local differences for budget checks. Holds still need stationarity tests, not sweep-tail tests. The short pilot's relative local residual was 1.323e-3; final-production energy acceptance is still pending, not certified by the functional qualification.
5. **L1 cap/quiet outcomes need explicit scientific failure handling.** The cap is called a failed run in documentation, but the code proceeds to exit/save without a failure exit status. Record scientific status independently, exclude unqualified outcomes from calibration and retain useful state. A quiet preparation does not test the intended turbulent slide.
6. **Heated restart equivalence remains qualified.** Resume rebuilds operators at checkpoint temperature, not the uninterrupted run's previous refresh state. Gab documents differences that turbulence can amplify. Test integrated observables at the intended checkpoint/eviction cadence.
7. **E0 is an investigation, not a guaranteed correction.** Filter/energy mismatch is a plausible contributor to the 4.9% residual, not an established sole cause. Derive a discrete work identity with unchanged dynamics. Final checkpoints cannot recover an unsaved integrated work history. Overlap with seed scatter alone does not prove a kinetic systematic absent.

The published-bound normalization, heated-profile shape, physical thermalization and observable-forward-model issues remain distinct. Additional calibration points do not validate a full rectangle or make clipped outputs physical lower bounds. The handoff's illustrative bad-outcome bounds remain conditional scenarios.

## 5. Test evidence and local readiness

The upstream [test report](../../data/EXTERNAL_ARTIFACTS.md) covers CPU default behavior, new options, driver failures/resumes, staged transitions, 3D options and registry tags. These are **Gab's reported results**, not tests executed in this update. They do not qualify the PIC on a GPU or production-length accuracy.

For later independent old/new regression, pin the baseline: `_sandbox.py` uses `git show HEAD:path`. After committing the changes, HEAD versus a clean working tree compares the new version to itself. Use **fb7e6ca**, before the solver changes, for the default-preservation comparison.

Previous local observations still apply: HTCondor is available, Gab's wrapper targets Slurm, and the login interpreter lacks the scientific/GPU modules. The earlier pool query failed DNS resolution inside this session; it did not establish an absence of GPUs. No new environment/queue qualification was performed. Checkpoint retrieval succeeded through authorized network access outside the restricted sandbox, without cluster resources.

Upstream memory guidance remains 40 GB for baseline and 80 GB for optional N=384 3D. Measure host/device peaks and FFT/particle workspace. Use isolated scratch, durable restart generations and source/config/result provenance. Do not rebuild the global historical manifest against an incomplete raw archive. New planned registry entries are not completed results.

## 6. Budget and next sequence

| Scope | Upstream A100 hours | Continuous single-GPU occupation |
|---|---:|---:|
| New minimum L1+B1/B2+D+E0–E3 | ~165–185 | 6.9–7.7 days |
| Minimum plus A+C | ~245–265 | 10.2–11.0 days |
| Above plus L2, B3, B4, E4 | ~445–471 | 18.5–19.6 days |

The family sum for the minimum is 163–183 h; 165–185 is Gab's rounded package budget. An illustrative 30% contingency gives **215–241 GPU-hours**; this is not a measured uncertainty interval. Queue time, setup and analysis add elapsed time. Parallel GPUs cannot remove E0/pilot/twin dependencies. Hold repetition after eviction, thermal operator rebuilds and L1 termination can alter costs. NERSC's quarter-node charging convention does not apply automatically here.

After runs are requested:

1. Assemble an isolated GPU runtime/checkout with verified input objects. Resolve heat-ledger, L1 outcome and B restart policies; pin regression baselines.
2. Qualify GPU behavior, energy accounting, transfers and restart. Implement E0 and complete thermal convergence pilots before interpreting production results.
3. Release the conditional L1 ladder, B1/B2 with stationarity checks, D twins then shifted cases, and kinetic seeds after E0. State each calibration domain explicitly.
4. Add B3 first among optional 3D checks; choose A/C/L2/E4 from the uncertainty relevant to the intended claim.

**Execution update:** the B1/B2 batch passed its functional qualification and all eight jobs were released to the scheduler on December 29, 2026. The [B campaign record](B/README.md) and [status snapshot](B/STATUS.md) supersede the pre-launch observations above for B. Expected production work is about 57.5 A100 GPU-hours, excluding setup/checkpoint overhead and queue time. Historical reviews/campaigns and the GitHub checkout remain unchanged. Production scientific outcomes, final budget checks, stationarity and the 3D line-area reconstruction remain pending.
