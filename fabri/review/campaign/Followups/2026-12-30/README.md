# Follow-ups released by the December 30 review

**Latest review, December 30 around 12:30 UTC:** The four L1 follow-ups have completed. D1 12923288.0 failed numerically, was archived and removed, and is replaced by fresh dt=1 job **12930249.0**. B2 dt=1 and the D3 twin remain queued. A further L1 dt=0.5 seed 1 check is submitted as **12930250.0**. See [the current review](../../Progress_Reviews/2026-12-30_held_job_review/REVIEW.md), [recovery batch](../2026-12-30_0915/README.md), and [saved status](STATUS.md).

The following is the historical launch record; its initial status and probe limits have been superseded where described above.

Authorized by the user's request to review all submitted labels and launch next runs
supported by completed results. Read the [all-campaign review](../../Progress_Reviews/2026-12-30/REVIEW.md)
for evidence and the distinction between numerical completion and scientific acceptance.
Date/time zone for this record: America/Cordoba. Receipts use UTC.

**Seven jobs submitted**, with an independent GPU/native-restart preflight inside each
job before production. [Saved status](STATUS.md), [submission receipts](SUBMISSIONS.json),
[scientific release decisions](planning/SCIENCE_RELEASE.json),
[exact case definitions](planning/cases.json).

At the final review snapshot, **L1 dt=0.5 seed 0 had passed its actual GPU/native-restart
preflight and entered production**. The other six follow-ups were queued; none was held.
See the timestamped status snapshot for subsequent observations.

| Case | Job | Change / dependency | GPU / host / disk request, GB |
|---|---|---|---|
| D1_unshifted_twin | 12923288.0 | Committed N=3584, L=7168, C=0.0027; D0 passed | 39 / 32 / 80 |
| D3_unshifted_twin | 12923289.0 | Committed N=1536, L=3072, C=0.012; D0 passed | 15 / 16 / 40 |
| L1_0_A3.3_dt0.5_seed0 | 12923290.0 | Further timestep refinement after 8.2% c shift | 4 / 4 / 20 |
| L1_0_A3.3_dt1_seed1 | 12923291.0 | Seed comparison at the finer timestep | 4 / 4 / 20 |
| L1_5_TiTe0.5_seed0_dt1 | 12923292.0 | Refine failed fixed-control energy budget | 4 / 4 / 20 |
| L1_5_TiTe1_seed0_dt1 | 12923293.0 | Identical refinement of the matched control | 4 / 4 / 20 |
| B2_x+1.00_dt1 | 12923294.0 | Refine the 0.20% local energy residual | 39 / 24 / 40 |

Each requests one A100/H100/H200 GPU and two CPUs. Requests of 39 GB exclude MIG;
smaller requests admit suitable partitions. D/B use the long-job class, L1 the short
class. Using upstream A100 estimates, the two twins cost about 9.6 hours, the B refinement
about 14 hours, and the four L1 checks roughly 3 hours: **about 27 GPU-hours**, plus
qualification/checkpoint overhead and queues. Local H100/MIG timings can differ greatly.

## Implementation and qualification

The solver and original driver copies under `software/<family>/reference/` are byte-identical
to their parent campaigns. D/B/L1 equations and physical parameters are unchanged except
for the explicitly named experimental changes. The local adapters only expand their
configuration validation to admit these cases. B explicitly permits dt=1; it retains
the original physical diagnostic interval of 20 and checkpoint-chunk interval of 4000
by using 20/4000 steps. It reloads the same hash-verified 1.342 GB Z3long state, preserving
the inherited ledgers and resetting only time, just as before.

**39 CPU checks passed at the new settings**: 12 for D, 22 for L1 and five for B.
They compare resumed outputs to fresh executions of the frozen drivers/model, check
state/history/snapshots as applicable and reject wrong configuration hashes. Generated
native files are deliberately removed before resuming, testing their reconstruction
from the atomic checkpoint. The small CPU grids do not qualify GPU resources or physics.
Evidence is in [qualification](qualification), including the
[source-bound validation](qualification/local_validation.json) and
[prepared-input checks](qualification/pre_submission_checks.json).

Each submitted job runs a short test at its **actual production grid and new timestep**:

1. Execute the wrapper to a checkpoint, hash the atomic restart, then exit 85.
2. Let HTCondor transfer/relaunch the job; verify the restart hash and finish the test.
3. Compare the resumed fields and histories to a fresh uninterrupted reference on that
   GPU. Require exact equality in these deterministic fluid tests.
4. For D, additionally allocate/update operators at theta=100 (D1) or 35 (D3), evolve a
   short noisy state, require finite diagnostics and over 2 GiB free device-memory margin.
5. Write `preflight.json`, then start the real experiment from its original initial state.

The D test uses the actual new heat capacity and unshifted physics on a shortened
1200-unit window. The L1 tests use the already-qualified short stage schedules; they
are not physical ignition measurements. B uses the real hot-state checkpoint. These
checks are implementation/resource gates, **not** large-box or thermal convergence tests.
A failed gate holds the job before long production. No scientific release depends on
pretending the hot resource probe validates a final twin.

The checked preflight state is stored under `resume/preflight/`; production under
`resume/production/`. Native files are reconstructed from the atomic state after a
relaunch. Temporary full-field preflight files are removed only after their comparisons
pass; compact results, hashes and qualification evidence are retained. Subsequent
production checkpoints preserve thermal operators/stage control state as in the parent
adapters. A transferred `resume/PREFLIGHT.json` prevents repeated qualification after
ordinary production restarts. No checkpoint is used to reseed a trajectory.

The existing B vendor archive and scientific container are reused and recorded in
every manifest; actual device/runtime versions are returned. D1's compute cap is 36
hours, D3's 12; L1 has six/four hours for the staged refinements and two hours per fixed
control; B has 18 hours. Caps are checked at checkpoint boundaries and retain failure
evidence, not accepted truncated output. Native transfer costs are extra, and eviction
can lose work since the last successful transfer.

## Results and subsequent decisions

Per-attempt archives, source hashes, submit decks and receipts are under
`runs/<case>/attempt001/`. Returned `results_<job>_0.tar` contains full production
state/native products plus the compact `result.npz`, `status.json`, runtime and preflight
evidence. The collector extracts only small products. Native basenames are preserved
inside isolated case folders; exporting new dt=1 fixed controls must not overwrite Gab's
old dt=2 files with the same basename.

D twins must be reviewed for complete absorption, wave/heat budgets, actual heating and
spectral/box adequacy before calculating the shifted cases. L1 requires dt=0.5 versus dt=1
and the extra dt=1 seed before the slow ladder. Fixed Ti/Te controls need numerical and
stationarity review before interpreting their linewidth difference or launching a scan.
The B refinement must assess local energy accuracy and stable mean power, allowing for
chaotic trajectories; one refined hold does not certify all detunings.

No new A or E job, slow L1 ladder, shifted D case, B extension, C run, or optional
L2/B3/B4/E4 study is included. Those decisions remain explicit in the linked review. Existing
campaign inputs, attempts and jobs remain intact.

Refresh this batch from the project root with:

```bash
python3 Expensive_Runs/Followups/2026-12-30/operations/collect.py
```

Live scheduler files are under
`/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/Followups/2026-12-30/`.
Do not relaunch an existing receipt without reconciling queue, logs and returned output.
