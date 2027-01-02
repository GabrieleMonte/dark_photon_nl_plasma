# January 2: the exploratory L1 A_eff=30 pair

| Run | Job ID |
|---|---|
| L1_2_A30_dt0.25_seed0 | **12956104.0** |
| L1_2_A30_dt0.25_seed1 | **12956106.0** |


This batch follows the [January 2 audit](../../Progress_Reviews/2027-01-02/REVIEW.md). Only the original handoff's A_eff=30 seeds 0/1 are released. D production is stopped pending a controlled numerical/spatial diagnostic design; this directory does not contain D jobs.

Both runs use **dt=0.25, N=256, L=512, dtheta=0.03, switch detuning=-0.3**, A100-family GPUs and fresh initial conditions. The frozen reference derives kappa=3.5617067795414466e-5, C=2957.3836324307 and rel_shift=0.10533333333333333. Relative to A10, C grows by nine and kappa falls by nine; the stage/physical rules are unchanged. Approach duration is 151680. The unchanged reference's diagnostic-spacing rule yields 46 steps at A30, compared with 15 at A10. No production-stage cap, stall rule, heat ledger, physical solver or restart policy has been changed.

The question is whether the wing contribution and stage behavior continue to change beyond the measured A10 mean c=1.8763. **The stage-2 endpoint imposes c_core near 1.8 when reached.** A plateau in c_total must not be interpreted automatically as the physical self-detuning asymptote. Earlier timestep precision remains unresolved; this pair is exploratory, not an accepted 3% calibration or a final constraint update.

[Exact cases](planning/cases.json) · [science release](planning/SCIENCE_RELEASE.json) · [baseline paths and hashes](planning/comparisons.json) · [submission receipts](SUBMISSIONS.json) · [saved scheduler status](STATUS.md).

## Qualification and provenance

**39 bounded checks passed:** 12 configuration/reference/restart checks, 11 stage-end/restart checks, and 16 derived-parameter/physical reference checks. See [source-bound validation](qualification/local_validation.json), [configuration comparison](qualification/config_comparisons.json), [physical-parameter evidence](qualification/physical_parameters.json) and [prepared archives and scheduler settings](qualification/pre_submission_checks.json).

Reference files are byte-identical to the previous batch and trace to commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. The adapter's production admission guard now admits A30; test fixtures also exercise A30. Qualification retains the existing shortened active-heating fixture, plus a separate bounded test with the actual derived heat capacity and original noise. Neither is a physical ignition test.

Each submitted job must pass an actual-grid GPU/reference comparison, forced exit 85, real scheduler transfer/relaunch, hash verification and native-file reconstruction before production begins. Stage positions and thermal operator caches are preserved on restart. A failed preparation or quiet/capped stage must remain flagged; successful execution is not scientific acceptance.

## Resources and timing

Each job requests one A100-family GPU (at least 4 GB device memory; sufficient MIG allowed), two CPUs, 4 GB host memory and 20 GB disk. The checkpoint interval is 1800 wall seconds. Each has a **48-hour accumulated science-time cap**, retains state on failure, and holds for review on an error; there is no blind retry or automatic downstream release.

The handoff's original 4-hour estimate at dt=2 scales to **32 A100-equivalent science hours per run, 64 total**, before qualification, transfers and queues. Actual timings can differ substantially. A10 took about three science hours per seed on A100 MIG; extrapolating its stage-2 duration by the capacity ratio suggests roughly 12–14 hours per A30 job on similar throughput if both reach the endpoint in the same regime. Stalls and scheduling can invalidate that estimate. These are planning estimates, not promised finish times.

## Completion review

Retain both seeds. Compare A30 with both A10 seeds, alongside the four-seed A3.3 baseline with unequal sample sizes stated. Report c_core and c_wing separately, stage-end reason and turbulence at the switch, budgets, late work and physical/runtime metadata. Distinguish imposed endpoint behavior from an independently observed saturation. The A100 rung, heated A30 case and observational constraint updates remain deferred until a new review; the handoff's 10% trigger alone is not a confidence test.

## Handoff organization

The standard structure separates source, plans, qualification and compact summaries from heavy per-attempt archives. Refresh with `python operations/collect.py`, followed by `python operations/build_handoff_index.py`. The inventory does not copy or publish files. Heavy checkpoints, raw field states and tar archives remain on staging; compact histories require an explicit size/reproducibility decision before GitHub transfer. See [handoff notes](../../../../data/EXTERNAL_ARTIFACTS.md) and the [project guide](../../GITHUB_HANDOFF.md). Gab's GitHub checkout is unchanged.
