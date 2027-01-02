# January 1: exploratory A10 pair and matched D3 matrix

**Completed and audited January 2:** all five jobs terminated normally and passed returned-product audits. The [January 2 review](../../Progress_Reviews/2027-01-02/REVIEW.md) releases only an exploratory A30 L1 pair and stops D production pending diagnostic redesign. The launch-era statements below describe this completed batch.

Launched after the [January 1 audit](../../Progress_Reviews/2027-01-01/REVIEW.md). User-facing date/time zone: January 1, 2027, America/Cordoba; scheduler receipts use UTC. This is an evidence-supported continuation under the user's authorization to audit completed jobs and launch justified follow-ups.

| Case | Job | GPU requirement | GPU / host / disk request, GB |
|---|---|---|---|
| D3_unshifted_twin_dt0.5_seed1 | **12944099.0** | Full H100 family | 15 / 16 / 40 |
| D3_unshifted_twin_dt0.25_seed0 | **12944100.0** | Full H100 family | 15 / 16 / 40 |
| D3_unshifted_twin_dt0.25_seed1 | **12944101.0** | Full H100 family | 15 / 16 / 40 |
| L1_1_A10_dt0.25_seed0 | **12944102.0** | A100 family, sufficient MIG allowed | 4 / 4 / 20 |
| L1_1_A10_dt0.25_seed1 | **12944103.0** | A100 family, sufficient MIG allowed | 4 / 4 / 20 |

[Saved status](STATUS.md) · [receipts](SUBMISSIONS.json) · [exact cases](planning/cases.json) · [release rationale](planning/SCIENCE_RELEASE.json) · [comparisons](planning/comparisons.json).

All request two CPUs and one GPU. Planning cost is approximately **51.2 A100-equivalent science hours**: 8+16+16 for D, 5.6+5.6 for L1, before qualification, transfers and queues. H100 runtime can be shorter. Hardware restrictions can delay scheduling. Compute caps are 24 hours for D3 dt=0.5, 48 hours for each dt=0.25 D3 job, and 24 hours for each L1 job. Caps/error exits preserve evidence and hold for review; no blind retries or automatic scientific downstream release.

## Scope and hardware control

D3 retains N=1536, L=3072, E_DP=3e-4, wdot=1e-8, t_cross=189600, the original endpoint 568800, C=0.012, relaxation=2e-4, zero shift, theta_tol=1e-4, Ti/Te=1 and initial sideband energy 1e-12. Only the named dt/seed and output tags change from the reference physical configuration. Combined with existing dt=0.5 seed 0, the three new jobs complete the minimal seeds 0/1 by dt=0.5/0.25 matrix.

D requires full H100-family GPUs because the existing dt=0.5 baseline used an H100, while the earlier dt=1/2 runs used H200s. The scheduler excludes MIG; the worker verifies its family and >70 GiB total device memory. The 15-GB figure in the table is the requested minimum, not a claim that this uses only a partition of the assigned GPU. Family matching does not guarantee identical board, driver, FFT plan or chaotic trajectory. All runtime metadata are retained.

L1 is a **limited exploratory first A_eff=10 pair**, at dt=0.25, N=256, L=512, dtheta=0.03 and switch detuning=-0.3. It uses the original derived kappa=0.00032055361015873013, C=328.5981813811889 and rel_shift=0.10533333333333332. The initial approach duration is 151680. Original stage, stall, endpoint and physical rules are preserved; the reference diagnostic cadence is 15 steps. These jobs use the A100 family to match the family of baseline seeds 0/1.

The four-seed pilot means agree closely, but do not establish 3% precision. These jobs do not mark that calibration accepted. A_eff=30/100, strong heating, shifted D runs and the large D1 refinement remain deferred. All runs start from fresh initial conditions. No completed/failed prefix is spliced in.

## Qualification

**79 bounded CPU/configuration checks passed:** 21 D, 12 L1, 19 ion-mode/guard, 11 stage-end/restart and 16 physical-parameter/reference checks. The A10 physical checks verify the kappa/capacity scaling and unchanged shift/stage rules, then compare shortened restarted trajectories with the reference while retaining the actual derived heat capacity and original initial noise. These are not physical ignition tests.

The [source-bound validation](qualification/local_validation.json), [configuration comparison](qualification/config_comparisons.json), [physical-parameter evidence](qualification/physical_parameters.json) and [prepared archive/deck checks](qualification/pre_submission_checks.json) record the checks. Reference solver/driver files are byte-identical to the prior batch and trace to commit `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. Adapter admission guards now allow the exact new cases; the physical equations and energy ledgers are unchanged.

Each job must pass a shortened actual-grid GPU run, forced checkpoint exit 85, real scheduler transfer/relaunch, hash verification, native-file reconstruction and exact comparison with a fresh frozen reference. The L1 preflight now carries A_eff=10; its normal active-heating test remains a deliberately shortened qualification fixture. D additionally runs the elevated-temperature resource and highest-retained-ion-mode tests at its actual timestep. Production starts only after gate evidence is written. Future restarts preserve the passed gate, thermal caches and, for L1, the stage-loop position.

The inherited D ion guard checks current and cached-operator temperatures every step and stops at 80% of the relevant retained-mode linear RK4 limit. It does not establish nonlinear accuracy, change the equations or silently adapt dt. No new spectral estimator is added; native snapshots remain available for the eventual spatial audit.

## Review decisions after completion

For D, compare all four members of the H100-family matrix, including wave budget (<0.1% target), f, thermal history, endpoints and runtime provenance. Two seeds do not determine an accurate ensemble error. A passing ledger alone cannot release shifted cases. Treat any persistent discrepancy as a reason to review numerical/thermal/spatial/statistical assumptions, rather than indefinitely halving dt on a single seed.

For L1, retain both A10 seeds and compare them with the full A3.3 four-seed baseline and with their same-seed baseline counterparts. Label unequal ensemble sizes and uncertainty. Check stage preparation/end, energy budget and completion, and retain core/wing separation. Do not claim a precise rate effect or update final bounds merely from two completed trajectories. No higher rung is released automatically.

## Organization and eventual GitHub handoff

The standard layout is preserved: `software/`, `planning/`, `qualification/`, `operations/`, `runs/<case>/attempt001/` and `handoff/`. Each attempt has frozen config, input archive, manifest/deck, receipt and later collected logs/results. Heavy archives/checkpoints remain on staging; source, decisions, qualification and compact metrics are separate.

Use `python operations/collect.py` to update status, then `python operations/build_handoff_index.py` to update the lightweight inventory. The latter does not copy, delete or publish anything. Runtime/container/vendor dependencies and omitted or optional artifacts are indexed. Read [the project handoff guide](../../GITHUB_HANDOFF.md) and [batch notes](../../../../data/EXTERNAL_ARTIFACTS.md). Scheduler paths are the actual site paths and need adaptation/requalification elsewhere. Gab's checkout is unchanged.
