> Historical assessment of commit `791afea`; several findings were corrected in `99e5f3b`. Read [the context guide](../../README.md) before interpreting these as current defects.

# Checks, provenance and reproduction

## Scope of execution

This review submitted **zero scheduler jobs** and did not evolve a new production plasma. It executed raw-data reconstructions, all current notebook analysis and targeted reduced-response calculations. The expensive new window, hold, reversed and heated plasma runs were Gab's archived work; reanalyzing them is not an independent rerun of their dynamics.

All outputs are under `Full_Pipeline/Dec_29`. Gab's checkout and the campaign were left unchanged. Earlier implementation and matched-solver checks are explicitly inherited after source/data identity checks, not counted as newly executed tests.

## Snapshot

`prepare_snapshot.py` archives the exact commit, verifies a clean original checkout, materializes LFS content and saves chronology/diffs/notebook text. Existing verified objects are reused by content; only new objects are retrieved from exact-commit GitHub media paths. The ordinary sandbox could not resolve the network host; the authorized download was retried with network-capable execution and completed. There was no approval rejection.

| Item | Result |
|---|---|
| Local HEAD reviewed | `791afea404646b6ce4be9aabfbc6479b198e0389` |
| Previous reviewed HEAD | `f89d78a85d48152d4488f3f04962fe50ede28179` |
| LFS paths / distinct objects | 175 / 153 |
| Total materialized path bytes / unique content bytes | 508,208,771 / 456,300,619 |
| New distinct LFS objects relative to old cache | 51 |
| Changed production tables / manifest | 0 / 0 |
| Original checkout modified | No |

Evidence: [snapshot metadata](../evidence/snapshot.json), [LFS objects and provenance](../evidence/lfs_retrieval.json), [unchanged core](../evidence/unchanged_core.json), [code delta](../evidence/science_code.patch). The external raw checkpoint archive remains unavailable; no full raw-to-table provenance certification is claimed.

## Executed checks and outcomes

| Check | Result and boundary | Evidence |
|---|---|---|
| All new distinct time series | 51/51 finite arrays and increasing time; one unheated control intentionally has scalar C = infinity. Final wave-budget residual maximum 9.18e-4 of input. | [all_new_series.json](../evidence/all_new_series.json) |
| Extended/reversed crossings | 13 indexed cases independently normalized. Five matched 1D prefixes agree at identical times to 3.18e-9 in f; strict 2D join parameters agree. | [extended_sweeps.json](../evidence/extended_sweeps.json) |
| Holds and long histories | Independent f = 0.55934048, error = 0.05469686; helper differs by 3.1e-7. State/box/trend qualifications retained. | [holds_profile.json](../evidence/holds_profile.json) |
| Quiet scan points | Compared with exact finite-time coherent beat, without interpreting signed finite means as dissipation. | [quiet_scan_beats.json](../evidence/quiet_scan_beats.json) |
| Hubble conversion | Current H0 differs from exact 100 h km/s/Mpc by 6.39e-6 relative. Historical factor corrected. | [hubble_fix.json](../evidence/hubble_fix.json) |
| Notebook replay | **11 notebooks, 207 code cells, zero execution errors.** Analysis is executed; rendering/output saves suppressed. | [notebook_execution.json](../evidence/notebook_execution.json), [log](../../../../data/EXTERNAL_ARTIFACTS.md) |
| Corrected implicit heating root | At five redshifts, substituting corrected inputs gives deposit/budget within 0.00124 of unity. | [bound_root_checks.json](../evidence/bound_root_checks.json) |
| Published-curve anchor sensitivity | At z = 1e5, relative F changes +2.8% for MW and -20.1% for Arias. | [bound_anchor_sensitivity.json](../evidence/bound_anchor_sensitivity.json) |
| Profile alternatives | Default-grid sensitivity to omitted noisy wings and a jump-preserving hold-shaped profile; no alternative adopted as calibrated truth. | [profile_sensitivity_refined.json](../evidence/profile_sensitivity_refined.json) |
| Numerical refinement of exploratory monotonicity tests | Apparent coarse-grid non-monotonicity largely disappears; narrow near-θ=1 balances remain resolution-sensitive. | [monotonicity_refinement.json](../evidence/monotonicity_refinement.json) |
| General clipped-limit claim | Positive-input API counterexample gives F_lower = 1.13132 > F = 1.10880. Sampled cosmological ordering does not reverse. | [clipping_api_counterexample.json](../evidence/clipping_api_counterexample.json) |
| Lyman-alpha reduced-model ODE | Frozen-profile bound F ≈ 19.9; temperature-dependent width ≈ 25.1 at z = 4; refined budget check agrees to 3e-8. This is not a kinetic or likelihood result. | [lya_model_check.json](../evidence/lya_model_check.json) |
| Campaign/comparison provenance | 648/648 campaign inputs and 25/25 prior comparison artifacts unchanged; 86 attempt directories. | [task-3 verification](../../../../data/EXTERNAL_ARTIFACTS.md) |

The notebook replay retains numerical cell code, including PDF vector-curve extraction. Only rendering/display and the PDF-to-PNG temporary rendering block are omitted. A Python 3.9 `tomllib` compatibility shim uses the already installed TOML parser without modifying repository source. Notebook 01 consumes stored validation evidence; replaying it is not a claim to rerun every original validation simulation. The current HHS numerical comparisons and cosmological results reproduced their stored printed values.

Scripts use the existing December 27 review runtime: Python 3.9, NumPy 2.0.2, SciPy 1.13.1 and Matplotlib 3.9.4. CPU thread counts are capped for these local checks. The snapshot's generated Python caches are review-runtime artifacts, not changes to Gab's Git checkout.

## Coverage of the scientific implementation

| Area | Review treatment |
|---|---|
| Base Zakharov, heated subclass, ES PIC | Current source identity checked; earlier ground-up derivation and independently executed tests carried forward. New parameter/domain claims reassessed. |
| Entity generator, collision extension, decks/build recipes | Unchanged in the Git delta; earlier implementation/provenance qualifications retained. Updated HHS interpretation and numerical extraction reviewed/replayed. |
| New analysis helpers | Read directly; raw normalization, join parameters, quiet response, holds and area independently reconstructed. |
| Cosmological module | H0 independently converted; remaining assumptions traced to the local dictionary and budget. |
| Implicit feedback solve | Drive scaling re-derived; model-budget residual, anchor, profile, clipping and grid sensitivities tested. |
| All 11 notebooks and final summary | Read/extracted and analysis replayed; changed scientific conclusions compared with data and previous review. |
| Both analytical notes | Existing conditional identities retained; new corrections, actual ignition mismatch and open questions assessed. |
| New internal review scripts/logs | Scientific drivers, model definitions, data settings and findings inspected as supporting records. Not all archived developer tests re-executed; prose “pass” statements are not treated as our own executions. |
| All old 87 tables | Content equality with the earlier independently audited tables verified; no redundant reconstruction counted as new evidence. |
| Literature | Primary papers checked for the duration assumption, HHS thermal/cooling discussion and interpretation of the swept panels; repository-supplied PDF/data comparison replayed. |

## Reproduction commands

Run from the project root. The materialized snapshot is already present. The scripts write only their review outputs.

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
review_python=Full_Pipeline/Dec_27/Review_of_Existing/01_Gab_Repository/runtime/bin/python
review_dir=Full_Pipeline/Dec_29/Review_of_Existing/01_Gab_Repository

"$review_python" "$review_dir/checks/audit_updated_data.py"
"$review_python" "$review_dir/checks/replay_notebooks.py"
"$review_python" "$review_dir/checks/check_response_models.py"
"$review_python" "$review_dir/checks/refine_response_checks.py"
"$review_python" "$review_dir/checks/make_review_figure.py"
python3 Full_Pipeline/Dec_29/Review_of_Existing/03_Cross_Comparison/checks/recheck_inherited_evidence.py
```

The first response script deliberately saves exploratory coarse-grid results; the refinement script supplies the values used in the assessment. The original coarse monotonicity flags are retained to show why refinement was necessary, not as final evidence of physical non-monotonicity. The initial exploratory hold interpolation was corrected to preserve its ignition jump; the refined profile file is authoritative. Raw prefix comparisons use common stored times, avoiding spurious differences from interpolation/extrapolation. Review-script repairs were confined to this folder.

## Why no new production job was warranted for this review

Gab already supplied the useful long-window and reversed-rate discriminators. Repeating them would add little compared with checking their parameter bindings and arithmetic. A useful new kinetic or 3D job requires a chosen physical configuration, an uncertainty target and appropriate numerical controls; those decisions belong to the next scientific step, not a ritual rerun. The remaining immediate defects concern response calibration, analysis interpretation and observable mapping, for which the executed local calculations are more discriminating.
