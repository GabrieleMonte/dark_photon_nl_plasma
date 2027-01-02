# Review reading order and chronology

Start with the current [summary](../SUMMARY.md), then the [January 2 audit](campaign/Progress_Reviews/2027-01-02/REVIEW.md). Read the [December 31 all-family review](campaign/Progress_Reviews/2026-12-31/REVIEW.md) for A/B/E, whose results were not superseded by the later L1/D rounds.

| Record | Why it matters |
|---|---|
| [December 30](campaign/Progress_Reviews/2026-12-30/REVIEW.md) | First cross-family audit and release of the original hot twins. |
| [D1 failure review](campaign/Progress_Reviews/2026-12-30_held_job_review/REVIEW.md) | Temperature-dependent ion RK4 instability, failed prefix and guarded recovery. |
| [December 31](campaign/Progress_Reviews/2026-12-31/REVIEW.md) | Completed A/B/E results and unresolved heated accuracy. |
| [December 31 evening](campaign/Progress_Reviews/2026-12-31_evening/REVIEW.md) | Manufactured damping/thermal probe and the telescoping heat-closure identity. |
| [January 1](campaign/Progress_Reviews/2027-01-01/REVIEW.md) | Four-seed L1 comparison; close means do not certify 3% precision. |
| [January 2](campaign/Progress_Reviews/2027-01-02/REVIEW.md) | A10 result, matched D3 matrix, spatial warning and decision to launch only A30. |
| [December 29 context](context/README.md) | What was criticized before the run campaign, including issues Gab subsequently fixed. |

The chronological documents preserve decisions at their original dates. Statements such as “queued,” “no jobs submitted,” or “checkout unchanged” describe those dates, not today's handoff. Source/status/configuration JSON and executable source files are copied as provenance. Copied Markdown hyperlinks have been adapted to the handoff; unavailable raw targets point to the external-artifact guide. The copy manifest records their original bytes, while the package manifest records the delivered bytes.

Use the new [portable analysis](../python/reproduce.py) and [notebook](../notebooks/00_campaign_overview.ipynb) to reproduce the delivered results. Original archived analysis and scheduler scripts retain their original campaign-relative or absolute paths; they document how the work was performed and are **not portable launch commands**. Do not run a copied submission script without adapting the site paths/resources and requalifying it. No heavy fields, native checkpoints or vendor binaries are included in this archive.
