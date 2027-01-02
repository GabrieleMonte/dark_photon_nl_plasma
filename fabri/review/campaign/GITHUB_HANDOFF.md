# Preparing the expensive-run work for GitHub

This is a transfer plan, not a publication or repository update. All original archives
remain on staging. The GitHub checkout has not been changed by these campaign launches.

## What to carry over

- `STATE_OF_AFFAIRS.md`, dated reviews and their analysis scripts, metrics JSON and figures.
- Each campaign's README, exact case registry, scientific release decisions and comparison map.
- Frozen solver/driver source, thin scheduler adapters, qualification tests and their compact evidence.
- Submission receipts, input/source hashes, configurations, result summaries, runtime/preflight evidence and dated status snapshots.
- Selected compact diagnostic histories (`results/result.npz`) only after checking size and scientific relevance. These are useful for reproducing plots; they are separate from full field/particle states.

Preserve the dated directory layout initially so relative links, provenance and comparisons
remain understandable. Do not overwrite Gab's active solver with our frozen reference copy.
Any later deduplication should preserve the recorded source commit and hashes. Qualification
and numerical completion must remain distinct from scientific acceptance in the transferred notes.

## What stays outside ordinary Git

Full state/checkpoint NPZs, particle arrays, native snapshot archives, `input.tar`, returned
`results_*.tar`, the container image, vendor bundles, caches and large streamed logs remain
on staging or an explicitly chosen data archive. The new `.gitignore` excludes common heavy
formats by default; it does not delete anything, cap file sizes or affect already tracked files.
Review selected compact NPZs explicitly rather than force-adding entire output directories.

Record the retrieval path, size and available SHA-256 when a heavy artifact is omitted.
An omitted external artifact is a dependency, not a promise that the light package alone
can reconstruct full checkpoints. Source commits and seeds alone do not establish long-run
bitwise reproducibility across GPU hardware/runtime changes.

## December 31 accuracy tranche

The new batch is [Followups/2026-12-31_accuracy](Followups/2026-12-31_accuracy/README.md).
Its `handoff/files.json` inventories lightweight files with sizes and hashes;
`handoff/external_artifacts.json` records excluded runtime/archives and optional histories.
Refresh these with `python operations/build_handoff_index.py` from that batch before copying.
The index is a snapshot and does not copy or publish anything. Older batches should follow
the same inclusion policy when assembled for transfer.

The scheduler scripts deliberately retain the actual CHTC home/staging/container paths
used for these runs. They are provenance records, not site-independent launchers. Before
running at another site, adapt those path/resource/transfer settings and redo qualification.
Keep the original submitted manifests and decks intact alongside any portable replacements.

Before a GitHub transfer, review the staged file list and sizes, confirm relative links,
include the histories needed by analysis scripts (or document how to fetch them), and
preserve failed-attempt evidence in compact form. No heavy-file deletion or push is implied.

## Evening follow-up tranche

[Followups/2026-12-31_ensemble](Followups/2026-12-31_ensemble/README.md) uses the same lightweight-file/external-artifact inventory. Carry over the [evening review](Progress_Reviews/2026-12-31_evening/REVIEW.md), its unchanged-solver accounting probe and the predeclared matched-seed analysis plan with that batch. Machine dates may show January 1 UTC while the user-facing launch date is December 31 in Córdoba.

## January 1 progression round

[Followups/2027-01-01_progression](Followups/2027-01-01_progression/README.md) records the exploratory A10 pair and hardware-matched D3 matrix. Include the [January 1 audit](Progress_Reviews/2027-01-01/REVIEW.md), its four-seed statistics and compact-metrics-only plotting script. Keep the distinction between exploratory release and precision acceptance explicit in any transfer.

## January 2 audit and L1 A30 batch

Include `Progress_Reviews/2027-01-02` and `Followups/2027-01-02_l1_A30` in the eventual small-file handoff. The audit covers 45 completed trajectories and records why only the A30 pair was released. D remains uncalibrated; its strided-snapshot Fourier flags do not establish spatial convergence. Preserve these limitations and the L1 endpoint-design caveat alongside the numerical results.

The new batch contains exact cases, reference/adaptor sources, 39 bounded qualification checks, source/archive hashes, two submission receipts, status and a refreshed lightweight inventory. Its parent spatial-analysis script requires four archived D snapshot members, whose paths and member hashes are recorded in `analysis/comparisons.json`; those archives remain outside Git. No copy or push has occurred.
