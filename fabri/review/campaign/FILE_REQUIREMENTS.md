# File requirements: revised handoff at 9c3a9d7

**Updated December 29, 2026.** Replaces the f0af313 inventory, preserved under `history/f0af313/`. No simulations or jobs were launched.

## Z3long: now available and verified

Repository path:

```text
next_runs/checkpoints/zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz
```

We downloaded [the actual checkpoint](../../data/EXTERNAL_ARTIFACTS.md), verified **1,342,179,026 bytes** against SHA-256 **c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a**, and checked the expected 256-cubed shapes and time 300000. [Verification receipt](../../data/EXTERNAL_ARTIFACTS.md).

No separate transfer from Gab or regeneration is needed for B2. The original checkout still has a pointer; stage our copy into the future isolated run checkout's expected path. `.lfsconfig` excludes the object from ordinary pulls. Gab's selective command is `git lfs pull --include="next_runs/checkpoints/*" --exclude=""`.

The 175 older compact reference NPZ paths retain the identifiers/sizes of our previously hash-verified snapshot. [FILE_AVAILABILITY.json](FILE_AVAILABILITY.json) records all **176** locally available counterparts. Source, registries, notebooks and the manifest are in the repository.

## Complete revised dependency inventory

| Proposed work | Historical initial-state requirement |
|---|---|
| L1-0 through L1-5, dt pilot, finite-R/switch alternatives, optional effective A=100 and temperature-ratio scan | None; generate noise and preparation locally. |
| B1 six holds and longer repeats | None; generate ramp states locally. Driver currently lacks resume. |
| B2 both hot holds | **Verified Z3long checkpoint above, now available.** No old partial-diagnostics file is needed to initialize these new experiments. |
| B3 optional crossing/rate/box variants and extensions | None; extensions use newly generated checkpoints. |
| B4 third drive or larger-box comparison | None. |
| D convergence, twins, shifted cases, seed and box variants | None; our new twins determine the shifted parameters. |
| A1/A2 seeds and start controls | None. |
| C1/C2 and seed/start variants | None. |
| L2-1/L2-2 | None. |
| E0 new short diagnostic qualification | None; generate particles for the test or P1 prefix. |
| E1–E3 and optional E4 | None; generate particle loading locally. |
| **E0 retrospective P1/H3 reanalysis, conditional** | **May need two additional old checkpoints, below.** |

## Newly added conditional E0 historical-data request

The revised plan says to recompute old P1/H3 residuals from their stored checkpoints **if the new diagnostic allows it**. Their compact tables and selected distributions do not supply all positions, velocities or Fourier charge modes. Expected paths, inferred from current manifest tags and the driver naming convention:

```text
/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw/espic/esp2d_Edp1e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0.ckpt.npz
/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw/espic/esp2d_Edp3e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0.ckpt.npz
```

These are **not among the committed/materialized inputs reviewed here**. Their remote existence, sizes and accessibility have not been verified; no transfer was attempted. They are unnecessary for the new experiments, but would be needed to attempt a compatible endpoint diagnostic on Gab's exact original states. Checksums and provenance should accompany any later transfer.

Choose the diagnostic first. A final state cannot reconstruct an unsaved time-integrated particle-work history. A state-based energy diagnostic also needs a consistent initial energy reference; replacing a final energy value alone need not repair the historical ledger.

**All fresh simulations now have their historical inputs available. The new conditional retrospective part of E0 may need these two further files.** The earlier statement that only one missing file was needed described the previous plan, before this historical reanalysis was added.

## Remaining work

GPU/runtime qualification, HTCondor portability, E0 implementation, D shifted parameters after twins, and 3D area analysis remain. Most previously missing staged/envelope/seed support is now implemented upstream. See [STATE_OF_AFFAIRS.md](STATE_OF_AFFAIRS.md).

The full historical raw archive is unnecessary for the fresh experiments and comparison with compact reference products. A complete historical raw-to-table rebuild or arbitrary exact-state replay would be a broader task.
