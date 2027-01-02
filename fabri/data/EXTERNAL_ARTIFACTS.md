# Heavy artifacts retained on project storage

This handoff includes complete diagnostic histories and four selected spatial products through Git LFS. It deliberately excludes the full input/output tar archives, native restart states, particle arrays, vendor package bundles and the container image.

[external_artifacts.json](external_artifacts.json) gives each per-run archive's exact CHTC storage path and byte size. Input archives have the original submission SHA-256 where recorded. Returned archive hashes were not recomputed merely to transfer their index; a null hash means **not recorded**, not verified. Relevant snapshot members have separately verified hashes in [snapshots/manifest.json](snapshots/manifest.json).

The original archive root is:

```text
/staging/f/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs
```

These are restricted project-storage paths, not public download URLs. Gab would need a separately arranged transfer or authorized access to that storage for restart-level reproduction. The delivered notebook and main audit do not need it. Full native files cannot be reconstructed from compact diagnostic histories.

## Runtime and hot-start dependencies

The per-run manifests preserve the actual container path, recorded image hash, vendor hashes and source commit. The image was:

```text
/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif
```

Its recorded SHA-256 is `583123b9a5596bd75692b932b51b87f4a9122f1f8f67a3c2af4bd5546810b5eb`. This handoff does not redistribute the image or vendor binaries, and does not claim a fresh image rehash.

The original B2 hot-start dependency already exists in Gab's own Git LFS:

[Z3long final checkpoint](../../next_runs/checkpoints/zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz), approximately 1.3 GB, SHA-256 `c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a`.

From the repository root:

```bash
git lfs pull --include="next_runs/checkpoints/*" --exclude=""
```

That is an existing upstream object, not another copy uploaded by this handoff. No checkpoint is required to inspect the completed B2 histories.

## Archived document links

Some chronological reports originally linked to omitted raw files, broad scheduler snapshots, or duplicated upstream overview trees. In this curated copy those links point here instead of claiming the original target was transferred. The [copy-provenance record](validation/copy_provenance.json) lists every rewritten link, its original target and its source document. Unrelated-job queue snapshots were omitted. The original unedited campaign remains on project storage.
