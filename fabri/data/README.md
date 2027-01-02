# Diagnostic data and downloads

The clickable [run index](RUN_INDEX.md) and [manifest](manifest.csv) list **45 completed science trajectories**. The NPZ files in `tables/` are exact copies of returned diagnostic products: no downsampling, rounding or post-hoc correction. SHA-256 hashes and byte sizes are in both CSV and JSON. [controls/manifest.json](controls/manifest.json) separately lists 17 historical baselines; [snapshots/manifest.json](snapshots/manifest.json) lists the four optional spatial products.

| Data | Files | Uncompressed on-disk size | Purpose |
|---|---:|---:|---|
| [tables](tables) | 45 | 321.35 MB | Full diagnostic histories required by the overview notebook and portable audit. |
| [controls](controls) | 17 | 87.60 MB | Original comparison histories; not new campaign trajectories. |
| [snapshots](snapshots) | 4 | 419.44 MB | Optional exact strided D3 density/intensity snapshots used in the spatial warning. |
| [failed D1 prefix](failures/D1_partial_history.npz) | 1 | 1.00 MB | Failure diagnosis only; excluded from successful-run statistics. |

All 67 NPZ products are stored through **Git LFS**, using attributes scoped to `fabri/`. Total payload is about **829.4 MB**; full checkpoint and particle archives are excluded. An ordinary clone may download these objects unless smudging is skipped. For a selective clone:

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone git@github.com:GabrieleMonte/dark_photon_nl_plasma.git
cd dark_photon_nl_plasma
# Check out the branch containing this handoff, if it has not been merged.
git switch fabri/results-2027-01-02
git lfs pull --include="fabri/data/tables/**,fabri/data/controls/**" --exclude=""
```

Fetch optional products separately:

```bash
git lfs pull --include="fabri/data/snapshots/**,fabri/data/failures/**" --exclude=""
```

GitHub file pages linked above expose their LFS-backed downloads after the branch and objects are uploaded. Read access follows the repository visibility and permissions. A 130-byte LFS pointer is metadata, not the numerical file; the reproduction script checks for this and gives a fetch instruction.

## Units and quantities

The reference convention uses lengths in initial Debye lengths, time in inverse plasma frequency, energy in W*=n0 T0/2, and power in omega_p W*. Drive is E_DP=v_q^D/v_th0; sweep rate is in omega_p². Each result also carries its numerical configuration or links to the exact submitted configuration.

- `t`, `W0`, `Ws`, `P_in`, `P_loss`, `Q_in`, `Q_loss`, `budget_err`: primary fluid diagnostics, where present. Q_in is cumulative source work, not automatically a measured microscopic heat partition.
- `theta`, `Q_cool`: heated-fluid temperature relative to T0 and removed thermal energy. Tiny endpoint heat closure does not certify the temperature trajectory.
- L1 additionally stores stage boundaries, stage-end reason, `c_core`, `c_wing`, shift/capacity and physical parameters. c excludes the approach deposit; Q_in includes it.
- Hot B2 holds store local increments after resetting the held-run clock; their acceptance budget uses `Q_in_local` and `budget_err_local`, rather than normalizing by work accumulated before the hot restart.
- E stores `Q_num`, `budget_res`, grid/interaction-energy diagnostics and the original ledger. The signed new ledger residual and numerical heating are separate quantities. Its final diagnostic precedes the final state by one sampling interval, as recorded in status files.

`f=Q_in/Q_lin`, with `Q_lin=pi E_DP²/(2 wdot)`, applies to the specified finite sweep. It is not a universal heat fraction. Seed sample SDs are descriptive scatter, not confidence intervals or numerical/systematic error bars.

The CSV contains representative parameters for browsing. The exact per-run configuration, frozen source, returned metadata and status are under its `record` path. The CSV does not infer missing PIC settings from rounded tags; consult those records. B wave-budget fractions use local increments for hot starts. E's wave-budget column is blank; use its signed new kinetic ledger column.

## What is not included

Full restart/particle states, complete returned tar archives, input tarballs, vendor bundles and the Apptainer image remain on project storage. See [external artifacts](EXTERNAL_ARTIFACTS.md). Neither a GitHub URL nor an LFS object has been fabricated for those excluded files.

The snapshot file names identify the same trajectories as the diagnostic tables. They contain 200 frames of intensity and density, sampled at stride six. These are not full complex electric-field sideband spectra; aliasing and missed hot peaks limit their interpretation.
