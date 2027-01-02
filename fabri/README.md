# Fabri's independent run campaign

**Read [SUMMARY.md](SUMMARY.md) first.** This is the handoff of the A/B/L1/D/E runs performed for Gab's `next_runs` plan, with their numerical reviews and unresolved limitations. It contains **45 completed science trajectories**, the failed D1 diagnosis, and the records for two A30 L1 jobs still awaiting a completion audit. It is a snapshot dated **January 2, 2027 (America/Cordoba)**, not a live monitor.

Everything added by this handoff lives under `fabri/`. Gab's solvers, notebooks, summary, data and run plan outside this directory have not been edited. The source reference is mostly commit `99e5f3b`; the original B batch uses `9c3a9d7`. Every run's exact source commit, configuration and hardware evidence is retained. Successful execution is distinct from scientific acceptance.

## Layout

| Path | What to read or use |
|---|---|
| [SUMMARY.md](SUMMARY.md) | Current findings, their robustness, and decisions for A/B/L1/D/E. |
| [notebooks/00_campaign_overview.ipynb](notebooks/00_campaign_overview.ipynb) | Executed tables and figures, using only the transferred diagnostic data. |
| [python/reproduce.py](python/reproduce.py) | Portable audit of all 45 histories and reproduction of the headline comparisons; no GPU or cluster required. |
| [Run index](data/RUN_INDEX.md) · [manifest.csv](data/manifest.csv) | One row per completed science trajectory: parameters, job, source, data file, metrics and hashes. |
| [data/README.md](data/README.md) | Units, columns, controls, data downloads and exclusions. |
| [data/tables](data/tables) | Exact returned compact histories, in Git LFS. |
| [data/controls](data/controls) | Historical comparison histories, separately labeled; not counted as new runs. |
| [data/snapshots](data/snapshots) | Four optional, exact strided D3 snapshot products used in the spatial audit; Git LFS. |
| [figures](figures) | Notebook overview figure, PNG and PDF. |
| [review/README.md](review/README.md) | Reading order, chronology and how to distinguish archived claims from current conclusions. |
| [review/campaign](review/campaign) | Frozen per-run source, configurations, qualifications, receipts, compact status and dated reviews. |
| [data/EXTERNAL_ARTIFACTS.md](data/EXTERNAL_ARTIFACTS.md) | Full restart archives and runtime dependencies kept on project storage; retrieval requirements. |
| [PUBLISHING.md](PUBLISHING.md) | Local commit/push procedure and the SSH authentication issue found during preparation. |

## Reproduce the handoff

From the repository root, after Git LFS is installed:

```bash
git lfs pull --include="fabri/data/tables/**,fabri/data/controls/**" --exclude=""
python fabri/python/reproduce.py
jupyter nbconvert --to notebook --execute --inplace fabri/notebooks/00_campaign_overview.ipynb
```

The notebook needs NumPy, Matplotlib, pandas and Jupyter; the script needs only NumPy and Matplotlib. See [the tested environment](requirements.txt). No simulation is submitted by these commands. They write only inside `fabri/`.

For the optional spatial-snapshot check:

```bash
git lfs pull --include="fabri/data/snapshots/**" --exclude=""
python fabri/python/reproduce.py --snapshots
```

The ordinary numerical summaries do not require snapshots or full restart files. The spatial check requires the four snapshot products; they are density/intensity samples at stride six, **not full electric-field spectra**.

## Scope

This is the recent expensive-run campaign, with selected December 29 critique context. It is not a release of the separate, much larger `Independent_Validation_Campaign`, `Sweep_Discrepancy_Investigation` or `Analytic_f` projects. Historical control histories are upstream comparison inputs. This handoff makes no new published exclusion curve and does not update Gab's own `SUMMARY.md` or notebook 09.

All download links describe the repository layout **after publication**. The local preparation alone does not publish the data; a successful branch push and LFS upload are required. Read access follows the repository visibility and permissions.
