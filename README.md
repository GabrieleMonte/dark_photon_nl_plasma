# dark_photon_nl_plasma

Checks behind the swept-resonance result: when a dark-photon resonance sweeps slowly through a
plasma, a 2D or 3D nonlinear plasma absorbs a fraction `f = Q_in/Q_lin ≈ 0.6` of the linear
Landau–Zener energy `Q_lin = π E_DP²/(2 ω̇)`. **Read `SUMMARY.md` first**: the question, the
result, what it rests on and what is open. This directory holds the code, the data, one
notebook per class of checks, and the inputs to rebuild Entity for the EM PIC runs.

Reference: Li, Lin, Xing & Zhang, arXiv:2611.40902 ("Li"); Hook, Huang & Shalaby,
arXiv:2510.13956 ("HHS").

## Layout

| Folder | Content |
|---|---|
| `notebooks/` | `00_overview` and one notebook per class of checks (A–I), stored executed, and the style sheet `mine.mplstyle`. |
| `python/` | Solvers, run drivers, validation, analysis library, data builder, estimates (below). |
| `entity_scripts/` | Entity (EM PIC) inputs for the overlap test. Gate `g0` ran; production was held. |
| `data/` | Compact products the notebooks read (including `literature/` curves and the Entity runs in `hhs_comparison/`), and `raw`, a link to the full run archive. |
| `figures/` | Every notebook figure as `{notebook number}_{name}_v1.png` and `.pdf` (`_v2` where a figure was corrected; `_v1` is kept). |
| `next_runs/` | The runs still planned: `README.md` (plain-language guide) and `RUN_PLAN.md` (parameters, references, code changes, open decisions). |

## Code (`python/`)

| File | Role |
|---|---|
| `zakharov.py` | Driven Zakharov solver (1D, 2D, 3D; NumPy or CuPy); `HeatedZakharov`: temperature that follows the absorbed energy, Compton-like cooling, collisional damping, relativistic frequency shift. |
| `run_zakharov.py` | Zakharov run driver; registry `CASES`, selected with `ZAK_LABELS`. |
| `detune_scan.py` | Fixed-detuning scans (2D, 3D) for the slow-sweep limit `f_∞`. |
| `validate_zakharov.py` | Zakharov solver tests, written to `data/validation/zakharov_validation.json`. |
| `espic.py` | 2D2V electrostatic PIC code (ES PIC); rectangular boxes down to a quasi-1D strip. |
| `run_espic.py` | ES PIC run driver; registry `CASES`, selected with `ESP_LABELS`. |
| `validate_espic.py` | ES PIC tests and numerics scans: `espic_validation.json`, `espic_numerics.json`. |
| `submit.sh` | Slurm wrapper for every script above; copies job outputs to the archive. |
| `build_data.py` | Raw archive → `data/` (stages `tables`, `fdist`, `snaps`, and `manifest.csv`). |
| `analysis.py` | Definitions and loaders every notebook uses (`an`). |
| `prerecomb_estimates.py` | Pre-recombination estimates: swept deposit, bounds, Compton heating. |
| `plotting.py` | Colours, markers, labels, number formatting, note comparison, figure saving (`pl`). |

The notebooks load `notebooks/mine.mplstyle`.

## Classes of checks

| Class | Notebook | Question |
|---|---|---|
| A | `01_code_validation` | Are the two solvers correct, and how much do numerical settings move `f`? |
| B | `02_fixed_resonance_baseline` | Do we reproduce Li's steady turbulent state at fixed resonance? |
| C | `03_swept_deposit` | What does a slow sweep deposit? `f(A)`, 1D vs 2D, the slow limit. |
| D | `04_regime_condition` | When does the ~0.6 apply? Collapse must start before the crossing. |
| E | `05_robustness` | Kinetic PIC, 3D, model parameters, seeds. |
| F | `06_long_time_behaviour` | Does the turbulent absorption fade with time? |
| G | `07_heating_and_compton` | Compton coupling and strong heating during the crossing. |
| H | `08_weak_drive` | Does `f` survive towards the weak drives that set the bounds? |
| I | `09_consequences_for_bounds` | What this means for Li's bound and before recombination. |
| J | `10_hhs_comparison` | Does our code reproduce Hook, Huang & Shalaby's setup, and why do the results differ? |

## Units and definitions

Lengths in `λ_De`, times in `1/ω_p`, energies in `W* = n0 T_e/2`, powers in `ω_p W*`, drive
`E_DP = v_q/v_th`, sweep rate `ω̇` in `ω_p²`, detuning `Δ = ω̇ (t − t_cross)`.

| Symbol | Definition | Function in `python/analysis.py` |
|---|---|---|
| `Q_lin` | `π E_DP²/(2 ω̇)`, the linear Landau–Zener deposit | `Q_lin` |
| `f` | `Q_in(end)/Q_lin` | `deposit_fraction` |
| `|ζ|` | `E_DP/(2 ⟨W0⟩^{1/2})` from a fixed-resonance run, over a stated time window | `linewidth` |
| `A` | `|ζ|/ω̇^{1/2}`, the adiabaticity | `adiabaticity` |
| `Q_Li` | `P_ss (1.5/ω̇)^{1/2}`, Li's deposit, `P_ss` the fixed-resonance power | `Q_Li` |
| `a` | fading exponent, `⟨P_in⟩ ∝ t^{-a}` on log-spaced time bins | `fading_exponent` |

## Environment (NERSC Perlmutter)

```sh
module load python/3.13-26.11.0      # numpy, scipy, cupy, matplotlib, jupyter
module load texlive                  # LaTeX for the figure text
```

Runs use one A100 on the shared GPU queue of account `m3166_g` (1/4 node-hour per wall-hour);
with another account add `-A <account>` to `sbatch`. Job I/O goes to `$DPNL_SCRATCH`
(default `$SCRATCH/dark_photon_nl_plasma`).

## Reproducing

From `python/` (the usage block at the top of `submit.sh` lists every command; always pass `-t`):

```sh
mkdir -p logs                        # once: Slurm log directory (python/logs)
SCRIPT=validate_zakharov.py sbatch -t 00:30:00 -J val_zak submit.sh       # class A
SCRIPT=validate_espic.py sbatch -t 00:40:00 -J val_esp submit.sh
ZAK_LABELS=Znum SCRIPT=run_zakharov.py sbatch -t 03:00:00 -J zak_Znum submit.sh
DETUNE_NDIM=2 SCRIPT=detune_scan.py sbatch -t 02:00:00 -J zak_detune submit.sh
ESP_LABELS=P1 SCRIPT=run_espic.py sbatch -t 24:00:00 -J esp_P1 submit.sh
python build_data.py                 # raw archive -> data/tables, manifest, fdist, snaps
cd ../notebooks
jupyter nbconvert --to notebook --execute --inplace 03_swept_deposit.ipynb
```

`ZAK_LABELS` and `ESP_LABELS` take labels of the `CASES` registries in `run_zakharov.py` and
`run_espic.py` (comma-separated); one registry label can hold several runs (`Znum`: six).
`data/manifest.csv` lists every run under its own label, with its parameters, job, cost and
the checks that use it.

## Run status

All 87 runs have tables (the last, the second 3D drive and the reversed sweeps of checks
C7–C8, finished on 2026-12-23). The Entity runs of the
comparison are in `data/hhs_comparison/` (see its README).

The verification runs of the second review (completed 1D sweeps, continued and slower
reversed 2D sweeps, adiabatic holds) are in `data/verification/` (see its README); they are
not in the manifest. The reviews, with their scripts and logs, are in `review/`;
`review/REVIEW_4.md` answers the external review `suggestions.md`.

Cost, from `data/manifest.csv` (per job, summed over distinct jobs): 34 Slurm jobs, 257.5
GPU-hours of wall time, 64.4 node-hours charged to `m3166_g`. The 13 early runs made on the
login-node GPU (`job = login`) were not charged and have no recorded cost. The two Entity runs of
the HHS comparison (`lzT3`, `lzT4`: 0.3 h and 0.9 h) are not in the manifest.

## Data and storage

- `data/tables/{tag}.npz` is the full diagnostic table of a run; `{tag}` encodes its parameters.
- `data/raw` holds the raw tables, snapshots, checkpoints and logs (~34 GB). It is not part
  of the repository: in the original working copy it links to NERSC project storage
  (`/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw`); in a fresh clone, `submit.sh`
  creates it as a plain directory. The notebooks need only `data/` without `raw`.
- `data/tables/*.npz` are stored with Git LFS: run `git lfs install` once before cloning,
  or `git lfs pull` after.
- Jobs write to scratch while they run; `submit.sh` copies their outputs to the archive when
  the job ends. Nothing needed later is left only on scratch.
