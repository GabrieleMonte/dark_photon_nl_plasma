# data

Compact products that the notebooks read. Everything here is built from the raw run archive by
`../python/build_data.py`, except `validation/` (written by the two validation scripts),
`detune/` (written by `detune_scan.py`) and `entity_g0/` (copied from the Entity gate run).

Units: lengths `λ_De`, times `1/ω_p`, energies `W* = n0 T_e/2`, powers `ω_p W*`, velocities in
the initial electron thermal speed per component, drive `E_DP = v_q/v_th`, sweep rate `ω̇` in
`ω_p²`.

| Path | Content |
|---|---|
| `manifest.csv` | One row per run: label, parameters, table file, status, job, cost, and the checks that use it. Start here. |
| `tables/{tag}.npz` | Full diagnostic table of one run, lossless: one array per column plus the raw header. One file per run with status `ok` in the manifest. |
| `detune/` | Fixed-detuning scans in 2D and 3D: steady absorbed power against detuning, from turbulent ("hot") and quiet ("cold") starts. |
| `fdist/fdist_{label}.npz` | Final electron and ion velocity distributions of three ES PIC runs, with tail statistics. |
| `snaps/snaps_{name}.npz` | Selected field-energy and density frames of one Zakharov and one ES PIC run. |
| `validation/` | Measured numbers of the solver tests: `zakharov_validation.json`, `espic_validation.json`, `espic_numerics.json`. |
| `entity_g0/` | Statistics and log of the Entity gate run, read by `../entity_scripts/judge_g0.py`. |
| `raw` | Link to the raw archive (below). |

## Columns of the tables

Zakharov (`zak{1,2,3}d_*`): `t`, `W0` (pump energy, the uniform mode), `Ws` (sideband energy),
`P_in` (absorbed power), `P_loss` (dissipated power), `Q_in` and `Q_loss` (their time
integrals), `budget_err` (`W0 + Ws − W(0) − Q_in + Q_loss`), `nu_rms` (rms density
perturbation).

ES PIC (`esp2d_*`): `t`, `W0` (energy of the driven uniform oscillation: its field energy plus
the coherent sloshing of the species), `U_grid` (field energy of the `k ≠ 0` modes), `K_e` and
`K_i` (electron and ion kinetic energy), `P_in`, `Q_in`, `Q_cool` (energy removed by the
electron thermostat), `budget_err` (`(U + K_e + K_i) − (U + K_e + K_i)(0) − Q_in + Q_cool`),
`nu_rms`.

## Run tags

A tag encodes the parameters of its run, for example
`zak2d_Edp1e-04_N256_L512_nus0.5_wdot1e-08_seed0_v0`: model and dimension, drive `E_DP`, grid
points `N`, box `L`, ion-acoustic damping `nu_s` (and `kc`, `Gc`, `TiTe` when they differ from
the defaults), sweep rate to one significant figure (`wdot0e+00` = fixed resonance), seed, an
optional suffix (`dt2`) and a version. ES PIC tags, for example
`esp2d_Edp1e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0`, give the grid spacing `dx` and the
particles per cell `ppc` instead of `N` and `nu_s`, and `cool{n}` when the electron thermostat
acts every `n` steps. A tag does not encode the time step, the exact sweep rate, the sweep
window or the run length; those are in the table header and in `manifest.csv`.

## Raw archive

`raw` links to `/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw` on NERSC project
storage (not purged; 7-day snapshots; removed 90 days after the project ends).

| Folder | Content | Size |
|---|---|---|
| `raw/zakharov/` | Raw `.dat` tables, snapshots, final checkpoints, job logs | 11.5 GB |
| `raw/espic/` | Raw `.dat` tables, snapshots, final particle checkpoints (4.3 GB each), job logs | 21.9 GB |
| `raw/entity_overlap/` | Output of the Entity gate run `g0` | 0.7 GB |

Jobs write to scratch while they run; `../python/submit.sh` copies their outputs into the
archive when the job ends. After new runs finish, rerun `python build_data.py`.
