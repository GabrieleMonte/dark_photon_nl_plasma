# data/verification

Verification runs of the two reviews, copied unchanged (same file names) so that notebook 03 can
read them from the repository. Read them through `../../python/analysis.py`:
`load_verification`, `load_holds`, `load_long_hot`, `adiabatic_f_infinity`.

Every run uses the repository's Zakharov solver (`python/zakharov.py`) unmodified, at
`E_DP = 1e-4`, with the production model settings (ion-acoustic damping `nu_s = 0.5`,
`T_i = T_e`, seed noise `W_s = 1e-12 W_*`). Units as in `../README.md`.

## Second review (origin: `review/round2/lead`, 2026-12-26; finding H2 and M3 of `review/REVIEW_2.md`)

| Files | What | Settings |
|---|---|---|
| `check_1d_window_seed0.npz`, `ext1d_*.npz` | 1D sweeps continued to `\|Δ\| = 1.2e-2 ω_p` after the crossing (`run_1d_extended.py`, CPU) | window start `\|Δ\| = 4e-3`; rate, `dt`, grid `N`, box `L` and seed in the file name. `check_1d_window_seed0.npz` stores no parameters: `ω̇ = 1e-8`, `dt = 1`, `N = 512`, `L = 1024`, seed 0, `t_cross = 4e5` |
| `cont-Z2d-w1e-8.npz`, `cont-Zrev-2D.npz` | 2D production sweeps continued from their archived final checkpoints to `\|Δ\| = 1.2e-2` (`run_gpu_case.py`, GPU) | parameters in the `par_*` keys; the file holds the continuation only, `load_verification` puts the production table in front |
| `rev-w3e-9.npz`, `rev-w1e-9.npz` | reversed 2D sweeps, 3 and 10 times slower than `Zrev-2D`, from `Δ = +2e-3` | `N = 256`, `L = 512`, `dt = 2`; `par_*` keys |

The 1D runs at the stored settings (`ext1d_wdot1e-07_dt1`, `check_1d_window_seed0`,
`ext1d_wdot3e-09_dt2`, `ext1d_wdot1e-09_dt2`, `ext1d_wdot-1e-08_dt1`, all `N512_L1024_seed0`)
reproduce the stored production tables to four digits in `f = Q_in/Q_lin` up to the production end
(`|Δ| = 4e-3`); notebook 03 checks this (largest difference `1.5e-6`).

## First review (origin: `review/out`, 2026-12-24/25; finding 3 of `review/REVIEW.md`)

| Files | What | Settings |
|---|---|---|
| `rhold_x*_L512_seed0.npz`, `hold_x-0.75.npz`, `hold_x-1.00.npz` | ramp-and-hold runs: the detuning is ramped slowly to `x = Δ/ζ_ref < 0` and held (`run_ramp_hold.py`, `run_adiabatic_hold.py`) | 2D, `N = 256`, `L = 512` (the scan grid), `ζ_ref = 6.9e-4`; `x_hold`, `t_ramp` in the file |
| `long_hot_x+0.50.npz`, `long_hot_x+1.00.npz` | hot-start runs at fixed detuning, ten times the scan length, `3e5/ω_p` (`run_offresonance_long.py`) | 2D scan grid; `branch`, `x` in the file |

Columns: `t`, `W0`, `Ws`, `P_in`, `nu_rms` in every file; the sweeps also have `P_loss`, `Q_in`,
`Q_loss`, `budget_err`.
