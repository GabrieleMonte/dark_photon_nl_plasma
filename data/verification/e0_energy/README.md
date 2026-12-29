# data/verification/e0_energy

GPU test of the ES PIC energy accounting (`next_runs/RUN_PLAN.md` E0), job 64160186
(2026-12-29, one A100, 28 min = 0.47 GPU-h), run by `next_runs/tests/test_espic_energy_gpu.sh`
(`test_espic_energy.py --gpu`). Units as in `../../README.md`.

| File | What |
|---|---|
| `e0_energy_L128_wdot1e-07_seed0.npz` | reduced `P1`: `N = L = 128`, dx 1, 256 particles per cell, `dt = 0.1`, `E_DP = 1e-4`, `P1`'s window ±2e-3 ω_p swept at `ω̇ = 1e-7` (`t_cross = 2e4`, `T_end = 4e4`), seed 0, diagnostics every 20 steps. Unprefixed keys: the working-tree `espic.py` (all `DIAG_KEYS`, old and new); `head_*`: the same case run by `espic.py` at git HEAD (old keys only); `par_*`: settings; `wall_*` [s], `ns_*` [ns per particle-step] |
| `e0_energy_64160186.log` | job log |

Results (working tree, end of the run; `Q_lin = 0.157 W*`, `f = 0.582`):

| Quantity | Value |
|---|---|
| old residual `budget_err/Q_in` | `5.14e-2` (`P1`: `4.92e-2`) |
| numerical heating `Q_num/Q_in` | `5.21e-2` (`Q_num/budget_err = 1.012`) |
| heating rate before the crossing (fit of `budget_err`, `t < 1e4`) | `1.12e-7 W* ω_p` (`P1`: `1.17e-7`) |
| filter term `Δ(U_grid − U_int)` | `−2.3e-5 W*` (`2.5e-4 Q_in`) |
| new residual `budget_res/Q_in` | `−3.8e-4` at the end; largest `2.2e-3`, at the turbulence peak (`U_grid = 0.041`) |
| `budget_res + dt² U_grid/2` (time-centring term of `K = m v⁻·v⁺` removed) | largest `6.2e-5 Q_in` |
| pusher against HEAD, same state in (200 steps) | particles bit-identical; `Q_in` to `3.4e-15` (atomic sums) |

The job's own check of `budget_res` used `max|budget_res| < 1e-3 Q_in` at every row and printed
FAIL (`2.2e-3`): the excess is the bounded `O(dt²)` centring term above. The test now checks the
end value and the centred series (both pass on this file).

The HEAD repeat is not a bit-for-bit comparison: the atomic deposit makes GPU runs differ in
the last bit, and the plasma amplifies that (relative difference `1e-6` at `t ≈ 700`, `1e-2` at
`t ≈ 2200`). It is an independent realization: `f = 0.854` against `0.582`, diverging at the
first collapse (`t ≈ 2.2e4`); old residual `3.6e-2` of its larger `Q_in`, with the same heating
(`4.9e-3 W*` against `4.7e-3`). In this small box the realization scatter of `f` is large.
