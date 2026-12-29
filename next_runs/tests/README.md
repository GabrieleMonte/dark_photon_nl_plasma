# CPU regression tests of the code changes for the next runs

Tests of the code changes listed in `../RUN_PLAN.md` §4 (2026-12-29). They run on the CPU
(NumPy; no GPU, no Slurm), on small grids, in temporary copies of the repository, so nothing is
written into the repository. Where a change must leave old behaviour untouched, the test runs
the committed version (`git show HEAD:path`) and the working-tree version side by side with
identical settings and requires bit-identical outputs.

```bash
module load python/3.13-26.11.0
cd next_runs/tests
python test_solver_defaults.py      # ~1 min
python test_solver_new_options.py   # ~0.5 min
python test_drivers.py              # ~5 min
python test_self_limited.py         # ~3 min
python test_3d_options.py           # ~4 min
python test_registry.py             # seconds
python test_espic_energy.py         # ~2 min (CPU part; GPU part: test_espic_energy_gpu.sh)
```

Each prints one PASS/FAIL line per check and exits with status 1 if any check failed.

| Test | What it covers | Result (2026-12-29) |
|---|---|---|
| `test_solver_defaults.py` | `python/zakharov.py`, HEAD vs working tree with the new options at their defaults: 2D sweep, 1D, 3D, a heated run with shift, collisions and rebuilds, and the `acc_Zh_R30` settings (N = 256, 300 steps); diagnostics, fields, checkpoint contents, and a HEAD checkpoint resumed in both | 15/15, bit-identical |
| `test_solver_new_options.py` | drive envelope (`T_on`): values, energy budget, `s = 1/2` equals `E_DP/2`, inert after `T_on`; shift reference (`set_shift`, `theta_ref`): zero at the switch, operator value, checkpoint round trip bit-identical, no new keys in default or `Zrel`-type checkpoints | 11/11 |
| `test_drivers.py` | `run_zakharov.py`: HEAD vs working tree tables, snapshots and checkpoints bit-identical; stop and resume bit-identical; stale part file stops the case and the driver exits 1; old part file warns and resumes; no matching label exits 1; existing tags unchanged, new tags distinct. `run_accumulated_shift.py`: HEAD vs working tree bit-identical, stale part file raises, resume bit-identical to HEAD resumed at the same point. `run_espic.py`: tags (the PIC itself needs a GPU) and the resume check | 19/19 |
| `test_self_limited.py` | `review/run_self_limited.py` on tiny grids with a shortened schedule: all three stages, stage-1 end at the switch detuning, held bare detuning, phase continuity, heat closure, stall criterion, stop at the switch and inside stage 2 then resume, stale part file, non-igniting box ('quiet') | 12/12 |
| `test_3d_options.py` | `run_ramp_hold.py` and `run_offresonance_long.py`: 2D defaults bit-identical to HEAD (same file names), 3D runs on a small patched grid, 3D hot-state lookup in `next_runs/checkpoints/`, and the repository's Z3long checkpoint found | 10/10 |
| `test_espic_energy.py` | `python/espic.py` energy accounting (E0), on a CPU stand-in for cupy (numba port of the kernel): HEAD vs working tree bit-identical (particles, uniform mode, old diagnostics; thermostat, sorting, sweep); `budget_res` closes, `budget_err = budget_res + Q_num + Δ(U_grid − U_int)`; undriven `dx = 4` box: `budget_err` is the heating `Q_num`; checkpoint round trip; HEAD checkpoint loads. `--gpu` (job `test_espic_energy_gpu.sh`): pusher bit-identical to HEAD from the same state; reduced `P1` sweep | CPU 9/9; GPU job 64160186: see `data/verification/e0_energy/README.md` |
| `test_registry.py` | planned Zakharov runs in `python/build_data.py` `RUNS`: tags equal to the driver's, unique, readable by `pars_from_tag`; existing entries unchanged | 18/18 |

Not covered: `run_espic.py` cases cannot run without a GPU (`espic.py` runs on the CPU only
through the stand-in of `test_espic_energy.py`); a heated
run resumed from a checkpoint is not bit-identical to an uninterrupted one (operators are
rebuilt at the checkpoint temperature), in HEAD as in the working tree.

`_sandbox.py` holds the shared helpers (copies of HEAD or working-tree files into a scratch
tree, subprocess runs, PASS/FAIL bookkeeping).
