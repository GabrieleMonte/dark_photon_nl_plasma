# Run plan: the simulations still needed for the paper

Technical handoff for whoever runs these next (person or AI agent, on any GPU cluster). The
plain-language version is `README.md` in this folder. Written 2026-12-29 against commit
`9b3ab9d` of `main`; updated the same day: the code changes of §4 are made and tested on the
CPU (`next_runs/tests/`), the kinetic set E is priority 1, D and L1 start with a convergence
check of the heated solver, and the 3D hold points (B1) follow the computed 3D threshold.

**Status of every choice below.** Parameters marked **[PROVISIONAL]** are a reasonable first
choice, not a settled one: each comes with the reason it was picked and the alternatives worth
trying. Unmarked parameters copy an existing run exactly, so that the new run differs from its
reference in one setting only. Before spending more than ~10 GPU-h on a provisional design, run
its cheap pilot (each section names one) and check the result against the expectation given.

Paths are relative to the repository root unless they start with `/`.

---

## 0. What the runs are for

The paper claims that a slowly swept resonance in a nonlinear plasma still deposits an
order-one fraction `f = Q_in/Q_lin` of the linear (Landau–Zener) energy: `1/2 < f ≤ 1` in the
adiabatic mean-field model (`sec_analytic_notes.tex`, Sec. "A general bound"), and
`f_∞ = 0.56 ± 0.06` measured in 2D. The constraints that follow are in `SUMMARY.md`
("Paper plan", "Which constraints this restores"). The runs below test the parts of that chain
that rest on a model, on 2D only, or on a single run.

| ID | Priority | Tests | GPU-h (A100) |
|---|---|---|---|
| L1 | 1 | the self-limited heating that sets the Lyman-α bound (first: a `dt` convergence pilot) | 21–41 |
| B | 1 | `f_∞` and the linewidth in 3D | ~57 (B1, B2); optional B3 +17–23, B4 +25 |
| D | 1 | the self-detuning model at heating `D ≈ 15` and 68 (FIRAS below `3×10⁻⁷ eV`, Arias and McDermott–Witte); first: a convergence pair of the heated solver | ~29 |
| E | 1 | kinetic (particle-in-cell) energy accounting, seeds and convergence | ~65 (E1–E3; E0 done); optional E4 +38 |
| A | 2 | `f_∞` from real sweeps with seeds, and the effect of the abrupt start | ~30 |
| C | 2 | `f` independent of drive at weak drive and higher adiabaticity | ~50 |
| L2 | 3 | the linewidth at drives closer to the bounds | ~120 |

E moved to priority 1 (owner's decision, 2026-12-29): the simulations now carry the paper's
main claim, so the independent kinetic code has to back it with seeds and a closed energy
budget. Recommended minimum for a paper: L1, B (B1 and B2), D and E1–E3 (E0 is done), about
174–194 GPU-h (44–49 node-hours); with A and C, 254–274 GPU-h. One GPU-h is one hour on one A100 GPU (on
NERSC's shared queue, 1/4 node-hour).

---

## 1. Setting up on a new cluster

### 1.1 Code and data

```bash
git lfs install
git clone git@github.com:GabrieleMonte/dark_photon_nl_plasma.git   # private; ask for access
cd dark_photon_nl_plasma && git lfs pull                             # data/**/*.npz, review/**/*.npz
git lfs pull --include="next_runs/checkpoints/*" --exclude=""         # only for B2 (1.3 GB)
```

- **In git:** all code; every run's full diagnostic table (`data/tables/{tag}.npz`, 87 runs);
  `data/manifest.csv` (one row per run: label, parameters, file, job, cost); the detuning scans
  (`data/detune/`); the review runs (`review/out/`, `review/round2/`, `data/verification/`).
- **Not in git:** the raw archive `data/raw` (a symlink at NERSC to
  `/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw`, 34 GB: raw `.dat` tables, field
  snapshots, final checkpoints). Off NERSC, replace the symlink with an empty directory
  (`rm data/raw && mkdir -p data/raw/zakharov data/raw/espic`); the drivers write there.
- **Checkpoints needed by this plan:**

  | File | Size | Needed by | How to get it |
  |---|---|---|---|
  | `next_runs/checkpoints/zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz` (final state of `Z3long`, `t = 3e5`; also in the NERSC archive `data/raw/zakharov/`) | 1.3 GB, sha256 `c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a` | B2 (3D long hot runs) | In git LFS (commit `fb7e6ca`), but `.lfsconfig` excludes `next_runs/checkpoints/*` from normal fetches, so a plain clone does not download it. Fetch it with `git lfs pull --include="next_runs/checkpoints/*" --exclude=""` and check it with `sha256sum`. If it is unavailable: `ZAK_LABELS=Z3long` in `python/run_zakharov.py`, 7.1 GPU-h |

  `review/run_offresonance_long.py` (`LONG_NDIM=3`) looks for it in `data/raw/zakharov/` first,
  then in `next_runs/checkpoints/`. Everything else starts from noise.

### 1.2 Software

Tested with Python 3.13 (NERSC module `python/3.13-26.11.0`), NumPy 2.5.4, SciPy 1.18.1,
CuPy 14.2.0, Matplotlib 3.11.2, pandas 3.1.0. The solvers need CuPy and a CUDA GPU for 2D/3D;
1D runs on NumPy. A100 40 GB is enough for every run here (3D at `N = 256` included); 3D at
`N = 384` (optional B4) needs an 80 GB card.

### 1.3 Job scripts

- `python/submit.sh` is the production wrapper (one GPU; runs in scratch, archives to
  `data/raw/{kind}` on exit or 300 s before the time limit; resubmission resumes from
  checkpoints). It is written for NERSC Perlmutter: account `-A m3166_g`, `-C gpu`,
  `-q shared`, `--gpus=1`, `-c 32`, `module load python/3.13-26.11.0`, scratch from
  `$SCRATCH` (override with `DPNL_SCRATCH`). On another cluster change these `#SBATCH` lines and
  the `module load`; the rest is portable.
- `review/submit_step3.sh` runs four 2D runs side by side on one GPU (N = 256–768 runs do not
  saturate an A100). Reuse this pattern for the small L1 runs.
- `run_zakharov.py` and `run_espic.py` exit with status 1 if any selected case failed (after
  running the others), and `submit.sh` passes that status on, so a failed case shows as a
  failed job. On resume, every driver that checkpoints (`run_zakharov.py`, `run_espic.py`,
  `review/run_accumulated_shift.py`, `review/run_self_limited.py`) checks that the partial
  diagnostics file belongs to the checkpoint (it records `ckpt_t`); after a cut between the two
  writes it stops with a message: delete both files to restart that case, or restore a
  matching pair. `review/run_ramp_hold.py` and `run_offresonance_long.py` write no
  checkpoints: give their jobs a wall time well above the estimate.
- `review/round2/lead/run_gpu_case.py` and `gpu_job.sh` hard-code
  `REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')` and a `/pscratch` path; edit
  both before use elsewhere.

### 1.4 Throughput measured on an A100 (for cost estimates)

| Run type | Grid | Steps/s | Source |
|---|---|---|---|
| 2D Zakharov | `N ≤ 768` | ~250 | `Zh`, `Znum` |
| 2D Zakharov | `N = 1024` | ~125 | `Zw1e-5` job |
| 2D Zakharov | `N = 1536` | ~53 | `Zw3e-6-A6` |
| 2D Zakharov | `N = 2048` | ~32 | `Zw1e-6-A6` |
| 3D Zakharov | `N = 256` | ~5.8 | `Z3long` |
| 2D ES PIC | `512²`, 256 particles/cell/species | ~0.14 ns per particle-step | `P1` (19 h) |

Heated runs (`HeatedZakharov`) rebuild their operators whenever the temperature moves by
`THETA_TOL`; budget 20–50% extra.

### 1.5 After runs finish

1. New runs of `python/run_zakharov.py` / `run_espic.py`: add their labels to `RUNS` in
   `python/build_data.py`, then `python build_data.py` (writes `data/tables/` and
   `data/manifest.csv`). New stand-alone scripts: save one `.npz` per run under `review/out/`
   or a new `data/verification/` subfolder with a README, as the reviews did.
2. Commit the compact outputs (`.npz` are LFS-tracked); never commit raw checkpoints.
3. Re-execute the notebooks named in each section and update `SUMMARY.md` and
   `sec_analytic_notes.tex` where numbers move.

---

## 2. Conventions

- **Units** (all scripts): length `λ_De`, time `1/ω_p`, energy `W* = n₀T_e/2`, power `ω_p W*`,
  detuning `Δ` and linewidth `|ζ|` in `ω_p`, sweep rate `ω̇` in `ω_p²`. Drive
  `E_DP = v_q/v_th`.
- **Linear deposit** `Q_lin = π E_DP²/(2ω̇)`; **deposit fraction** `f = Q_in(end)/Q_lin`.
- **Adiabaticity** `A = |ζ|/√ω̇` (number of linear resonance times the drive spends inside the
  turbulent line). With accumulated heating, the effective value is
  `A_eff = A (1 + R g_max/π)^{-1/2}`, `g_max = 1.40` (peak of the 2D line profile).
- **Window** `[-a, +b] |ζ|`: the sweep starts at `Δ = -a|ζ|` and ends at `+b|ζ|`, so
  `t_cross = a|ζ|/ω̇` and `T_end = (a+b)|ζ|/ω̇`.
- **Measured 2D linewidths** (`an.zeta_power_law()`, late half of fixed-resonance runs):

  | `E_DP` | 1e-4 | 3e-4 | 3e-5 | 1e-5 | 3e-6 |
  |---|---|---|---|---|---|
  | `|ζ|` [`ω_p`] | 6.33e-4 (scan reference 6.9e-4) | 1.264e-3 | 2.639e-4 | 1.252e-4 | 5.21e-5 |

  Fit: `|ζ| = 0.4325 E_DP^0.709`. 3D at `1e-4`: `4.64e-4` (`Z3long`, late half; stored as
  `zeta_ref` in `data/detune/detune_zak3d_*.npz`).
- **Model defaults** (`python/run_zakharov.py` `DEFAULTS`): `nu_s = 0.5`, `T_i/T_e = 1`,
  `k_c`, `Gamma_c` from `zakharov.py`, seed noise `Ws0 = 1e-12 W*`, `mu = m_e/m_p`. Keep them
  unless a section says otherwise.
- **Acceptance checks for every run.** (i) Energy budget: `|budget_err|/Q_in < 1e-3` at the end
  (production median 5.5e-4). (ii) The deposit has finished: `P_in` in the last 10% of the
  window below 1% of its peak, or `Q_in` flat to 1%. If not, extend the window (all drivers
  resume from checkpoints). (iii) For heated runs, the heat closure printed by the script
  (`C(θ−1)/Q_loss − 1`) below 1e-6.

---

## 3. The runs

### L1. Self-limited heating at Lyman-α (priority 1)

**Question.** After reionization the heat of the crossing stays in the electrons, and the
relativistic shift `δω/ω_p = -(5/4)ΔT_e/m_ec²` moves the plasma along its own line. For a shift
`R` linewidths ≫ 1 the plasma absorbs until it has slid across the line, so the heating per
crossing saturates at `ΔT_e = (4/5) c (|ζ|/ω_p) m_ec²`, with `c` = total slide in linewidths.
The Lyman-α bound is `ε/ε_lin = (R_lin/c)^{1/p}`; Li et al.'s quoted bound is 860 `ε_lin`
(`sec_analytic_notes.tex`, Sec. "Self-limited heating").

**What exists.** Twelve accumulated-heat 2D sweeps (`review/run_accumulated_shift.py`; results
`review/out/acc_*.npz`, table in `review/REVIEW.md` finding 1). At `R = 30`, `A_eff ≈ 3.3`:
`c = 2.34`, `2.26` (`acc_Zh_R30_seed0/1`). The bound sits at `R ≈ 10³`, `A_eff ≈ 140`. The note
currently uses `c = 1.9` as a conservative value (`c(30) = 1.94` and `c(R_b) = 2.5` from the
quasi-static model on the core profile).

**What to measure.** `c` at `A_eff = 10, 30` (and 100 if `c` still moves), with `R → ∞`, and
the change of `c` when the gas heats by order one.

**Design [PROVISIONAL].** A single-rate sweep at `R = 1000` and `A_eff = 100` would need
`ω̇ = 3.6e-13` and ~1e9 `ω_p⁻¹` of quiet approach before ignition: unaffordable. Instead a
three-stage sweep, which needs a new script (extend `review/run_accumulated_shift.py` or copy it
to `review/run_self_limited.py`):

1. **Approach.** Bare detuning from `-1.5|ζ₀|` to `Δ_sw = -0.3|ζ₀|` at `ω̇_fast = 1e-8` (the `Zh`
   rate, `A = 12.6`); heating on, shift off (`rel_shift = 0`). The plasma ignites on the way
   (the `Zh` family ignites at `-0.5…-0.7 |ζ₀|`).
2. **Self-sweep.** Bare detuning held (`ω̇ = 0`, i.e. `R = ∞`); shift switched on relative to the
   temperature at the switch, `δω = -rel_shift (θ − θ_sw)`. Ends when the effective detuning
   `Δ_eff = Δ_bare + rel_shift(θ − θ_sw)` reaches `+1.5|ζ₀|`, or when `P_in` has stayed below 5%
   of its stage-2 peak for `2×10⁵ ω_p⁻¹` (stall in the upper wing).
3. **Exit.** Bare sweep at `ω̇_fast` until `Δ_eff ≥ +3|ζ₀|`, to collect the wing.

Report `c_core = rel_shift(θ_end,2 − θ_sw)/|ζ₀|` (the measured slide) and `c_wing` (stage 3)
separately. The deposit between ignition and `Δ_sw` is excluded from `c`, which biases `c` low,
i.e. towards a weaker (conservative) bound; the quasi-static profile puts that part at about
0.3 linewidths, so state it.

- *Why `Δ_sw = -0.3`:* late enough that the plasma is turbulent at the switch in every `Zh`
  sweep, early enough to keep most of the line. Alternatives: `-0.5` (more of the line, risk of
  switching before ignition at some seeds; check `W_s`), `0.0`.
- *Why bare `ω̇ = 0`:* the bound has `R ≈ 10³`, effectively infinite; a nonzero rate only adds a
  slow bare drift. Alternative: `ω̇ = 0.01 (|ζ₀|/A_eff)²` if the stall criterion fires early.
- *Alternative design:* the existing single-rate script at `R = 100–300` and `A ≈ 70–120`
  (`A_eff ≈ 10`), 9–20 GPU-h per run, mostly spent in the quiet approach. Use it only as a
  cross-check if the three-stage pilot disagrees with the `R = 30` runs.

**Code (done, 2026-12-29).** `review/run_self_limited.py` runs the three stages:
`SelfLimitedZakharov` (a `HeatedZakharov` with the three-stage `phase(t)`, continuous at both
switches), advance in chunks of `T_CHUNK = 500 ω_p⁻¹` with the stage decided between chunks,
checkpoints every `5×10⁴ ω_p⁻¹` and at each switch, switch times stored. The shift is switched
on with `HeatedZakharov.set_shift(rel_shift, theta_ref=θ_sw)` (new `theta_ref`, default 1, so
every earlier run is unchanged: `next_runs/tests/test_solver_defaults.py` compares HEAD and the
new solver bit for bit, including the `acc_Zh_R30` settings for 300 steps). Environment:
`SL_AEFF`, `SL_DTHETA`, `SL_XSW`, `SL_SEED`, `SL_N`, `SL_L`, plus `SL_DT` (time step, for the
convergence pilot), `SL_OUT_DIR`, `SL_GPU`, and test-only overrides (see the script docstring).
Usage: `SL_AEFF=3.3 SL_SEED=0 python review/run_self_limited.py`, one run per process (several
fit on one GPU as in `review/submit_step3.sh`); output
`review/out/sl_A3.3_dth0.03_x-0.30_N256_L512_seed0.npz` with `c_core`, `c_wing`, the stage
boundaries and the full series. Besides 'reached' and 'stall', stage 2 also ends 'quiet' if
`W_s` stays below `10⁻³ W*` for `T_STALL` (no turbulence: then a warning is printed at the
switch too), and 'cap' after `10⁸ ω_p⁻¹` (a failed run). CPU smoke test:
`next_runs/tests/test_self_limited.py`.

**Parameters.** All at the `Zh` point: 2D, `E_DP = 3e-4`, `|ζ₀| = 1.264e-3`, `N = 256`,
`L = 512`, `dt = 2` (as `ZhA25`), relax_rate `0`, seed noise 1e-12. The self-sweep rate is
`κ P_in` with `κ = rel_shift/C`; for a target `A_eff`,
`κ = 2|ζ₀|³/(A_eff² E_DP² g_max) = 0.0321/A_eff²` [`ω_p/W*`]. Choose `C` so the plasma heats by
`δθ` over the slide: `C = c_guess|ζ₀|/(κ δθ)` with `c_guess = 2.5`; then
`rel_shift = κC = c_guess|ζ₀|/δθ`.

| Run | `A_eff` | `δθ` | `κ` [`ω_p/W*`] | `C` [`W*`] | `rel_shift` [`ω_p`] | Seeds | Est. GPU-h |
|---|---|---|---|---|---|---|---|
| L1-0 pilot | 3.3 | 0.03 | 2.95e-3 | 35.7 | 0.105 | 0, 1 | 0.3 each |
| L1-0-dt1 convergence | 3.3 | 0.03 | 2.95e-3 | 35.7 | 0.105 | 0 | 0.6 |
| L1-1 | 10 | 0.03 | 3.21e-4 | 328 | 0.105 | 0, 1 | 0.7 each |
| L1-2 | 30 | 0.03 | 3.57e-5 | 2950 | 0.105 | 0, 1 | 4 each |
| L1-3 | 100 | 0.03 | 3.21e-6 | 3.28e4 | 0.105 | 0 | ~20 |
| L1-4 heated | 30 | 1.0 | 3.57e-5 | 88.5 | 3.16e-3 | 0 | ~9 |
| L1-5 fixed, `T_i/T_e = 0.5` | — | — | — | — | — | 0 | 0.3 |

- **First step: convergence of the heated solver** (external review §5b: the heated solver
  couples RK4 waves to an explicit Euler temperature update and refreshes its coefficients at a
  tolerance, and no convergence test exists for quantities fed to the bounds). Run L1-0 seed 0
  at `dt = 2` and again at `dt = 1` (`SL_DT=1`). Accept if `c_core + c_wing` (and `Q_in` at the
  end) changes by less than 3%; otherwise run the ladder at `dt = 1`.
- L1-0 must reproduce `c ≈ 2.3` minus the excluded approach part (expect `c_core + c_wing ≈
  1.9–2.1`). Note: stage 2 ends at `Δ_eff = +1.5|ζ₀|` at the latest, so `c_core` alone is
  capped at `1.5 − (−0.3) = 1.8` (plus one chunk of overshoot); compare the sum. If it does not
  match, fix the design before L1-1.
- **[PROVISIONAL] `A_eff` ladder.** Run L1-3 only if `c` changes by more than 10% between
  `A_eff = 10` and 30. Expectation from the unheated sweeps: `c` rises slightly with `A_eff`
  (unheated `f` falls from 0.70 at `A ≈ 6` to 0.56 as `A → ∞`, which would lower `c`; the
  `R = 9` runs at `A_eff ≈ 11` sat 17% above the quasi-static model). Either direction matters:
  the bound moves as `c^{-1/p} ≈ c^{-1.4}`.
- **L1-4** heats the gas by order one, as at the real bound (`ΔT_e/T₀ ≈ 0.95`). The box must
  grow with temperature (turbulence scale `∝ T^0.65`): `N = 384`, `L = 768` **[PROVISIONAL]**.
  Model limitation: `HeatedZakharov` keeps `T_i/T_e` fixed, so ions heat with the electrons,
  whereas in the IGM `T_e/T_i → 2`. L1-5 bounds this separately.
- **L1-5**: fixed resonance at `E_DP = 3e-4`, `N = 256`, `L = 512`, `T_end = 3e4`, dt 2,
  `Ti_over_Te = 0.5` (`run_zakharov.py` label `Zh-TiTe0.5-fixed`, override
  `{'Ti_over_Te': 0.5}`, which `Zs-Ti` used at 0.3); compare `|ζ|` and `P_in` with `Z3d-2d-fixed`/`Zh`. A full line profile at
  `T_i/T_e = 0.5` would need a detuning scan (`python/detune_scan.py` is fixed at
  `E_DP = 1e-4`, `T_i = T_e`; extend it only if `|ζ|` moves by more than 10%).

**Analysis.** `c` against `A_eff`; `f·R → const` is automatic in this design (`R = ∞`), so also
compare `c_core` with the quasi-static `c(R → ∞)` from `review/check_accumulated_shift.py` on the
core profile (2.5). Recompute `ε/ε_lin = (R_lin/c)^{1/p}` with `R_lin = 20.1–20.4`, `p = 0.70`
(notebook 09, Lyman-α table) and the narrowing factor 1.21; update `sec_analytic_notes.tex`
(Lyman-α numbers) and `SUMMARY.md`.

**What would change the claim.** `c ≈ 1` instead of 2.3 raises the weakening from ~22× to ~70×
(Li's bound still safe by ~12×). The `p ≤ 1` cap (≤ 130×) assumes `c = 1.9`; it scales as `1/c`.

---

### B. Three dimensions (priority 1)

**Question.** Is the slow-sweep limit `f_∞` the same in 3D as in 2D (0.56)? What is the 3D
linewidth exponent?

**What exists.**

| Label | Kind | `E_DP` | Grid | Result | File (`data/tables/`) |
|---|---|---|---|---|---|
| `Z3p-fixed` | fixed resonance | 1e-4 | `N 256, L 512`, dt 2 | `|ζ|`, `P_ss` | `zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed0_v0.npz` |
| `Z3long` | fixed, to 3e5 | 1e-4 | same, seed 1 | `|ζ₃D| = 4.64e-4`, no ageing | `..._wdot0e+00_seed1_v0.npz` |
| `Z3p` | sweep `ω̇ = 1e-8`, window ±2e-3 | 1e-4 | same | `f = 0.614`, transitional (ignites at the crossing with 21% of `Q_lin` in the pump) | `..._wdot1e-08_seed0_v0.npz` |
| `Z3e3-fixed` | fixed | 3e-4 | `N 256, L 512` | second drive for `p₃D` | `zak3d_Edp3e-04_N256_L512_nus0.5_wdot0e+00_seed0_v0.npz` |
| `Z3d-fixed`, `Z3d` | fixed; sweep `1e-7` | 3e-4 | `N 256, L 768` (dx 3) | `A ≈ 4` | `zak3d_Edp3e-04_N256_L768_*` |
| 3D detuning scan | 16 fixed-detuning runs of 3e4 | 1e-4 | `N 256, L 512`, seed 1 | scan limit 0.53 ± 0.05, no turbulent point below resonance | `data/detune/detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz` |

The 2D limit was rebuilt (`an.adiabatic_f_infinity()`, notebook 03) from: ramp-and-hold runs
below resonance (`data/verification/rhold_x*`, `hold_x*`; `review/run_ramp_hold.py`,
`run_adiabatic_hold.py`), the hot branch of the 2D scan above resonance, two long hot runs at
`x = +0.5, +1.0` (`long_hot_x*`; `review/run_offresonance_long.py`) and the late half of `Zlong`
at `x = 0`. B repeats this recipe in 3D.

**B1. 3D ramp-and-hold runs below resonance.** `RH_NDIM=3 RH_X=<x> RH_T=<hold> python
review/run_ramp_hold.py` (done: 3D uses `N = 256`, `L = 512`, `dt = 2`, seed 1 as the 3D scan,
and `ZETA_REF = 4.64e-4`; output `review/out/rhold3d_x{x:+.2f}_L512_seed1.npz`, 2D names
unchanged). Ramp `-6 → -1.5 ζ_ref` at `3.45e-8`, then `-1.5 → x` at `1e-8`, then hold. The
script writes no checkpoints: ask for ~1.3× the estimated wall time.

The 3D box threshold is computed (`review/check_ignition_threshold_3d.py`, CPU, result in
`next_runs/ignition_threshold_3d.txt`): `|Δ_th| = 4.729e-4 ω_p`, i.e. `x = −1.019` in units of
`ζ_ref,3D`, the same absolute detuning as the 2D `L = 512` box (`−0.685 ζ_ref,2D`): the first
unstable box mode is `(1,0,0)` in both, and only `ζ_ref` differs. The earlier list
(−0.75 … −0.25) lay entirely inside the threshold (all would ignite, no quiet point). The set
below brackets the threshold at the absolute detunings of the 2D holds, so that the linear
physics is identical and any 2D/3D difference is nonlinear, and adds two ignited points near
resonance for a 3D `f_∞` from holds:

| Hold `x = Δ/ζ_ref,3D` | Same `Δ` as 2D hold | Expected | Hold time | Est. GPU-h |
|---|---|---|---|---|
| −1.12 | −0.75 | quiet (10% outside the box threshold) | 1.5e5 | 5.5 |
| −1.07 | −0.72 | quiet, marginal (5% outside): twin of the decisive 2D point | 1.5e5 | 5.5 |
| −0.92 | −0.62 | ignites slowly (`γ = 1.3e-4`, ignition 1.2–1.8e5 after the ramp) | 3e5 | 9.3 |
| −0.82 | −0.55 | ignites clearly (`γ = 2.3e-4`, ignition 0.7–1.0e5) | 2.5e5 | 8.2 |
| −0.60 | −0.40 | ignited, near resonance | 2e5 | 7.2 |
| −0.40 | −0.27 | ignited, near resonance | 2e5 | 7.5 |
| **B1 total** | | | | **~43** |

GPU-h include the ramp (`6.05e4 ω_p⁻¹` at `3.45e-8`, then `(x + 1.5)·4.64e-4/1e-8`) at 5.8
steps/s with `dt = 2`.

- **[PROVISIONAL] exact hold values:** they come from a linear estimate of the threshold. The 2D
  holds ignited after 26–41 e-folds, with growth rates within ~15% of the linear ones and `W0` up
  to 12% off its adiabatic value; the 3D seed noise per mode is ~54× lower (~4 more e-folds).
- **Settled (owner, 2026-12-29):** the longer holds for the slowly igniting points (2.5e5 at
  −0.82, 3e5 at −0.92; 1.5e5 is enough for the quiet ones); the two near-resonance holds are
  required, not optional (they are needed for a 3D `f_∞` from holds); the box stays
  `N = 256`, `L = 512`. Rejected: a `L = 384` box (its threshold would move the set to about
  −1.03, −0.98, −0.85, −0.75), because it adds a box systematic and breaks consistency with the
  existing 3D data and the `Z3long` checkpoint.
- *Hold time of −0.60 and −0.40:* the pump there is `(0.82/0.60)² ≈ 1.9×` and `4.2×` that at
  −0.82, so they ignite faster than −0.82 (within ~5e4 of the end of the ramp; estimate, not
  computed). The hold mean starts at the later of half the hold and ignition + `6e4`
  (`an._hold_late_power`), so a 2e5 hold leaves a ~1e5 averaging window, as the 2.5–3e5 holds
  do at −0.82 and −0.92. Check that `P_in` has a flat late half; rerun longer if not.

**B2. 3D long hot runs above resonance.** `LONG_NDIM=3 LONG_BRANCH=hot LONG_X=0.5 python
review/run_offresonance_long.py` and `LONG_X=1.0` (done: 3D uses `N = 256`, `L = 512`, `dt = 2`,
seed 1, `ZETA_REF = 4.64e-4`, and the `Z3long` final checkpoint as hot state, found in
`data/raw/zakharov/` or `next_runs/checkpoints/`, see §1.1; output
`review/out/long3d_hot_x+0.50.npz`, 2D names unchanged), `T_LONG = 3e5`: ~7 GPU-h each (14).
No checkpoints: ask for ~10 h of wall time. *Why:* in 2D the scan's 3e4-long points at these
detunings were replaced by 3e5 runs; the 3D profile needs the same. Required with B1 (owner,
2026-12-29).

**B3 (optional). One slow 3D sweep.** Label `Z3slow` in `python/run_zakharov.py` (added):

```python
('Z3slow', 3, 256, 512.0, 1e-4, 3e-9, 1.5*4.64e-4/3e-9, 4.5*4.64e-4/3e-9, 2.0),
```

`A = 4.64e-4/√3e-9 = 8.5`, window `-1.5..+3 |ζ₃D|`, `3.5e5` steps, ~17 GPU-h. Optional (owner,
2026-12-29): the 3D slow-sweep estimate comes from the B1 holds; B3 is a direct-crossing
cross-check and may not yet be asymptotic at `A ≈ 8.5`.
- **What is lost without B3.** With B3 optional, the paper's 3D slow-sweep value rests only on
  the hold method of B1, with no direct 3D crossing to compare. In 2D the same method gave
  `f_∞ = 0.559 ± 0.055` and the direct slow crossing `ZA40` (`A ≈ 40`) agreed at 0.573, which is
  why the holds are trusted; but a referee could ask for a direct 3D crossing. B3 is therefore
  the first optional run to add if compute allows, as a consistency check, not a measurement
  of the asymptote (at `A ≈ 8.5` it may not be asymptotic yet).
- **[PROVISIONAL] rate.** 3e-9 is the slowest affordable on this grid. Purpose: a sweep in the
  collapse-first class (pump peak ≲ 3% of `Q_lin`) to compare with the 3D hold reconstruction,
  not a measurement of `f_∞` itself. `1e-9` (`A ≈ 15`) costs ~50 GPU-h. A smaller box
  (`N = 192`, `L = 384`, 2.4× cheaper) would allow `1e-9` at ~21 GPU-h but changes the box
  (2D showed box effects on `p`).
- **[PROVISIONAL] window.** 2D deposits are complete by `+3|ζ|`; unknown in 3D. If `P_in` at the
  end exceeds 1% of its peak, continue to `+5|ζ₃D|` (+6 GPU-h; the run resumes).

**B4 (optional). Third 3D drive.** Fixed resonance at `E_DP = 3e-5`, `N = 384`, `L = 768`
(80 GB GPU), `T_end = 3e5`, ~25 GPU-h, to fit `p₃D` from three drives. **[PROVISIONAL]**: the 2D
runs at 3e-5 used `L = 1536`; a 3D box that size is unaffordable, so this point carries a box
systematic. Alternative: repeat `Z3e3` at `L = 768` (same cost) to measure the box effect at a
known drive.

**Analysis.** A 3D version of `an.adiabatic_f_infinity()` (same profile recipe: quiet below the
3D threshold `x = −1.019`, ignited holds up to resonance, 3D scan hot branch above, long runs
replacing the scan at `+0.5`, `+1`, late half of `Z3long` at 0; not written yet, §4). Compare
with B3's `f` if B3 is run. Notebook 03 (3D
paragraphs), `SUMMARY.md` ("Three dimensions" in "What it rests on").

**What would change the claim.** 3D `f_∞ ≈ 0.4` instead of 0.56 moves the FIRAS weakening from
1.33× to ~1.6×; the order-one claim stands. A larger `p₃D` strengthens the Lyman-α self-limit
(the bound weakens) up to the `p ≤ 1` cap.

---

### D. Heated sweeps at the low-mass FIRAS point (priority 1)

**Question.** Does the quasi-static self-detuning model (`an.self_detuned_factor`) hold at the
heating that the `z = 3×10⁴` (`m ≈ 1e-7 eV`) solution needs? Since REVIEW_4 each published FIRAS
curve is solved at its own normalization (notebook 09, I3). At `z = 3e4` the McDermott–Witte curve
needs mean heating `D = 68.4` and shift/linewidth `σ = 33.3` (`ε/ε_lin = 5.38`), and the Arias
curve `D = 14.7`, `σ = 16.7` (`4.03`), both outside the tested range (`D ≤ 7.3`). Before
REVIEW_4 one shared solve gave `D = 43`, `σ = 24.9`, `ε/ε_lin = 4.75`.

**Targets (owner, 2026-12-29).** D1/D2 test the McDermott–Witte point (`D ≈ 68`, `σ = 33.3`),
D3 the Arias point (`D ≈ 15`, `σ = 16.7`), so each curve's `z = 3e4` entry is tested at its
own heating rather than interpolated.

**What exists.** Compton-balanced heated sweeps at the `Zh` point (`E_DP = 3e-4`, `ω̇ = 1e-8`,
window `-1.5..+3|ζ₀|`, dt 2, relax_rate `ν_r = 2e-4`):

| Label | Grid | `C` [`W*`] | Shift | Result |
|---|---|---|---|---|
| `Zheat-C10`, `-s1` | `N 768, L 1536` | 0.025 | none | `D ≈ 7.3` |
| `Zrel-2/10/50` | same | 0.025 | `σ = 2, 10, 50` | `f/f_ref = 0.413, 0.146, 0.054`; model/run 0.99–1.26 |
| `ZheatL-C30` | `N 1536, L 3072` | 0.0083 | none | peak `θ ≈ 30` |
| `heat-z1e5`, `heat-twin` | `N 768, L 1536` | 0.142 | `σ = 2.786` / none | at the `z = 1e5` solution: weakening 2.27 (run) vs 2.17 (model) |
| `heat-R25` | `N 768, L 1536` | 0.025 | `σ = 25` | model test at the `z = 3e4` shift, but at `D = 7.3` |

Files: `data/tables/` (labels via `data/manifest.csv`) and `review/round2/lead/gpu/heat-*.npz`.
Definitions: `review/round2/lead/run_gpu_case.py` (`HEAT_BASE`, `heat-*` cases); there
`D = 0.2330 f_heated/C` and `rel_shift = σ|ζ₀|/D`.

**Step 0: convergence of the heated solver** (first, before D1; external review §5b). The
heated solver couples the RK4 waves to an explicit Euler temperature update and refreshes its
coefficients when `θ` has moved by `THETA_TOL`; no convergence test exists for the quantities
fed to the bounds. Repeat `Zrel-10` (`run_zakharov.py` label `Zrel`, the `R = 10` member) once at
`dt = 1` instead of 2 and once at `THETA_TOL = 1e-5` instead of `1e-4`: label `Zrel-conv` (two
cases; `THETA_TOL` is now a per-case override `theta_tol`, default unchanged), ~1 GPU-h each.
Accept if `f/f_ref` changes by less than 3% in both; otherwise run D at the converged setting.

**Runs** (D1 and D3 twins added to `run_zakharov.py` `CASES` as `ZheatD1-twin` and
`ZheatD3-twin`; same window, rate, dt and `ν_r` as `HEAT_BASE`). D2, D2-s1 and D3 are not added
yet: their `rel_shift` needs the `D` measured by the twins.

| Run | Purpose | `C` [`W*`] | `rel_shift` | Grid | Est. GPU-h |
|---|---|---|---|---|---|
| D1 twin | measure `D` (no shift) | 2.7e-3 **[PROVISIONAL]** | 0 | `N 3584, L 7168` **[PROVISIONAL]** | ~7.6 |
| D2 | the McDermott–Witte `z = 3e4` point | as D1 | `33.3·|ζ₀|/D_D1` | as D1 | ~7.6 |
| D3 | the Arias `z = 3e4` point | 1.2e-2 | `16.7·|ζ₀|/D_D3twin` | `N 1536, L 3072` | ~2 (+2 twin) |
| D2-s1 | seed 1 of D2 | as D2 | as D2 | as D1 | ~7.6 |

- **`C`:** `D ∝ 1/C`; from `Zheat-C10` (`C = 0.025`, `D = 7.3`), `D = 68` needs `C ≈ 2.7e-3`,
  and `D = 15` needs `C ≈ 1.2e-2`. Heating raises `f` by about a third, so the twin's measured
  `D` sets the final `rel_shift`. Run the twin first.
- **Grid:** the turbulence scale grows as `T^0.65`; `L = 3072` served peak `θ ≈ 30` (`D ≈ 22`);
  peak `θ ≈ 1.4 D`, so ~93 at `D = 68`, hence `L ≈ 3072 (93/30)^0.65 ≈ 6400`, rounded up to
  7168 (`N 3584`, `dx = 2`; ~10 steps/s on an A100, `2.8e5` steps, ~7.6 h per run). Check: the
  sideband spectrum should not pile up at the lowest `k` (snapshots), and the twin's `f` should
  match a run at `L = 6144` to 5% if budget allows.
- **Physics limits to state:** `T_i/T_e` fixed (ions heat too); the Compton rate `ν_r = 2e-4`
  is a stand-in chosen slower than the turbulence and faster than the deposit, not the physical
  rate; the heat capacity is reduced so that the heating fits in one crossing.

**Analysis.** As notebook 09's `heat-z1e5` check: measured `f/f_ref` against the model at the
run's `(D, σ)`; then redo the I3 table with the tested range extended (`an.QS_D_TESTED`). If
model/run stays within 0.99–1.26, the `z = 3e4` entry moves from "model only" to "tested".

---

### A. Seeds of the slowest 2D sweep and the start of the sweep (priority 2)

**Question.** Is `f_∞ = 0.56` reproduced by real sweeps with an error bar, and does the abrupt
switch-on of the drive bias `f`?

**What exists.** `ZA40` (2D, `E_DP = 1e-4`, `ω̇ = 2e-10`, `A ≈ 35`, `N 256, L 512`, dt 2,
window ±2e-3, `f = 0.573`, 10.8 GPU-h); seeds exist only for the faster `Zp` (`ω̇ = 1e-8`,
`Zp`, `Zp-s1`, `Zp-s2`, `Zseed`). Start tests at the `Zp` rate (`review/run_sweep_start.py`,
`review/out/sweep_start*.npz`, `review/REVIEW.md` finding 4): a later start lowers `f`
(0.694 → 0.62–0.66), stronger seed noise lowers it further; abrupt-start oscillation estimated
below 3% on `f`.

**A1.** `ZA40` seeds 1 and 2: in `run_zakharov.py` (added, label `ZA40-seeds`, so that a job on
an empty archive does not rerun seed 0),

```python
('ZA40-seeds', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 1}),
('ZA40-seeds', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 2}),
```

~11 GPU-h each (as `ZA40`, job 62823392).

**A2 [PROVISIONAL].** Gradual switch-on. Code change: an envelope `s(t)` on the drive in
`DrivenZakharov` (`python/zakharov.py`: the drive term `-0.5j*E_DP*exp(-1j*phase(t))` in `_rhs`
and `P_in` in the diagnostics both get `s(t)`; default `s = 1` keeps every old run identical).
Proposed `s(t) = sin²(πt/2T_on)` for `t < T_on`, `T_on = 5×10⁴` (≫ `1/|Δ_start|`), on the `Zp`
sweep with its window, seeds 0–2 (~1 h each). Done: `DrivenZakharov(..., T_on=...)` (envelope
off at `T_on = 0`, bit-identical to before), `run_zakharov.py` override `T_on`, label `Zp-Ton`
(three seeds). If `f` moves by more than 0.03, repeat on `ZA40`
(~11 h). Alternatives: start the abrupt sweep much further out (`SW_START = -10 Δ_th` in
`run_sweep_start.py`, no code change), where the switch-on transient is smaller.

**Analysis.** Notebook 03 (`f` against `A`, the `A ≈ 35` point with seed scatter) and
notebook 05 (statistics). `f_∞` from holds and from sweeps should agree within the combined
error; a difference above ~0.1 would mean the hold reconstruction misses something.

---

### C. Weak drive at higher adiabaticity (priority 2)

**Question.** Is `f` independent of drive at weak drive in the slow class? Below `3e-5` every
sweep has `A ≈ 6` and one seed; the `E^{0.044}` decline is disfavoured at only 1.8–3.3σ.

**Runs.** Each repeats an existing sweep with only the rate changed (4× slower, `A ≈ 12`), same
grid and window, so the comparison is clean:

| Run | Reference | `E_DP` | `ω̇` | Window | Grid | Steps | Est. GPU-h |
|---|---|---|---|---|---|---|---|
| C1 | `Zw3e-6-A6` (`ω̇ = 7.8e-11`, `f = 0.578`) | 3e-6 | 1.885e-11 | `-1.5..+3 |ζ|`, `|ζ| = 5.21e-5` | `N 1536, L 3072`, dt 2 | 6.2e6 | ~33 |
| C2 | `Zw1e-5-A6` (`ω̇ = 5e-10`) | 1e-5 | 1.09e-10 | ±8.6e-4 (as reference) | `N 1024, L 2048`, dt 2 | 7.9e6 | ~18 |

```python
('Zw3e-6-A12', 2, 1536, 3072.0, 3e-6, 1.885e-11, 1.5*5.21e-5/1.885e-11,
 4.5*5.21e-5/1.885e-11, 2.0),
('Zw1e-5-A12', 2, 1024, 2048.0, 1e-5, 1.09e-10, 8.6e-4/1.09e-10, 1.72e-3/1.09e-10, 2.0),
```

(Added to `run_zakharov.py`.)

- **[PROVISIONAL] window.** The weak-drive windows start at `-1.5|ζ|`, later (relative to the
  ignition threshold) than the strong-drive ones; the first review showed the start moves the
  ignition point. Keeping the reference's window isolates the rate. An earlier start
  (`-3.7 Δ_th`, as `Zp`) costs ~50% more and is the alternative if C1 ignites at the window edge.
- **[PROVISIONAL] seeds.** One seed each; add seed 1 of C1 (~33 h) only if C1 and C2 disagree
  with 0.56 by more than 0.06.

**Analysis.** Notebook 08 (`f` against drive and against pump peak; the slope fit). The claim
"`f` flat with drive" becomes a measurement in the slow class at three drives.

---

### L2. Linewidth at weaker drive (priority 3, optional)

**Question.** The Lyman-α estimate needs `|ζ|` at the bound's drive, `E_DP ≈ 1e-8`, two decades
below the weakest fixed-resonance run (`Zw3e-6-fixed`; the weakest sweep is `1e-6`).

| Run | `E_DP` | Grid | `T_end` | Est. GPU-h |
|---|---|---|---|---|
| L2-1 | 1e-6 | `N 2048, L 4096`, dt 2 | 4.5e6 | ~20 |
| L2-2 | 3e-7 | `N 3072, L 6144`, dt 2 **[PROVISIONAL]** | 1e7 | ~100 |

Labels `Zw1e-6f` and `Zw3e-7f` in `run_zakharov.py` (added).

- *Box:* `L ∝ E^-0.3` as in the existing family (`L = 3072` at 3e-6). *Length:* settling time
  `∝ 1/|ζ|`, scaled from `Zw3e-6-fixed` (1.5e6).
- L2-1 also tests whether the turbulence below the ion-acoustic line (`E_DP ≲ 5e-6`, subsonic)
  keeps the same exponent.

**Analysis.** Refit `an.zeta_power_law` with the new labels in `ZETA_FIT_LABELS`; redo the
Lyman-α table (notebook 09) and the numbers in `sec_analytic_notes.tex`.

---

### E. Kinetic energy accounting, seeds and convergence (priority 1)

Priority 1 since 2026-12-29 (owner's decision): the simulations now carry the paper's main
claim, so the independent kinetic code has to back it.

**Question.** The 2D electrostatic PIC sweeps give `f = 0.45–0.64`, all seed 0, one resolution;
`H3` and `H3-cool` (`E_DP = 3e-4`) sit 1.8–2.9 single-run standard deviations below the fluid
value. Is the kinetic deposit lower than the fluid one?

**E0. Energy accounting — done 2026-12-29 (job 64160186, 0.47 GPU-h).** `P1` ended with
`budget_err/Q_in = 0.0492` (`data/tables/esp2d_Edp1e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0.npz`).
The cause is not the filter but numerical heating: `budget_err` grows linearly from `t = 0`, long
before any absorption (`1.17e-7 W* ω_p`, the heating rate of `validate_espic.py` V4; at
`t = 1e5`, `budget_err = 0.0117` while `Q_in = 0.0109`), and `1.17e-7 × 4e5 = 0.047 = 4.9% Q_in`.
Discrete identity (`python/espic.py` docstring): the leapfrog kick gives per particle
`m(|v⁺|² − |v⁻|²) = 2q dt E_p·v̄` exactly, so the kinetic energy changes by the work of the drive
(this is `Q_in` as already defined: same `E`, same centred velocities), of the uniform mode
(returned to `U0` up to a bounded centring term) and of the grid field (`Q_grid`, new). The
grid field's energy is `U_int = <ρφ>` with the filtered Green's function (`U_grid` weights the
filter twice); `U_int + Q_grid` would be conserved only if the CIC gather of the spectral
gradient were the gradient of the CIC-interpolated potential, which this momentum-conserving
scheme does not satisfy, so `Q_num = Q_grid + ΔU_int` is energy the scheme creates. New columns
(old ones unchanged): `U_int`, `Q_grid`, `Q_num`, `budget_res` (= `budget_err − Q_num −
Δ(U_grid − U_int)`). Test (`next_runs/tests/test_espic_energy.py`; outputs and numbers in
`data/verification/e0_energy/`): reduced `P1` (`L = 128`, dx 1, 256 ppc, `E_DP = 1e-4`, `P1`'s
window ±2e-3 swept at `ω̇ = 1e-7`, `f = 0.582`): old residual `5.14%` of `Q_in`, `Q_num = 5.21%`,
filter term `Δ(U_grid − U_int) = 0.03%`, new residual `budget_res/Q_in = −3.8e-4` at the end
(largest `2.2e-3` at the turbulence peak: the `O(dt²)` term `−dt² U/2` of `K = m v⁻·v⁺`;
without it `6e-5`). Pusher bit-identical to HEAD (GPU: same state in, 200 steps; CPU stand-in:
whole runs, every old column). `Q_in` unchanged (definition and code). Consequence: no
correction to `f`; the heating only warms the plasma (`P1`: `+0.047 W*`, 2.3% of the electron
thermal energy by the end, ~1% at the crossing; `H3`: 1.0% of `Q_in`). The stored `P1`, `H3`
tables need no recomputation (their `budget_err` is `Q_num` up to the 0.03% filter term), and a
checkpoint cannot give `Q_grid` retroactively. Two findings for E1–E3: (i) GPU runs are not
reproducible (atomic deposit) and diverge like independent seeds (relative `1e-2` by
`t ≈ 2000`); (ii) in the `L = 128` test box a HEAD repeat gave `f = 0.854` against `0.582`
(diverging at the first collapse), so single-run `f` scatters strongly in small boxes. Before
importing E1–E3: `python/build_data.py` `COLUMNS['espic']` needs a third tuple, the 14
`DIAG_KEYS` of `espic.py` (tables now carry the four new columns).

**Code change (done).** `python/run_espic.py` takes a per-case `seed` (in `DEFAULTS`, default 0,
passed to `ESPIC2D`, and in the tag: `seed0` as before, so old tags do not change). Cases added:
`P1-s1`, `P1-s2`, `H3-s1`, `P1-ppc512`.

| Run | Reference | Change | Label | Est. GPU-h |
|---|---|---|---|---|
| E0 | `P1` | energy diagnostic (above) | — | done (0.47) |
| E1, E2 | `P1` (`E_DP = 1e-4`, `ω̇ = 1e-8`, `L 512`, dx 1, 256 ppc, dt 0.1, 19 h) | seeds 1, 2 | `P1-s1`, `P1-s2` | ~19 each |
| E3 | `H3` (`3e-4`, 27 h) | seed 1 | `H3-s1` | ~27 |
| E4 (optional) | `P1` | 512 particles per cell **[PROVISIONAL]** (or `dt = 0.05`) | `P1-ppc512` | ~38 |

**Analysis.** Notebook 05 (kinetic against fluid). If the seed scatter covers the gap, the
kinetic deficit is noise; otherwise state a kinetic systematic and use `f_min = 0.4` in the
conservative bounds (already assumed).

---

## 4. Code changes, collected

Status on 2026-12-29: all in the working tree on top of `fb7e6ca`, tested on the CPU (the PIC
needs a GPU and was not run). Tests and how to run them: `next_runs/tests/README.md`.

| Change | File | Needed by | Must preserve | Status | Covered by |
|---|---|---|---|---|---|
| Three-stage phase, chunked stage switches, switch times, resume check | new `review/run_self_limited.py` | L1 | — | done | `test_self_limited.py` (all stages, switch logic, resume, stale part file, quiet end) |
| Switchable shift reference `theta_ref`, `set_shift()`, saved only when switched | `python/zakharov.py` (`HeatedZakharov`) | L1 | `acc_*`, `Zrel`, `Zheat` runs bit-for-bit | done | `test_solver_defaults.py` (HEAD vs new, bit-identical incl. `acc_Zh_R30` settings, checkpoints identical); `test_solver_new_options.py` |
| `ndim` option (3D) | `review/run_ramp_hold.py` (`RH_NDIM`), `review/run_offresonance_long.py` (`LONG_NDIM`) | B1, B2 | 2D defaults and file names | done | `test_3d_options.py` (2D bit-identical to HEAD; 3D runs; hot-state lookup) |
| 3D `adiabatic_f_infinity` | `python/analysis.py` | B analysis | 2D function unchanged | not done (post-run analysis) | — |
| New cases `ZA40-seeds`, `Zp-Ton`, `Z3slow`, `Zw3e-6-A12`, `Zw1e-5-A12`, `Zrel-conv`, `ZheatD1-twin`, `ZheatD3-twin`, `Zh-TiTe0.5-fixed`, `Zw1e-6f`, `Zw3e-7f` | `python/run_zakharov.py` `CASES` (D2/D3 shifted runs wait for the twins); planned Zakharov runs in `python/build_data.py` `RUNS` (status 'missing') | A, B3, C, D, L1-5, L2 | existing tags | done (not run) | `test_drivers.py` (old tags unchanged, new tags distinct); `test_registry.py` |
| Per-case `THETA_TOL` (`theta_tol` override) | `python/run_zakharov.py` | D step 0 | default `1e-4`, tags | done | `test_drivers.py` |
| Drive envelope `s(t)` (`T_on`, `envelope()`, `use_envelope`) | `python/zakharov.py`; `run_zakharov.py` override `T_on` | A2 | `s = 1` by default, not even evaluated | done | `test_solver_defaults.py`; `test_solver_new_options.py` (budget closes, `s = 1/2` equals `E_DP/2`) |
| Per-case seed, cases `P1-s1`, `P1-s2`, `H3-s1`, `P1-ppc512` | `python/run_espic.py` | E | existing tags | done (not run: GPU only) | `test_drivers.py` (tags) |
| Consistent work/energy accounting (`U_int`, `Q_grid`, `Q_num`, `budget_res`) | `python/espic.py` (diagnostic only), `run_espic.py` (resume, progress line) | E0 | particle dynamics, old columns | done | `test_espic_energy.py` (CPU 9/9; GPU job 64160186: pusher bit-identical, residual 5.1% → 4e-4) |
| Safeguard: exit status 1 when a case failed | `python/run_zakharov.py`, `python/run_espic.py` (`submit.sh` passes the status on) | all | — | done | `test_drivers.py` |
| Safeguard: checkpoint/part-file consistency (`ckpt_t`, `ckpt_chunk` in the part file; stale pair raises, old part files warn) | `run_zakharov.py`, `run_espic.py`, `review/run_accumulated_shift.py`, `review/run_self_limited.py` | all | checkpoint contents unchanged | done | `test_drivers.py`, `test_self_limited.py` |
| Safeguard: loader validation (explicit relative tolerances per parameter, dt and seed, time ordering and gap at the join) | `python/analysis.py` (`_splice_production`, `load_verification`, `load_holds`) | analysis | all stored files load, `f_∞ = 0.55934` | done | every verification label, `load_holds`, `load_long_hot`, `adiabatic_f_infinity` rerun (unchanged) |

Known property, unchanged from before: a heated run (`HeatedZakharov`) that resumes from a
checkpoint rebuilds its operators at the checkpoint's `θ`, while the uninterrupted run keeps
those of its last rebuild (within `THETA_TOL`); resumed heated runs therefore differ slightly
from uninterrupted ones (in a tiny, strongly driven test box: `6e-8` in the final `Q_in` after
one resume, `1e-2` after two, as the turbulence amplifies the perturbation), while unheated
runs resume bit-identically.

---

## 5. Open decisions (not settled; revisit after the pilots)

1. **L1 design** (three-stage with `R = ∞`) versus single-rate sweeps at finite `R`; switch
   point `Δ_sw`; whether the `A_eff = 100` run is needed.
2. **3D:** the exact hold values (from a linear threshold estimate; check the quiet/ignited
   split after the first runs). Settled: holds, hold lengths, box `L = 512`, B2 required, B3
   and B4 optional.
3. **D:** targets settled (`D ≈ 68` McDermott–Witte, `D ≈ 15` Arias); open: heat capacity and box
   of D1 (`C = 2.7e-3`, `L = 7168` are estimates; the twin's measured `D` decides).
4. **A2:** the shape and length of the switch-on envelope.
5. **C:** window start, number of seeds.
6. **L2:** whether to run it at all; it strengthens the paper but no claim rests on it. E is
   priority 1; open there: E4 (ppc or dt), and how much a single PIC run scatters (GPU runs are
   not bit-reproducible; two repeats in the `L = 128` E0 box gave `f = 0.58` and 0.85), which
   sets how many seeds E needs.
7. **Not planned, possibly needed later:** electromagnetic (transverse) sidebands and magnetic
   fields (the Entity PIC route, `entity_scripts/`), dark-ages ionization (`10⁻⁴`), masses
   below `10⁻⁸ eV`. See `SUMMARY.md`, "Limitations".
