# Run plan: the simulations still needed for the paper

Technical handoff for whoever runs these next (person or AI agent, on any GPU cluster). The
plain-language version is `README.md` in this folder. Written 2026-12-29 against commit
`9b3ab9d` of `main`.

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
| L1 | 1 | the self-limited heating that sets the Lyman-α bound | 20–40 |
| B | 1 | `f_∞` and the linewidth in 3D | 55–85 |
| D | 1 | the self-detuning model at heating `D ≈ 15–45` (FIRAS below `3×10⁻⁷ eV`) | ~16 |
| A | 2 | `f_∞` from real sweeps with seeds, and the effect of the abrupt start | ~30 |
| C | 2 | `f` independent of drive at weak drive and higher adiabaticity | ~50 |
| L2 | 3 | the linewidth at drives closer to the bounds | ~120 |
| E | 3 | kinetic (particle-in-cell) seeds and convergence | ~95–130 |

Recommended minimum for a paper: L1, B and D, about 90–140 GPU-h. One GPU-h is one hour on one
A100 GPU (on NERSC's shared queue, 1/4 node-hour).

---

## 1. Setting up on a new cluster

### 1.1 Code and data

```bash
git lfs install
git clone git@github.com:GabrieleMonte/dark_photon_nl_plasma.git   # private; ask for access
cd dark_photon_nl_plasma && git lfs pull                             # data/**/*.npz, review/**/*.npz
```

- **In git:** all code; every run's full diagnostic table (`data/tables/{tag}.npz`, 87 runs);
  `data/manifest.csv` (one row per run: label, parameters, file, job, cost); the detuning scans
  (`data/detune/`); the review runs (`review/out/`, `review/round2/`, `data/verification/`).
- **Not in git:** the raw archive `data/raw` (a symlink at NERSC to
  `/global/cfs/cdirs/m3166/gab97/dark_photon_nl_plasma/raw`, 34 GB: raw `.dat` tables, field
  snapshots, final checkpoints). Off NERSC, replace the symlink with an empty directory
  (`rm data/raw && mkdir -p data/raw/zakharov data/raw/espic`); the drivers write there.
- **Checkpoints needed by this plan** (only from the NERSC archive, or regenerated):

  | File in `data/raw/zakharov/` | Size | Needed by | To regenerate |
  |---|---|---|---|
  | `zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz` (final state of `Z3long`) | 1.3 GB | B3 (3D long hot runs) | `ZAK_LABELS=Z3long` in `python/run_zakharov.py`, 7.1 GPU-h |

  Everything else starts from noise.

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

**Code changes.**
- A drive phase with three stages: subclass `HeatedZakharov` and override `phase(t)`, as
  `RampHoldZakharov` in `review/run_adiabatic_hold.py` (keep the phase continuous). Stage ends
  depend on the state (`Δ_eff`, `P_in`), so advance in short chunks and switch between chunks;
  store the switch times.
- Shift relative to the switch temperature: `HeatedZakharov._set_theta` adds
  `1j*rel_shift*(theta - 1)` (`python/zakharov.py` line ~509). Add an attribute
  `theta_ref = 1.0` and use `(theta - self.theta_ref)`; at the switch set `rel_shift`,
  `theta_ref = θ_sw` and call `_set_theta(self.theta)` to rebuild. Default behaviour must stay
  identical (rerun `acc_Zh_R30_seed0` for 1e5 steps and compare to 1e-12).
- Environment variables: `SL_AEFF`, `SL_DTHETA` (target `θ_end − 1`), `SL_XSW`, `SL_SEED`,
  `SL_N`, `SL_L`.

**Parameters.** All at the `Zh` point: 2D, `E_DP = 3e-4`, `|ζ₀| = 1.264e-3`, `N = 256`,
`L = 512`, `dt = 2` (as `ZhA25`), relax_rate `0`, seed noise 1e-12. The self-sweep rate is
`κ P_in` with `κ = rel_shift/C`; for a target `A_eff`,
`κ = 2|ζ₀|³/(A_eff² E_DP² g_max) = 0.0321/A_eff²` [`ω_p/W*`]. Choose `C` so the plasma heats by
`δθ` over the slide: `C = c_guess|ζ₀|/(κ δθ)` with `c_guess = 2.5`; then
`rel_shift = κC = c_guess|ζ₀|/δθ`.

| Run | `A_eff` | `δθ` | `κ` [`ω_p/W*`] | `C` [`W*`] | `rel_shift` [`ω_p`] | Seeds | Est. GPU-h |
|---|---|---|---|---|---|---|---|
| L1-0 pilot | 3.3 | 0.03 | 2.95e-3 | 35.7 | 0.105 | 0, 1 | 0.3 each |
| L1-1 | 10 | 0.03 | 3.21e-4 | 328 | 0.105 | 0, 1 | 0.7 each |
| L1-2 | 30 | 0.03 | 3.57e-5 | 2950 | 0.105 | 0, 1 | 4 each |
| L1-3 | 100 | 0.03 | 3.21e-6 | 3.28e4 | 0.105 | 0 | ~20 |
| L1-4 heated | 30 | 1.0 | 3.57e-5 | 88.5 | 3.16e-3 | 0 | ~9 |
| L1-5 fixed, `T_i/T_e = 0.5` | — | — | — | — | — | 0 | 0.3 |

- L1-0 must reproduce `c ≈ 2.3` minus the excluded approach part (expect `c_core ≈ 1.9–2.1`).
  If it does not, fix the design before L1-1.
- **[PROVISIONAL] `A_eff` ladder.** Run L1-3 only if `c` changes by more than 10% between
  `A_eff = 10` and 30. Expectation from the unheated sweeps: `c` rises slightly with `A_eff`
  (unheated `f` falls from 0.70 at `A ≈ 6` to 0.56 as `A → ∞`, which would lower `c`; the
  `R = 9` runs at `A_eff ≈ 11` sat 17% above the quasi-static model). Either direction matters:
  the bound moves as `c^{-1/p} ≈ c^{-1.4}`.
- **L1-4** heats the gas by order one, as at the real bound (`ΔT_e/T₀ ≈ 0.95`). The box must
  grow with temperature (turbulence scale `∝ T^0.65`): `N = 384`, `L = 768` **[PROVISIONAL]**.
  Model limitation: `HeatedZakharov` keeps `T_i/T_e` fixed, so ions heat with the electrons,
  whereas in the IGM `T_e/T_i → 2`. L1-5 bounds this separately.
- **L1-5**: fixed resonance at `E_DP = 3e-4`, `N = 256`, `L = 512`, `T_end = 3e4`,
  `Ti_over_Te = 0.5` (`run_zakharov.py` override `{'Ti_over_Te': 0.5}`, which `Zs-Ti` used at
  0.3); compare `|ζ|` and `P_in` with `Z3d-2d-fixed`/`Zh`. A full line profile at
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

**B1. 3D ramp-and-hold runs below resonance.** `review/run_ramp_hold.py` with a new
`RH_NDIM=3` option (code change: pass `ndim` to `DrivenZakharov`, use `N = 256`, `L = 512`,
`dt = 2`, seed 1 as the 3D scan, and `ZETA_REF = 4.64e-4`). Ramp `-6 → -1.5 ζ_ref` at
`3.45e-8`, then `-1.5 → x` at `1e-8`, then hold.

| Hold `x = Δ/ζ_ref` | Hold time | Est. GPU-h |
|---|---|---|
| −0.75, −0.55, −0.40, −0.25 **[PROVISIONAL]** | 1.5e5 **[PROVISIONAL]** | ~6 each (24) |

- *Why these points:* the 2D holds that defined `f_∞` were at −1.0, −0.75, −0.72, −0.65, −0.55,
  −0.40, −0.25; the 2D box threshold is `x_th = -0.685` (`an.X_TH_BOX`). The 3D threshold is not
  known; compute it first with `review/check_ignition_threshold.py` adapted to the 3D box (no GPU)
  and centre the points on it.
- *Hold time:* 2D used 3e5; 1.5e5 halves the cost. Check `P_in` has a flat late half; extend to
  3e5 (~10 h each) if not.

**B2. 3D long hot runs above resonance.** `review/run_offresonance_long.py` with `NDIM = 3`
(code change; it reads the hot state from `data/raw/zakharov/`; in 3D use the `Z3long` final
checkpoint, see §1.1) at `x = +0.5` and `+1.0`, `T_LONG = 3e5`, dt 2: ~7 GPU-h each (14).
*Why:* in 2D the scan's 3e4-long points at these detunings were replaced by 3e5 runs; check
whether the same matters in 3D. **[PROVISIONAL]** Skip if the 3D scan's late-half trend at these
points is flat within errors (`data/detune` stores block means).

**B3. One slow 3D sweep.** New label in `python/run_zakharov.py`:

```python
('Z3slow', 3, 256, 512.0, 1e-4, 3e-9, 1.5*4.64e-4/3e-9, 4.5*4.64e-4/3e-9, 2.0),
```

`A = 4.64e-4/√3e-9 = 8.5`, window `-1.5..+3 |ζ₃D|`, `3.5e5` steps, ~17 GPU-h.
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
3D threshold, ignited holds up to resonance, 3D scan hot branch above, long runs replacing the
scan at `+0.5`, `+1`, late half of `Z3long` at 0). Compare with B3's `f`. Notebook 03 (3D
paragraphs), `SUMMARY.md` ("Three dimensions" in "What it rests on").

**What would change the claim.** 3D `f_∞ ≈ 0.4` instead of 0.56 moves the FIRAS weakening from
1.33× to ~1.6×; the order-one claim stands. A larger `p₃D` strengthens the Lyman-α self-limit
(the bound weakens) up to the `p ≤ 1` cap.

---

### D. Heated sweeps at the low-mass FIRAS point (priority 1)

**Question.** Does the quasi-static self-detuning model (`an.self_detuned_factor`) hold at the
heating that the `z = 3×10⁴` (`m ≈ 1e-7 eV`) solution needs? Notebook 09 table (I3): at
`z = 3e4` the solve gives `ε/ε_lin = 4.75` with mean heating `D = 43` and shift/linewidth
`σ = 24.9`, outside the tested range (`D ≤ 7.3`).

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

**Runs** (add to `run_zakharov.py` `CASES` or to `run_gpu_case.py`; same window, rate, dt and
`ν_r` as `HEAT_BASE`):

| Run | Purpose | `C` [`W*`] | `rel_shift` | Grid | Est. GPU-h |
|---|---|---|---|---|---|
| D1 twin | measure `D` (no shift) | 4.1e-3 **[PROVISIONAL]** | 0 | `N 2560, L 5120` **[PROVISIONAL]** | ~4 |
| D2 | the `z = 3e4` point | as D1 | `24.9·|ζ₀|/D_D1` | as D1 | ~4 |
| D3 | intermediate heating | 1.2e-2 | `24.9·|ζ₀|/D_D3twin` | `N 1536, L 3072` | ~2 (+2 twin) |
| D2-s1 | seed 1 of D2 | as D2 | as D2 | as D1 | ~4 |

- **`C`:** `D ∝ 1/C`; from `Zheat-C10` (`C = 0.025`, `D = 7.3`), `D = 43` needs `C ≈ 4.2e-3`,
  and `D = 15` needs `C ≈ 1.2e-2`. Heating raises `f` by about a third, so the twin's measured
  `D` sets the final `rel_shift`. Run the twin first.
- **Grid:** the turbulence scale grows as `T^0.65`; `L = 3072` served peak `θ ≈ 30`; peak `θ` at
  `D = 43` is ~60, hence `L ≈ 3072 (60/30)^0.65 ≈ 4800`, rounded to 5120 (`dx = 2`). Check: the
  sideband spectrum should not pile up at the lowest `k` (snapshots), and the twin's `f` should
  match a run at `L = 4096` to 5% if budget allows.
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

**A1.** `ZA40` seeds 1 and 2: in `run_zakharov.py`,

```python
('ZA40', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 1}),
('ZA40', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 2}),
```

~11 GPU-h each (as `ZA40`, job 62823392).

**A2 [PROVISIONAL].** Gradual switch-on. Code change: an envelope `s(t)` on the drive in
`DrivenZakharov` (`python/zakharov.py`: the drive term `-0.5j*E_DP*exp(-1j*phase(t))` in `_rhs`
and `P_in` in the diagnostics both get `s(t)`; default `s = 1` keeps every old run identical).
Proposed `s(t) = sin²(πt/2T_on)` for `t < T_on`, `T_on = 5×10⁴` (≫ `1/|Δ_start|`), on the `Zp`
sweep with its window, seeds 0–2 (~1 h each). If `f` moves by more than 0.03, repeat on `ZA40`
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
('Zw3e-6-A12', 2, 1536, 3072.0, 3e-6, 1.885e-11, 1.5*5.21e-5/1.885e-11, 4.5*5.21e-5/1.885e-11, 2.0),
('Zw1e-5-A12', 2, 1024, 2048.0, 1e-5, 1.09e-10, 8.6e-4/1.09e-10, 1.72e-3/1.09e-10, 2.0),
```

(The first line exceeds 100 columns; wrap it when adding it.)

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

- *Box:* `L ∝ E^-0.3` as in the existing family (`L = 3072` at 3e-6). *Length:* settling time
  `∝ 1/|ζ|`, scaled from `Zw3e-6-fixed` (1.5e6).
- L2-1 also tests whether the turbulence below the ion-acoustic line (`E_DP ≲ 5e-6`, subsonic)
  keeps the same exponent.

**Analysis.** Refit `an.zeta_power_law` with the new labels in `ZETA_FIT_LABELS`; redo the
Lyman-α table (notebook 09) and the numbers in `sec_analytic_notes.tex`.

---

### E. Kinetic seeds and convergence (priority 3, optional)

**Question.** The 2D electrostatic PIC sweeps give `f = 0.45–0.64`, all seed 0, one resolution;
`H3` and `H3-cool` (`E_DP = 3e-4`) sit 1.8–2.9 single-run standard deviations below the fluid
value. Is the kinetic deposit lower than the fluid one?

**Code change.** `python/run_espic.py` has a module-level `SEED = 0` and no per-case seed. Add
`'seed'` to `DEFAULTS`, pass `pars['seed']` to `ESPIC2D(..., seed=...)`, and append `_seed{n}`
from the case (the tag already contains `seed0`, so old tags do not change).

| Run | Reference | Change | Est. GPU-h |
|---|---|---|---|
| E1, E2 | `P1` (`E_DP = 1e-4`, `ω̇ = 1e-8`, `L 512`, dx 1, 256 ppc, dt 0.1, 19 h) | seeds 1, 2 | ~19 each |
| E3 | `H3` (`3e-4`, 27 h) | seed 1 | ~27 |
| E4 | `P1` | 512 particles per cell **[PROVISIONAL]** (or `dt = 0.05`) | ~38 |

**Analysis.** Notebook 05 (kinetic against fluid). If the seed scatter covers the gap, the
kinetic deficit is noise; otherwise state a kinetic systematic and use `f_min = 0.4` in the
conservative bounds (already assumed).

---

## 4. Code changes, collected

| Change | File | Needed by | Must preserve |
|---|---|---|---|
| Three-stage phase and switchable shift reference `theta_ref` | new `review/run_self_limited.py`; `python/zakharov.py` (`HeatedZakharov._set_theta`) | L1 | `acc_*` runs bit-for-bit (default `theta_ref = 1`) |
| `ndim` option (3D) | `review/run_ramp_hold.py`, `review/run_offresonance_long.py` | B1, B2 | 2D defaults unchanged |
| 3D `adiabatic_f_infinity` | `python/analysis.py` | B analysis | 2D function unchanged |
| New cases `Z3slow`, `ZA40` seeds, `Zw3e-6-A12`, `Zw1e-5-A12`, D runs, L2 | `python/run_zakharov.py` `CASES`; `python/build_data.py` `RUNS` | B3, A1, C, D, L2 | existing tags |
| Drive envelope `s(t)` | `python/zakharov.py` | A2 | `s = 1` by default |
| Per-case seed | `python/run_espic.py` | E | existing tags |

Test each change on CPU first (`use_gpu=False`, small grid, a few hundred steps) and compare a
default-settings run with a stored one.

---

## 5. Open decisions (not settled; revisit after the pilots)

1. **L1 design** (three-stage with `R = ∞`) versus single-rate sweeps at finite `R`; switch
   point `Δ_sw`; whether the `A_eff = 100` run is needed.
2. **3D:** hold points (wait for the 3D threshold), hold length, sweep rate and box for B3,
   whether the long hot runs (B2) are needed.
3. **D:** heat capacity and box for `D = 43`; whether one intermediate point (`D ≈ 15`) suffices.
4. **A2:** the shape and length of the switch-on envelope.
5. **C:** window start, number of seeds.
6. **L2, E:** whether to run them at all; they strengthen the paper but no claim rests on them.
7. **Not planned, possibly needed later:** electromagnetic (transverse) sidebands and magnetic
   fields (the Entity PIC route, `entity_scripts/`), dark-ages ionization (`10⁻⁴`), masses
   below `10⁻⁸ eV`. See `SUMMARY.md`, "Limitations".
