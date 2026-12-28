# Second adversarial review of the swept-resonance result

Date: 2026-12-25; updated 2026-12-26 with verification runs. Scope: `python/`, `data/`, the
eleven notebooks, `SUMMARY.md`, the two `.tex` notes, and the first review
(`review/REVIEW.md`) with the uncommitted changes that followed it. No existing file was
changed. New files: this report and `review/round2/`.

Method: six independent reviewers, each told to break one part. Five did not read
`review/REVIEW.md`; the sixth audited it. The review itself ran on a login node (CPU, no
Slurm, no GPU); the verification runs of 2026-12-26 added five GPU jobs. Each finding below
says who checked it: **lead** means I reproduced it myself after the reviewer reported it;
**one reviewer** means it rests on that reviewer's scripts alone.

## Verdict

- **The solvers are correct.** No error was found in `zakharov.py` or `espic.py`: equations,
  normalisation, time stepping, drive, `Q_in` bookkeeping, heated model and restart all pass
  independent tests.
- **The core result stands.** A slow 2D fluid sweep deposits `f ≈ 0.54–0.58` of the linear
  Landau–Zener energy, and the slow-sweep limit is `≈ 0.56`.
- **Four stated conclusions do not stand as written** (findings H1–H4): the low-mass FIRAS
  weakening, "1D fails", the reading of HHS's swept runs, and the Lyman-α position.
- **One error is in analysis code** (H1). The others are in what the runs are taken to show.
- Apart from the `H0` fix, none of the first review's corrections has been applied to
  `SUMMARY.md` (list at the end).
- **Verification runs (2026-12-26) confirm H1 at `z = 10⁵`, H2 and the sweep-direction part
  of M3.** They correct one number of mine: the completed 1D deposit is 0.65–0.99, not 0.65.

## Verification runs (2026-12-26)

Runs made after the report was delivered, to test the findings a short simulation can
settle. The predictions were written down before the data arrived.

- Eight 1D sweeps on a login node (CPU) and five GPU jobs: 6.9 GPU hours, 1.7 node-hours on
  `m3166_g`. All jobs ended with exit code 0.
- The repository's solver is used unmodified. The two continued 2D runs start from the
  archived final checkpoints of the production runs (`data/raw/zakharov/`, read only).
- Scripts, tables and logs: `round2/lead/run_1d_extended.py`, `run_gpu_case.py`,
  `gpu_job.sh`, `summarise_verification.py`, `verification_summary.txt`, `ext1d/`, `gpu/`.

| Finding | Run | Predicted | Measured | Outcome |
|---|---|---|---|---|
| H2 | 1D sweeps at `1e-8`, `3e-9`, `1e-9` continued to `Δ = +1.2×10⁻²`; two more seeds, doubled box, halved time step | `f` rises from 0.10–0.25 to about 0.6 | 0.65–0.99 | confirmed; "0.65" was one seed |
| H2 | Stored 2D sweep `Z2d-w1e-8` continued to `+1.2×10⁻²` | stays at 0.673 within 1% | 0.672 | confirmed |
| – | Stored reversed 1D sweep `Zrev-1D` continued to `−1.2×10⁻²` | none made | 0.136 → 0.94 | that stored value is cut short too |
| M3 | Stored reversed 2D sweep `Zrev-2D` continued to `−1.2×10⁻²` | none made | 0.337 → 0.336 | that stored value is final |
| M3 | Reversed 2D sweeps 3× and 10× slower | at or above 0.5 at the slowest | 0.440, 0.556 | confirmed |
| H1 | Heated sweep at the heating and shift of the corrected `z = 10⁵` solution | 0.38 of the unshifted reference | 0.348 | confirmed: weakening 2.25 against 2.16 solved and 1.69 coded |
| M4 | Heated sweeps at the coded `z = 10⁵` point and at shift/linewidth 25 | 0.62 and 0.094 | 0.546 and 0.084 | model 12–14% high |

Not addressed by these runs: H3, H4, M1, M2, M5–M7, the electromagnetic sidebands and the
magnetic field. The details are in H1, H2, M3 and M4 below.

## Findings

Severity: **high** changes a stated conclusion; **medium** changes a quoted number or removes
part of its support; **low** is wording or bookkeeping.

| # | Severity | Finding | Checked by | New? |
|---|---|---|---|---|
| H1 | high | `self_detuned_factor` gives the model the wrong heating; the FIRAS weakening below `z ≈ 10⁵` is understated | lead | new |
| H2 | high | The 1D deposit `f = 0.10–0.25` is a window artefact; completed, the slow 1D fluid sweeps deposit 0.65–0.99 | lead, nine runs | first review saw the truncation, kept the conclusion |
| H3 | high | HHS's swept run at `v_q/v_th = 1` is misread and is in fact reproduced; only `0.1` disagrees | lead | new |
| H4 | high | Lyman-α: neither "1.3×" (`SUMMARY.md`) nor "5–7×" (first review) holds; the range is 5–20× | lead (timescales) | refines first review #1 |
| M1 | medium | Kinetic claims: one seed, an error bar that does not follow, a thermostat that is not a Compton model | lead (data), one reviewer (statistics) | new |
| M2 | medium | 3D: one sweep, in the transitional class; the scan has no steady point below resonance | lead | partly new |
| M3 | medium | Analytic model: the reversed-sweep agreement uses an ignition point the run does not have; the direction dependence is gone by `A ≈ 20` | lead, three runs | extends first review #3 |
| M4 | medium | Quasi-static self-detuning model: agreement rests on noise points; tested at one heating level before the verification runs, at three up to `D = 7.3` after | one reviewer; lead (three runs) | new |
| M5 | medium | Masses below `≈ 10⁻⁸ eV`: recombination and helium ionisation are outside the model | lead (map, rates) | new |
| M6 | medium | Slow-sweep limit `0.56`: holds, but its error bar and its box and state dependence are not as stated | one reviewer | refines first review #3 |
| M7 | medium | Drive dependence: no trend, but "0.57 ± 0.02 at every drive" overstates; initial conditions uncontrolled | two reviewers | refines first review #4 |
| L1 | low | Energy budget closes to `5e-5 … 5e-2`, not `10⁻⁴–10⁻⁹` | lead | new |
| L2 | low | The `H0` rerun left eight comparison rows with an empty reason and one stale explanation | lead | new |
| L3 | low | Regime condition partly restates its own class definition | one reviewer | new |
| L4 | low | Validation scripts would pass with a wrong `f` | two reviewers | new |
| L5 | low | Slips inside the first review | one reviewer | new |

### H1. The self-consistent self-detuning solve uses the wrong heating (high, confirmed)

`python/analysis.py:1129-1130` sets `D, sigma = D0/scale, sigma0/scale` with
`scale = (F/F0)^(2a)`.

- `quasi_static_deposit` defines `D` as the mean heating **without** shift, through
  `K = D/g_mean`, and `K ∝ E²/|ζ|`. Notebook 07 calibrates it that way (the unshifted
  `Zheat-C10`).
- At `ε = F ε_lin` the drive energy is larger by `s² = (F/F0)²`, so the consistent input is
  `D0 s^(2−2a)`. The code uses `D0 s^(−2a)`, the heating at fixed deposit. It is low by `s²`,
  up to 61.
- Test (`round2/lead/check_selfdetune.py`, the repository's own functions): at the bound the
  function returns, the model given the heating that this `ε` produces deposits less than the
  budget.

| `z` | Quoted `ε/ε_lin` | Deposit / budget there | Consistent solve |
|---|---|---|---|
| 3×10⁵ | 1.32 | 1.00 | 1.32 |
| 10⁵ | 1.69 | 0.69 | 2.2 |
| 3×10⁴ | 2.64 | 0.41 | 4.7 |
| 10⁴ | 3.93 | 0.19 | 14 |
| 3×10³ | 6.90 | 0.085 | above 100 |

- The cosmology reviewer found the same numbers independently (2.2, 4.7, 15, 129; no solution
  at `10⁻⁹ eV`) and, with the runs' own `f/f_ref` continued as a power law, 2.5, 4.7, 8.2, 16.
- With the consistent input the model parameter is 160–4600 for `z ≤ 10⁴`, far outside the
  tested 2–50. Those rows mean "the model no longer applies", not a number to quote.
- Verified by simulation (2026-12-26, `round2/lead/gpu/`). Three heated 2D sweeps at the
  settings of `Zrel-*`, with an unshifted twin that measures the heating (`D = 1.125`):

| Point | `D` | shift/linewidth | `f/f_ref`, run | model | weakening implied |
|---|---|---|---|---|---|
| Corrected solution, `z = 10⁵` | 1.13 | 3.1 | 0.348 | 0.374 | 2.25 (solve: 2.16) |
| Coded solution, `z = 10⁵` | 0.50 | 1.7 | 0.546 | 0.624 | (the code assumes 1.69) |
| Shift/linewidth of the corrected `z = 3×10⁴` solution | 7.3 | 25 | 0.084 | 0.094 | – |

- The run at the corrected point deposits what the corrected solve needs (0.378) to within
  8%, so the weakening at `z = 10⁵` is 2.2, not 1.7. The model is 8–14% above all three runs.
  The corrected `z = 3×10⁴` solution needs `D = 43`; the largest heating run is 7.3, so 4.7
  stays a model number.
- Affected: `SUMMARY.md` l. 38, 57–59, 136–138, 146–148, 229–234; notebook 09 (I3);
  `09_firas_bound`.
- What holds: `1.3×` for `m ≳ 3×10⁻⁶ eV`. Below that the weakening is about `2×` at `z = 10⁵`,
  about `5×` at `3×10⁴`, and at least an order of magnitude, model-limited, for `z ≲ 10⁴`
  (`m ≲ 2×10⁻⁸ eV`).
- Correction: `D = D0*(F/F0)**2/scale`, rerun I3, and cut the quoted range where the input
  leaves the tested one.

### H2. "1D fails" is a window artefact (high, confirmed)

`SUMMARY.md` (l. 112–116, 167, 207): the 1D Zakharov sweeps deposit `f = 0.10–0.25` because
solitons store the energy.

- All three slow 1D sweeps stop at `Δ = +4×10⁻³ ω_p` while still absorbing, at a rising rate:
  the last tenth of the window supplies 16%, 35% and 45% of their deposit. The 2D and 3D
  sweeps are flat there.
- Test (`round2/lead/check_1d_window.py`): `Z2d-1D-w1e-8` repeated with the repository's
  solver and its exact settings, continued to `+1.2×10⁻²`. It reproduces the stored table to
  four digits at every detuning up to the production end, then:

| `Δ` [`10⁻³ ω_p`] | 0 | 2 | 4 (production end) | 5 | 6 | 7 | 8 | 12 |
|---|---|---|---|---|---|---|---|---|
| `f` | 0.147 | 0.190 | 0.251 | 0.367 | 0.604 | 0.644 | 0.646 | 0.651 |
| `Q_loss/Q_lin` | 0.060 | 0.121 | 0.166 | 0.270 | 0.498 | 0.577 | 0.586 | 0.610 |

- This seed-0 run ends at 0.65 with the energy dissipated, not stored. The solver reviewer's
  two runs at `dt = 2` gave 0.73 and 0.91 (`round2/zakharov/t5_1d_window.py`).
- Verified at every rate (2026-12-26, `round2/lead/ext1d/`). The five runs at the stored
  settings match their stored tables to four digits up to the production end.

| Sweep rate | Variant | `f` at production end | `f` at `|Δ| = 1.2×10⁻²` |
|---|---|---|---|
| `1e-7` | stored settings | 1.25 | 1.50 |
| `1e-8` | stored settings (seed 0) | 0.251 | 0.651 |
| `1e-8` | seed 1 | 0.288 | 0.802 |
| `1e-8` | seed 2 | 0.280 | 0.953 |
| `1e-8` | box and grid doubled | 0.254 | 0.745 |
| `3e-9` | stored settings (`dt = 2`) | 0.125 | 0.988 |
| `3e-9` | `dt = 1` | 0.125 | 0.780 |
| `1e-9` | stored settings (`dt = 2`) | 0.100 | 0.775 |
| `−1e-8` (reversed, `Zrev-1D`) | stored settings | 0.136 | 0.942 |

- No stored 1D value is a final deposit. The slow forward sweeps end at 0.65–0.99, with as
  much scatter between seeds as between rates; "0.65, against 0.67 in 2D" in the first
  version of this report was one seed.
- The 1D deposit is not the 2D one arriving late. The part absorbed by `+4×10⁻³` falls with
  the sweep rate (0.25, 0.13, 0.10), as `SUMMARY.md` says. Another 0.4–0.9 `Q_lin` is then
  absorbed between `+4×10⁻³` and `+9×10⁻³` at each of the three slow rates, and at most 0.01
  after that. The reversed 1D sweep does the same below the resonance, out to `−1.1×10⁻²`.
- The 2D deposit is complete at the production end. `Z2d-w1e-8`, continued from its archived
  checkpoint to `+1.2×10⁻²`, stays at 0.673 → 0.672 (`round2/lead/gpu/cont-Z2d-w1e-8.npz`).
  At `+4×10⁻³` the 1D plasma still holds `W_s = 0.13 W_*`, the 2D one 250–700 times less.
- The kinetic 1D sweeps already in the repository give 0.53–0.58 against 0.64 in 2D.
- Affected: step (iv) of "Where the argument of HHS breaks down" (the dimension reason), the
  1D row of "The answer", item 3 and the last bullet of item 7 of "What is new", notebook 03
  (C2 and the 1D half of C8), and `F_1D_REF`, `S_1D` in `prerecomb_estimates.py`.
- What holds: at fixed resonance the 1D nonlinearity is mostly a frequency shift, and most of
  the 1D deposit arrives later, at 6–14 linewidths, through an absorption band the 2D runs
  do not have. No sweep, fluid or kinetic, shows that a 1D plasma deposits less: the nine
  completed fluid runs deposit 0.65–1.5.

### H3. HHS's swept runs: the strong-drive run is reproduced (high, confirmed)

`SUMMARY.md` (l. 108–111, 122–124, 174, 262–265) says their Fig. 3 does not reproduce at
either drive, and sets Entity's "roughly 960×" heating against their sentence that the
electron energy "is not even changed by a factor of 2".

- `v_q/v_th = 1`. HHS's own panel (`data/hhs_comparison/LZ3e-2_highNpc.pdf`) shows the
  electron energy jumping to about 0.04 `m_e c²` near `ω_p t ≈ 200` and ending near 0.1:
  80–200 thermal energies. Their sentence describes the change across the crossing.
- Entity (`lz1p0n`) does the same: 0.378 → 0.406 `m_e c²` from `ω_p t` = 4000 to 6000 (+7%),
  final deposit 2% of `Q_lin` against about 0.5% for HHS. The shutoff at this drive is
  reproduced, with about four times more total heating.
- `v_q/v_th = 0.1`. The codes agree up to `ω_p t = 3000` (1.6e-4 against 1.7e-4 `m_e c²`).
  Entity then climbs to 0.066 while HHS stays flat: a factor of about 390, unexplained.
- "Relativity, not dimension, dominates those runs" is a statement about Entity. In HHS's
  own `0.1` run the electrons end near `1.3 T0`, so their relativistic shift, about
  `3×10⁻⁴ ω_p`, is far below the sweep width `ω̇^(1/2) = 6×10⁻³`. Relativity cannot be what
  stops their run.
- Between the two Entity runs (`f = 0.34` and `0.71`, single seeds) relativity halves `f`.
  The non-relativistic PIC gives 0.53–0.64 at the same drive. In 1V the shift coefficient is
  3/4, not 5/4.
- `SUMMARY.md` omits the reason HHS give for a lasting shutoff (undamped ion sound at
  `T_e/T_i > 30`). It does not apply before recombination, where electrons and ions
  equilibrate far faster than the crossing; saying so would be a stronger argument than the
  two above (one reviewer, from the arXiv text).
- What holds: HHS's fixed-resonance runs reproduce qualitatively (within a factor 2 as
  published). Their swept run at `1` reproduces qualitatively. Their swept run at `0.1` does
  not, and neither code's behaviour there is explained.

### H4. Lyman-α: the bound sits 5–20 times above the linear curve (high, partly confirmed)

- Three independent derivations (first review, cosmology reviewer, physics reviewer) agree
  that on the linear-response curve the drive is `E_DP ≈ 4×10⁻¹⁰`, the linewidth about
  `10⁻⁷ ω_p` and the heating-induced shift 9 linewidths if ions share the heat.
  `SUMMARY.md`'s "within ~1.3" and "the shift there stays below the linewidth" are wrong.
- The first review's "5–7×" lets the ions share the heat. Electron–ion equilibration takes
  `1.5×10¹²` to `1.3×10¹¹ s` at `z = 2–6`, which is 70 to 20 crossing times (lead estimate
  agrees). Only the electrons heat, the shift is about 20 linewidths, and the same model then
  gives 16–20×.
- Its lower end, 4.6, rests on a "far wing" of the line that its own accumulated-heat runs
  show to be absent (one reviewer).
- "Matches eleven of twelve runs within 13%" counts the `R = 0` control; it is 9 of 11, with
  the deviation growing with `R`. The two weak-drive runs agree by cancellation, so the model
  is tested at one drive (one reviewer).
- What holds: self-detuning is strong at `z = 2–6`. A quasi-static fluid model, tested to
  about 15% at `E_DP = 3×10⁻⁴` and `R ≤ 30`, puts the bound 5–10× above the linear curve if
  ions share the heat and 16–20× if only electrons do. That is an extrapolation of 3.4
  decades in drive and up to 30× in `R`. Li et al.'s quoted bound stays conservative by at
  least 1.5 orders of magnitude.

### M1. The kinetic claims (medium)

- All 11 PIC runs use seed 0 (lead). Every kinetic error bar is the scatter of three fluid
  seeds.
- `H3` gives 0.5045 and `H3-cool` 0.4540: a difference of +11%, which notebook 07 prints as
  "+11% ± 16%". `SUMMARY.md` says "0 ± ~15%; a reduction above ~22% is excluded at 2σ". With
  a scatter estimated from three values the 2σ-equivalent bound is about −63% (one reviewer).
- The pair does not isolate heating: in `H3` the bulk heats only 2×, with 55% of the electron
  energy in 0.5% of the electrons (one reviewer).
- `cool_electrons` (`espic.py:346`) rescales all electron velocities to a fixed total energy
  (lead). Once tails form, the bulk is cooled below its starting temperature (0.41 `T0` in
  `P1-age`, one reviewer). Real Compton cooling would hold the bulk and drain the tails. The
  run shows no shutoff in a collisionless plasma with a tail, not in the plasma of
  `z ≳ 10⁵`.
- The PIC pump is damped at `5×10⁻⁵ ω_p` before any turbulence (lead: `W0/(E²t²/4)` = 0.944
  and 0.897 at `ω_p t` = 1000 and 2000). That is 0.07 linewidths. A fluid run with comparable
  damping leaves `f` unchanged, so it is probably benign; it is untested in the PIC code.
- Kinetic `f` is below its fluid twin in all three weak-drive runs: 0.60, 0.50, 0.45 against
  0.68, 0.61, 0.61. `H3-cool` is outside the quoted 0.5–0.75.
- No convergence test of the kinetic `f` exists: one particle count, grid, box and seed.
- What holds: no shutoff at about 2× bulk heating with strong tails, to `ω_p t = 10⁶`.

### M2. Three dimensions (medium, confirmed)

- There is one 3D sweep, `Z3p`. It ignites at the crossing with 21% pump storage (lead), so
  it is in the transitional class, not the slow-sweep one.
- The 3D detuning scan has no ignited point below resonance, and its agreement with 2D
  (0.569 against 0.567) sits inside errors of ±0.08 and ±0.12.
- `p_3D = 0.686` is two points; the same pair of drives in 2D gives 0.63 or 0.86 depending on
  the box. Li et al.'s 4/7 is not excluded (also first review #7).
- What holds: the 3D plasma absorbs steadily at fixed resonance, and one fast 3D sweep
  deposits 0.61. "`f_∞` and `p` are the same in 2D and 3D" is not established.

### M3. The analytic model and the sweep direction (medium, confirmed)

- The reversed sweep `Zrev-2D` ignites at +0.25 to +0.33 linewidths (lead). The model was
  given +0.60, interpolated between two beat values of the scan. With the run's own ignition
  point it predicts 0.23–0.26, against the measured 0.337 (two reviewers).
- At the same sweep rate the forward runs ignite at −0.02, where the model gives 0.49 against
  a measured 0.68.
- From above the resonance the adiabatic pump has no threshold, so the model's own slow
  limit for a reversed sweep is 0.645, not 0.34. "The cosmological direction is the
  favourable one" rests on one run at `A ≈ 5` per dimension.
- Verified (2026-12-26, `round2/lead/gpu/`). `Zrev-2D`, continued from its checkpoint to
  `−1.2×10⁻²`, stays at 0.337 → 0.336, so that value is final. Two slower reversed sweeps on
  the same grid (`N = 256`, `L = 512`; ignition is where `W_s` first exceeds `10⁻³ W_*`):

| Sweep rate | `A` | Ignition [linewidths above resonance] | `f` reversed | `f` forward |
|---|---|---|---|---|
| `1e-8` | 6 | +0.40 | 0.337 | 0.63–0.72 (`Zp`, three seeds), 0.673 (`Z2d-w1e-8`) |
| `3e-9` | 12 | +0.85 | 0.440 | 0.540 (`Z2d-w3e-9`) |
| `1e-9` | 20 | +1.28 | 0.556 | 0.578 (`Z2d-w1e-9`) |

- A slower reversed sweep ignites earlier and deposits more. At `A ≈ 20` it deposits what the
  forward sweep does, within the box and seed systematic of about 0.05 (the forward runs at
  `3e-9` and `1e-9` are on the `L = 1024` grid). The direction matters only for `A ≲ 12`; the
  cosmological `A` is `2–3×10⁴`. The reversed slow value is the common 0.56, not the model's
  0.645.
- Off resonance the closure fails on the scan itself: measured damping 0.23, 0.48, 0.48
  against 1.03, 1.52, 0.95 linewidths at `x = −0.5, +0.5, +1` (one reviewer).
- Four measured inputs and three choices produce two numbers.
- What holds: the algebra (`(2+D)/(4+D)`, `1 − p/2`, the single-valued-shift identity).
  "Broadening lowers the power and lengthens the time" is exact only when the damping does
  not depend on amplitude.

### M4. The quasi-static self-detuning model (medium, one reviewer)

- At fixed shift/linewidth = 2 the model gives `f/f(0)` = 0.56, 0.54, 0.40, 0.18, 0.058 for
  `D` = 0.1, 0.6, 7.18, 100, 2000. Runs exist only at `D = 7.18`; the application spans
  `10⁻³` to above `10³`.
- The clipped line profile keeps wing points that are consistent with zero. With them set to
  zero, model over run goes from 0.99, 1.05, 1.26 to 0.93, 0.81, 0.59. "Agreement within a
  few percent" depends on those points.
- Three new runs (2026-12-26, table in H1) add `D = 0.50` and `1.13` and one more point at
  `D = 7.3`. Model over run is 1.14, 1.08 and 1.12 there. With the three stored runs the
  shifted model is now tested at six points, `D = 0.5–7.3` and shift/linewidth 1.7–48; model
  over run is 0.99–1.26, above 1 at five of the six. It is still untested above `D = 7.3`,
  where the solutions for `z ≤ 3×10⁴` lie.

### M5. Masses below about `10⁻⁸ eV` (medium)

- `n_e = n_b` (`prerecomb_estimates.py:54`) ignores helium: `n_e` is high by 1.14 to 1.32.
- `10⁻⁹ eV` maps to `z ≈ 1430` (lead), inside hydrogen recombination, where the sweep rate is
  set by the ionisation history and `x_e = 1` fails.
- For `z ≈ 2500–6500` helium is singly ionised. Electrons heated to 5–10 eV ionise `2×10⁻⁴`
  of it, enough to raise `ω_p` by one linewidth, in about `10³–10⁴ s`, against a deposit time
  of `10⁷ s` (reviewer's estimate; my rate estimate agrees). The shift is opposite to the
  relativistic one and can reach thousands of linewidths. Even its sign on `f` is open.
- Together with H1: nothing quantitative can be said below `m ≈ 10⁻⁸ eV`.

### M6. The slow-sweep limit (medium, one reviewer)

- The beat artefact of the scan's quiet branch (first review #3) is confirmed by three
  reviewers independently, and the ignition threshold `(E_DP/8)^(2/3)` by re-derivation.
- `f_∞ = 0.56 ± 0.06` is a 13-point trapezoid. 89% of its variance comes from six scan points
  at `x ≥ 1.5` that are consistent with zero; without them the error is ±0.02.
- The approach side is not settled: the "frozen" weak state appears at −0.65 and −0.55 and,
  after `2×10⁵/ω_p`, at −0.5; the holds at −0.40 and −0.25 were followed for no longer than
  that. The 1024 box ignites where the 512 box stays quiet.
- A fair statement: `f_∞ = 0.56`, scan noise ±0.02–0.06, a state and box systematic of about
  +0.05/−0.07, in 2D at one drive.

### M7. Dependence on drive and on initial conditions (medium)

- A blind fit agrees with the first review: `f` follows the pump peak (`r = 0.83`), and with
  it included the slope with drive is `0.001 ± 0.012`. The `E^0.044` trend is a mix of
  regimes.
- "0.57 ± 0.02 at every drive" rests on one run each at `3e-5`, `3e-6`, `1e-6` and none at
  `1e-5`. The 0.044 trend is disfavoured at 1.6–3σ, not excluded.
- Every sweep starts abruptly from zero field, the window start differs between runs
  compared as equals (−1.5 against −4 to −7 linewidths), and the seed noise is `10⁻¹²` at
  every drive. A small-box test at strong drive moves `f` from 0.92 to 1.26 with an adiabatic
  start and back to 0.75 with stronger noise. The plateau at `A ≥ 11` looks insensitive.
- `A ≥ 20` exists only at `E_DP = 10⁻⁴`, `E_DP ≤ 10⁻⁵` only at `A ≈ 6`, and 3D only at
  `E_DP ≥ 10⁻⁴`. The cosmological corner has no run.

### Low

- **L1.** Budget residual over deposit (lead): `5–7×10⁻⁵` at `dt = 1`, `3–9×10⁻⁴` at `dt = 2`,
  `2–3×10⁻³` in 3D, 4–5% in `Zs-kc0.5`. Median `5.5×10⁻⁴`; 50 of 76 runs above `10⁻⁴`.
  `SUMMARY.md` l. 250–251 says `10⁻⁴–10⁻⁹`. `f` is unaffected except `Zs-kc0.5` (0.650 by
  input, 0.621 by loss).
- **L2.** Notebook 07 cell 53 and notebook 09 cell 38: eight rows read "differs:" with no
  reason, and the `ΔT` row still explains "6.5", now 8.5 (lead). `check_cosmology.py` now
  prints 1.0000 and no longer shows the first review's finding 2.
- **L3.** "Stores at most 25%" restates `PEAK_SPLIT = 0.25`. "≤ 1.4" is 1.44; "≥ 2.0" rests
  on a run outside the model's validity. The sweeps' own ignition times do separate the
  classes.
- **L4.** `validate_zakharov.py` has no swept or heated test, and its 2D instability test is
  the 1D one. `validate_espic.py` has no swept, ion or nonlinear test. The reviewers' tests
  in `round2/` fill these gaps and pass.
- **L5.** First review: "eleven of twelve" (H4); "exactly 18 output lines" counts printed
  lines only (75 changed); two rate entries with the wrong sign are left blank in its
  threshold table; "all eleven sweeps" is 11 of 16; "below 0.5% in every sweep" fails for
  `Zw1e-6-A6` (0.74%).

## Open physics, not tested by any run

- **Electromagnetic sidebands** (also first review #5). For `k ⟂ E_0` the sidebands are
  transverse, at wavelengths `6×10⁴` to `2×10⁶ λ_De`: 15–410 times the largest box. Their only
  sink is collisional. Effect on `f` unknown.
- **Magnetic fields.** The Langmuir sidebands feel a field above about 10–100 pG comoving
  (one reviewer). The uniform pump itself splits into three lines at `ω_p` and
  `ω_p ± ω_c/2`; the splitting equals the turbulent linewidth at about 0.07 pG (`z = 10⁶`) to
  0.5 pG (`z = 3×10³`) comoving. This is my estimate from the cold-plasma cutoffs and has not
  been simulated.
- **A 2D sweep past `+4×10⁻³ ω_p`**, where the 1D deposit arrives (H2): run on 2026-12-26,
  no further deposit (H2). A 3D sweep past that detuning does not exist.

## Checked and sound

| Item | Test | Result |
|---|---|---|
| Zakharov equations and units | Hand derivation; linear sweep against the Fresnel form | agrees to `4×10⁻¹²` |
| Time stepping, projection, dealiasing | Independent right-hand side and integrator, 2D with sweep and damping | fourth order; error `10⁻⁶` at `dt = 2` |
| `HeatedZakharov` | Independent ODE with the temperature as a state | first order as documented; signs and scalings right |
| Resolution | Dissipation spectrum of a turbulent state | 99.99% below `k = 1.0`, mask at 1.05 |
| Restart | Checkpoint and resume | bit-identical |
| PIC drive and `Q_in` units | Independent port of the uniform mode; `espic.py` unmodified on a CPU stand-in | `Q_in/Q_lin` within 1.1% |
| PIC thermostat against the pump | One 20% cooling step | changes `W0`, `Q_in` by `10⁻⁴` |
| Every `f` in the notebooks | Recomputed from the tables without `analysis.py` | identical to three digits |
| `build_data.py` | Inventory and integrity | 87 rows, 87 tables, no duplicates |
| Cosmological inputs | Re-derived with independent constants | all within 0.3% |
| `H0` fix and its seven `SUMMARY.md` edits | Constant; stored notebook outputs | correct |
| Box size at `E_DP = 3×10⁻⁴` | Stored runs | 0.61, 0.57, 0.58 at `L` = 512, 1536, 3072 |
| Harmless effects | Collisions, Compton drag, fluid ions, damping model, Joule nonlinearity, thermal noise, helium as an ion, primordial fluctuations, dark-matter coherence | each below a few percent in `f` |

## Statements still to correct in `SUMMARY.md`

| Lines | Statement | Finding |
|---|---|---|
| 37, 148–150, 169, 196–198 | Lyman-α "within ~1.3", "300–1000× tighter", "shift below the linewidth" | H4 |
| 38, 57–59, 136–138, 146–148, 229–234 | Weakening 1.7 to ~10 below `z = 10⁵` | H1, M5 |
| 45 | "110× for `z ≳ 10⁵`": 112 is the minimum over all redshifts, at `z = 3×10³` | first review #9 |
| 97, 165, 186 | `f ≈ 0.5–0.75` "kinetic": the runs give 0.45, 0.50, 0.60 | M1 |
| 104–111, 117–124, 174, 262–265 | HHS's swept runs | H3 |
| 112–116, 167, 207, 247–248 | 1D | H2 |
| 168, 241–246, 284–289 | Analytic model, ignition points, sweep direction | M3 |
| 172, 210–213 | Heating test, "0 ± ~15%", "Compton" thermostat | M1 |
| 166, 188, 239–240 | 3D | M2 |
| 176, 216–220, 269–272 | `E^0.044`, `f ≈ 0.54`, "2–5×" (now 1.3–4.5×) | M7 |
| 195, 274 | Cosmological `A` is `2–3×10⁴`, not `10²–10⁴` | first review #9 |
| 250–251 | Energy budget | L1 |

## Suggested order of work

1. Correct `self_detuned_factor` and rerun notebook 09 (no simulation).
2. Done on 2026-12-26 (see "Verification runs"): the 1D sweeps and one 2D sweep continued to
   `Δ = +1.2×10⁻² ω_p`. The stored 1D tables and `F_1D_REF`, `S_1D` still hold the cut-short
   values.
3. Rewrite the HHS and Lyman-α passages from H3 and H4.
4. Two more seeds each of `P1`, `H3`, `H3-cool`.
5. A slow 3D sweep and 3D ramp-and-hold runs.
6. The held Entity runs, or an electromagnetic term, in a box of several `c/ω_p`.

## Files

`review/round2/` holds the scripts and logs of each reviewer (`zakharov/`, `espic/`,
`analysis/`, `cosmology/`, `theory/`, `audit/`) and my own checks (`lead/`). They were run in
a session scratch folder; scripts that write output carry that folder's path and need it
changed before a rerun.

| File | Finding |
|---|---|
| `lead/check_selfdetune.py`; `lead/gpu/heat-*.npz` | H1, M4 |
| `lead/check_1d_window.py`, `.log`, `.npz`; `zakharov/t5_1d_window.py` | H2 |
| `lead/run_1d_extended.py`, `lead/ext1d/`; `lead/gpu/cont-Z2d-w1e-8.npz` | H2 |
| `lead/gpu/cont-Zrev-2D.npz`, `rev-w3e-9.npz`, `rev-w1e-9.npz` | M3 |
| `lead/run_gpu_case.py`, `gpu_job.sh`, `summarise_verification.py`, `verification_summary.txt` | all verification runs |
| `cosmology/lyman_alpha.py`, `audit/scripts/a3_bound.py`, `a4_wing.py` | H4 |
| `espic/stats.py`, `fd2.py`, `an2.py`, `t2_pic_sweep.py` | M1 |
| `analysis/s02_sweeps.py`, `s04_detune.py`, `s07_closure.py` | M2, M3, M7 |
| `cosmology/d_dependence.py`, `helium_feedback.py` | M4, M5 |
| `audit/scripts/c1_holds.py`, `c2_dispersion.py`, `d1_classes.py` | M6, M7 |
| `zakharov/t1`–`t4`, `t7`; `espic/t1`–`t3` | "Checked and sound" |
