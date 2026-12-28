# Adversarial review of the swept-resonance result

Date: 2026-12-24. Scope: `python/`, `data/`, the eleven notebooks, `SUMMARY.md`, `notes.tex`
and `sec_analytic_notes.tex` at commit `f89d78a`. The review itself changed no existing file;
afterwards, at the author's request, the `H0` correction of finding 2 was applied to
`python/prerecomb_estimates.py`, notebooks 00 and 07–09 were rerun and the numbers of
`SUMMARY.md` that depend on it were updated (all uncommitted). New runs used
the login node (CPU and the shared login A100) and, for the last four sweeps of finding 1,
one Slurm job on `m3166_g` (0.73 node-hours). Everything in this folder can be rerun (last
section).

## Verdict

The central result survives every test I could run: a slow 2D or 3D sweep deposits an order-one
fraction of the linear Landau–Zener energy, and the cap of Hook, Huang & Shalaby (HHS) does not
follow from it. Both solvers reproduce closed-form results, and every deposit fraction in the
notebooks is reproduced from the tables without `analysis.py`.

Three things need fixing, and several statements are stronger than their evidence. Findings
1 to 4 were then tested with new runs; each entry says what the test showed:

- **One conclusion is not supported as written.** The Lyman-α statement (Li et al.'s bound
  "moves to within ~1.3 of their own linear-response curve") ignores the repository's own
  self-detuning mechanism, which is large there. Twelve new sweeps with accumulated heat
  confirm a closed-form model that puts the bound 5–7 times above the linear curve
  (finding 1).
- **One constant is wrong.** `H0` in `prerecomb_estimates.py` is too small by a factor 1.52
  (finding 2). Correcting it improves the agreement with McDermott & Witte.
- **The quoted slow-sweep limit `f_∞ = 0.57 ± 0.12` contains an artefact.** The quiet points of
  the detuning scan are a linear beat, not a steady state (finding 3). The limit itself holds:
  rebuilt from runs in which the drive arrives adiabatically it is 0.56 ± 0.06.
- **The deposit at the bounds holds; its derivation does not.** The fall of `f` along the
  "`A ≈ 6`" series is a change of regime, not a trend with drive, and should not be
  extrapolated. The slow-sweep value is 0.57 ± 0.02 at every drive from 1e-4 to 1e-6, so the
  weakening of the high-mass FIRAS bound stays 1.3 (finding 4). My first estimate of
  0.35–0.5 double-counted and is withdrawn.

## Findings

Severity: **high** changes a stated conclusion; **medium** changes a quoted number or removes
part of its support; **low** is wording or bookkeeping.

| # | Severity | Kind | Finding |
|---|---|---|---|
| 1 | high | unsupported claim, verified | Lyman-α: on the linear curve the full deposit would shift the resonance by 9 linewidths; with the shift the bound sits 5–7 times above that curve, not 1.3 |
| 2 | medium | confirmed error | `H0 = 2.13e-18*h` s⁻¹ should be `3.241e-18*h`; `ε` at the budget is low by 1.23, `ΔT/T` by 1.31 |
| 3 | medium | confirmed error, verified | Quiet detuning-scan points are the linear beat `E² sin(Δt)/(2Δ)`; they set the error of `f_∞` and the "ignition points". Rebuilt with adiabatic holds, `f_∞ = 0.56 ± 0.06` |
| 4 | low | wrong derivation, right number | `f ≈ 0.54` at the bounds is extrapolated from a "decline with drive" that is a change of regime; the slow-sweep value is 0.57 ± 0.02 at all drives. My first estimate (0.35–0.5) is withdrawn |
| 5 | medium | untested physics | Every run is electrostatic; transverse sidebands of the `k = 0` pump are excluded by the model and by the box |
| 6 | medium | overstated | HHS's Fig. 2 is "reproduced" only after halving their curves; their Fig. 3 differs by two orders of magnitude and is unexplained |
| 7 | low | overstated | `p = 0.709 ± 0.007` carries a ±0.05 systematic; the 3D exponent does not exclude Li's 4/7 |
| 8 | low | overstated | "1D fails" rests on the 1D fluid model; the only kinetic 1D sweeps deposit as much as 2D |
| 9 | low | inconsistency | `SUMMARY.md` against its own notebooks: cosmological `A`, kinetic range of `f`, helium |

### 1. The Lyman-α bound does not move to within 1.3 of the linear curve (high, verified)

`SUMMARY.md` (table row "Lyman-α", "Which constraints this restores", item 2 of "What is new")
states that Li et al.'s bound becomes ~300–1000 times tighter, and that "the heating-induced
shift there stays below the linewidth". Notebook 09 (I1) says the bound sits a factor `f^{-1/2}`
above the linear curve "whatever the value of `A`". No notebook computes the shift at
`z = 2–6`.

**Result.** With the heating-induced shift included, the bound sits 5–7 times above the linear
curve, at `ε ≈ (1.4–2.2)×10⁻¹⁴`, not 1.3 times above it. That is 120–190 times below Li's
2.6e-12, so Li's bound stays safe and conservative by two orders of magnitude instead of three.

**Inputs** (`check_accumulated_shift.py`, budget of 1 eV per baryon):

| `z` | `ε_lin` | `R` on the linear curve | resonance crossing / Hubble time | Compton cooling / Hubble time |
|---|---|---|---|---|
| 2 | 3.07e-15 | 9.1 | 1.4e-7 | 6.7 |
| 4 | 3.03e-15 | 9.2 | 1.4e-7 | 1.8 |
| 6 | 3.02e-15 | 9.2 | 1.4e-7 | 0.8 |

- `R` is the frequency shift that the full linear deposit would cause, in units of the
  linewidth `|ζ|`. It is 9 on the linear curve, not below one.
- The shift is small at Li's quoted bound (`E_DP ≈ 3e-7`, `R ≈ 0.1`), which is probably where
  the sentence in `SUMMARY.md` comes from. On the linear curve the drive is a thousand times
  weaker and the line seventy times narrower.
- The crossing is millions of times shorter than the cooling time, so the heat accumulates and
  the shift only grows. There is no Compton balance as in the `Zrel-*` runs.

**Model.** Each unit of deposited heat lowers the plasma frequency, which adds to the sweep.
With `g(x)` the measured steady line profile (hot branch of the 2D detuning scan, `x` in
linewidths), the effective detuning moves at `ω̇ (1 + R g/π)` and the deposit is

    f(R) = (1/π) ∫ g(x) / (1 + R g(x)/π) dx .

It has no free parameter, returns the unshifted `f` at `R = 0` and tends to (span of the
line)/`R` at large `R`.

**Test.** Twelve new 2D sweeps with accumulated heat and the relativistic shift
(`run_accumulated_shift.py`: `HeatedZakharov` with `relax_rate = 0`, heat capacity and
`rel_shift` set to give the stated `R`):

| Point | `E_DP` | `A` | `R` | `f` | relative to unshifted | model, core / with far wing | final shift [`|ζ|`] |
|---|---|---|---|---|---|---|---|
| `Zh` | 3e-4 | 12.6 | 1 | 0.467, 0.460 | 0.77, 0.76 | 0.77 / 0.78 | 0.47, 0.46 |
| `Zh` | 3e-4 | 12.6 | 3 | 0.355, 0.321 | 0.59, 0.53 | 0.54 / 0.55 | 1.06, 0.96 |
| `Zh` | 3e-4 | 12.6 | 9 | 0.186, 0.195 | 0.31, 0.32 | 0.29 / 0.31 | 1.67, 1.75 |
| `Zh` | 3e-4 | 12.6 | 30 | 0.079, 0.076 | 0.13, 0.13 | 0.12 / 0.14 | 2.34, 2.26 |
| `Zh`, sweep 4× slower | 3e-4 | 25.3 | 9 | 0.191 | 0.31 | 0.29 / 0.31 | 1.71 |
| `Zw3e-5` | 3e-5 | 5.6 | 3 | 0.381 | 0.54 | 0.54 / 0.55 | 1.14 |
| `Zw3e-5` | 3e-5 | 5.6 | 9 | 0.242 | 0.35 | 0.29 / 0.31 | 2.17 |

Unshifted references: 0.605 (`Zh`, three stored seeds), 0.614 (new `R = 0` run at `A = 25`),
0.702 (`Zw3e-5-A6`, two stored seeds). Two seeds where two values are given.

- The model matches eleven of the twelve runs within 13% (core profile; within 10% of the
  nearer variant), at four ratios, two sweep rates and two drives. Energy budgets close to 1e-3 or better and absorption has stopped by the end of
  every window.
- The deposit arrives over the same range of effective detuning in every run (from −0.5…−0.7
  to +1.4…+2.1 linewidths at 5% and 95% of the deposit). The plasma crosses the same line, only
  faster: at `R = 30` the whole deposit happens while the bare detuning moves from −0.65 to
  −0.32 linewidths.
- The weak-drive run at `R = 9` lies 20% above the model (11% with the far wing). At `A = 5.6`
  the pump holds up to 0.19 `Q_lin` before it breaks up, and the model heats the gas only when
  wave energy is dissipated: half of the deposit arrives before any shift. This delay vanishes
  at the cosmological `A` (2–3×10⁴).
- The kinetic Entity pair of notebook 10 behaves the same way. `lzT3` (`R = 3.6` with the 1V
  coefficient) deposits 0.48 of `lzT4` (`R = 0.36`); the model gives 0.54.

**Bound.** `R` grows as `ε^{2−p}`, so the bound solves `f(R(ε)) ε² = ε_lin²`:

| Line profile | bound / `ε_lin` | `ε` | `f` at the bound | `R` at the bound |
|---|---|---|---|---|
| core, `x ≤ 2` | 7.2–7.3 | 2.2e-14 | 0.019 | 120 |
| with the noisy far wing | 4.6 | 1.4e-14 | 0.047 | 67 |
| no shift (as in `SUMMARY.md`) | 1.33 | 4.1e-15 | 0.56 | |

**What remains open.**

- The bound sits at `R ≈ 70–120`, beyond the tested range (`R ≤ 30`), where the deposit is set by
  the weak absorption far above resonance. The `R = 30` runs lie between the two profile
  variants, hence the range 5–7.
- The linewidth `|ζ| ∝ E^{0.70}` is extrapolated 3.4 decades below the weakest simulated drive
  (`E_DP = 1e-6`). A steeper or shallower law moves `R` and the bound.
- The shift is imposed on the fluid model through the mean temperature. No relativistic
  kinetic run exists at weak drive.
- The gas temperature rises by 3–19% in the runs and by order one at the real budget; the
  model keeps the line profile fixed.

Suggested correction: replace "within ~1.3 of their own linear-response curve" and "the
heating-induced shift there stays below the linewidth" by the self-detuned bound (5–7 times
the linear curve), and mark the Lyman-α case as an extrapolation in drive.

### 2. The Hubble constant in `prerecomb_estimates.py` (medium, verified)

`python/prerecomb_estimates.py:31` has `H0 = 2.13e-18*h  # [1/s]`. The value 2.13 belongs to
`H0 = 2.13e-33 h` eV; in s⁻¹ it is `100 h km/s/Mpc = 3.241e-18 h`. The module's `H` is too
small by 1.52 at every redshift (`check_cosmology.py`, section 1). All other constants check
out: `ω_p`, `T_γ0`, `ρ_γ0`, the Compton rate, `ν_ei` and `(5/4)T/m_e c²`.

Effect at the six redshifts of `Z_LIST`, identical at each:

| Quantity | Module | Corrected | Ratio |
|---|---|---|---|
| `ε` at the budget (`f = 1`) | 1.2e-12 to 7.6e-11 | 1.5e-12 to 9.4e-11 | 1.233 |
| `E_DP` at the budget | 1.9e-7 to 6.6e-7 | 2.3e-7 to 8.2e-7 | 1.233 |
| `A_nl` | 2.2e4 to 3.2e4 | 2.1e4 to 3.0e4 | 0.94 |
| `ΔT_e/T_γ` | 3.0e-3 to 1.2e3 | 3.9e-3 to 1.6e3 | 1.314 |
| shift/linewidth | 0.092 to 262 | 0.104 to 297 | 1.13 |
| `f = 1` pipeline over McDermott & Witte | 0.66–0.83 | 0.82–1.03 | |
| `ε/ε_lin` with self-detuning (I3) | 1.32 to 9.80 | 1.32 to 10.4 | |

- The corrected pipeline agrees with McDermott & Witte to within 18%, against 34% before,
  which independently confirms the error.
- With helium (`n_e = (1 − Y_p/2) n_b` instead of `n_b`) the ratio becomes 0.88–1.09.
- No conclusion changes. The absolute values of `ε`, the drives at the bounds, the heating and
  the redshift where `ΔT = T` all move by 13–31%.

**Propagation.** `rerun_notebooks_h0.py` executes the code cells of the four notebooks that
import the module (00, 07, 08, 09) in memory, once as they are and once with `H0` corrected,
and writes nothing. The unpatched rerun reproduces all 118 stored output lines; with the
corrected `H0`, 18 lines change. The numbers that reach `SUMMARY.md` or a notebook conclusion:

| Where | Quantity | Stored | Corrected |
|---|---|---|---|
| 07 (G1), `SUMMARY.md` l. 45 | deposit time over Compton relaxation time, minimum | 148 ("at least 150×") | 112 |
| 07 (G1) | Compton drag over turbulent width, maximum | 0.026 | 0.023 |
| 07 (G5) | `ν_ei/(2|ζ|)` at `z = 10⁶ … 3×10³` | 0.0039 … 0.0094 | 0.0034 … 0.0081 |
| 07 (G6) | shift/linewidth at `z = 10⁶, 3×10⁵, 10⁵, 3×10⁴, 10⁴, 3×10³` | 0.095, 0.49, 2.1, 11, 50, 270 | 0.11, 0.55, 2.4, 13, 57, 310 |
| 08 (parameters), 09 (I2) | drive at the bounds, `f = 0.6` | 1.8e-7 to 6.4e-7 | 2.2e-7 to 7.9e-7 |
| 08 (H1) | pump ratio at those drives (fit) | 0.09–0.23 | 0.11–0.26 |
| 09 (I2), `SUMMARY.md` l. 223 | `ε` at the budget, `z = 3×10³` to `10⁶` | 1.5e-12 to 9.8e-11 | 1.9e-12 to 1.2e-10 |
| 09 (I2) | `A_col`; `A_nl` | 84–296; 2.2–3.1×10⁴ | 68–240; 2.0–2.9×10⁴ |
| 09 (I2) | `ΔT_e/T_γ` exceeds the tested 3.6 below | `z = 3.9×10⁴` (`m < 1.4e-7 eV`) | `z = 4.5×10⁴` (`m < 1.7e-7 eV`) |
| 09 (I3) | `ε/ε_lin` with self-detuning, largest (at 1e-9 eV) | 9.80, shift 45 linewidths | 10.35, shift 47 |
| 09 (I3) | mass above which the shift is negligible | 2.9e-6 eV (`z = 2.9×10⁵`) | 3.3e-6 eV (`z = 3.2×10⁵`) |
| 09 (I3, rescaled bounds) | `f = 1` pipeline over McDermott & Witte | 0.66–0.83 | 0.82–1.03 |
| 09 (I3, rescaled bounds) | `f = 1` pipeline over Arias et al. | 1.29–1.73 | 1.59–2.14 |
| 09 (I3, rescaled bounds) | HHS's ≥ 3000 over our weakening | 306–2271 | 290–2271 |

- The weakening of the high-mass FIRAS bound (1.32) and the range of `f` (0.01–0.57) do not
  move.
- The corrected pipeline matches McDermott & Witte and sits a factor 1.6–2.1 above Arias et
  al. The stored numbers looked like a compromise between the two (0.66–0.83 and 1.29–1.73);
  that was the error. Notebook 09 should say which of the two it reproduces.

Correction: `H0 = 3.2408e-18*h  # [1/s], 100 h km/s/Mpc`. **Applied** to
`python/prerecomb_estimates.py:31`; the module's tables now equal the "Corrected" column.
Notebooks 00 and 07–09 were then rerun in place (`texlive/2024` loaded): exactly the 18
predicted output lines changed, and 20 figure files were rewritten. `SUMMARY.md` was
updated in seven places:

| `SUMMARY.md` | Old | New |
|---|---|---|
| Compton cooling faster than the heating | at least 150× | at least 110× |
| Heating at `z = 3×10⁴–3×10³` | 7–1200× | 9–1600× |
| `ε` at the budget, `z = 10⁶` to `3×10³` | 1e-10 to 1.5e-12 | 1.2e-10 to 1.9e-12 |
| Weakening at `z = 10⁵, 3×10⁴, 10⁴, 3×10³` (two places) | 1.6, 2.5, 3.8, 6.5 | 1.7, 2.6, 3.9, 6.9 |
| Weakening at `3×10⁻⁹ eV` (table) | ~6× | ~7× |
| Drives the bounds need | 2–6e-7 | 2–8e-7 |

`rerun_notebooks_h0.py` was written against the old value; run now, its "module" variant
is the corrected one.

### 3. The quiet scan points are a linear beat, not a steady state (medium, verified)

`detune_scan.py` starts each "cold" run from quiet plasma with the drive switched on at fixed
detuning. A linear undamped mode then beats, `P(t) = E² sin(Δt)/(2Δ)`, and its mean over the
late half of `3×10⁴/ω_p` is not zero. `check_detuning_scan.py` shows that every cold point
whose density perturbation never grew equals this beat to three digits (2D: `x = −0.5`:
2.925e-6 stored, 2.935e-6 beat; `x = −1`: −2.274e-7 against −2.280e-7). This is why the cold
values at `+x` and `−x` are identical.

Consequences:

| Quantity | As stored | Quiet points set to zero | All hot |
|---|---|---|---|
| `f_∞`, 2D | 0.567 ± 0.124 | 0.520 ± 0.070 | 0.617 ± 0.086 |
| `f_∞`, 3D | 0.569 ± 0.079 | 0.530 ± 0.045 | not run |

- The near-equality of the 2D and 3D limits (0.567 and 0.569) is partly accidental.
- The error ±0.12 is dominated by the beat, not by statistics.
- The "ignition points" of check C8 (−0.55 and +0.60 `ζ_ref`) are interpolated on beat
  values, so the agreement of the ignition model with both sweep directions (0.59 and 0.34)
  is less of a test than it looks. The real sweep `ZA40` does ignite near −0.58 `ζ_ref`.
- The sudden switch-on doubles the mean pump (`E²/2Δ²` against the adiabatic `E²/4Δ²`), so the
  cold branch is not the state a slow sweep meets.

New runs (`run_offresonance_long.py`, ten times the scan length; `run_adiabatic_hold.py`):

| Start | `Δ/ζ_ref` | Scan, `3×10⁴/ω_p` | Long run, late half of `3×10⁵/ω_p` | What happens |
|---|---|---|---|---|
| hot | +0.5 | 10.1 ± 1.5 | 8.7 ± 0.5 | steady in all 20 blocks |
| hot | +1.0 | 6.9 ± 0.8 | 7.2 ± 0.6 | steady in all 20 blocks |
| hot | −0.5 | 3.5 ± 1.1 | 1.7 ± 0.6 | 3–5 until `2.1×10⁵`, then 0.4: the turbulence fades to a weak state |
| cold | −0.5 | 2.9 ± 3.8 (beat) | 4.0 ± 0.3 | ignites at `4.6×10⁴`, after the scan window, then steady |
| cold | −1.0 | −0.2 ± 2.1 (beat) | −0.1 ± 0.3 | sidebands grow by nine decades to `W_s ~ 10⁻⁴`, saturate, no absorption |
| slow ramp, then hold | −0.75, −1.0 | | no absorption | pump within 5% of the adiabatic `E²/4Δ²`; sidebands decay from 2.4e-13 to 1.4e-13 and 1.7e-13 over `3×10⁵/ω_p` |

Powers in `10⁻⁶ ω_p W_*`.

- Above the resonance the turbulent states of the scan are true steady states over ten times
  the scan length. This was the most exposed assumption behind the extrapolation to
  cosmological `A`, and it holds.
- Below the resonance the state at −0.5 `ζ_ref` is intermittent, with a mean of about 2–4 from
  either start, and the plasma at −1.0 does not absorb.
- When the drive arrives adiabatically the quiet plasma at −0.75 and −1.0 `ζ_ref` is stable:
  the growth seen at −1.0 after a sudden switch-on is a product of the doubled pump. A slow
  sweep therefore ignites at a threshold, and not earlier however slow it is (located below).
- With the long-run values at −0.5, +0.5 and +1.0 and the on-resonance power of `Zlong`, the
  trapezoid gives `f_∞ ≈ 0.56–0.61` in 2D.

From these runs alone the slow-sweep limit lies between 0.52 (quiet until the bare resonance)
and 0.62 (turbulent wherever the turbulent state can be kept).

**Verification: where a slow sweep ignites, and what it absorbs before the resonance.**

*Linear theory* (`check_ignition_threshold.py`). The quiet plasma at detuning `Δ` carries the
pump `|E_0|² = E_DP²/(4Δ²)`. Its sidebands obey the dispersion relation that
`validate_zakharov.py` tests at `Δ = 0`, with the mismatch `(3/2)k² − Δ`. Below the resonance
the pump is unstable for

    |Δ| < Δ_th = (E_DP/8)^(2/3)      (T_i = T_e, infinite plasma),

which is 0.78 `ζ_ref` at `E_DP = 1e-4`; the longest mode of the 512 box goes unstable at 0.685
and that of a 1024 box at 0.754.

*Holds* (`run_ramp_hold.py`: the detuning is ramped slowly to its value and held, so the pump
is adiabatic; rates of the sideband pairs along the pump in `10⁻⁵ ω_p`, predicted / measured):

| Hold [`ζ_ref`] | Box | `m = 1` | `m = 2` | `m = 3` | State at the end |
|---|---|---|---|---|---|
| −0.72 | 512 | −9.07 / −8.98 | −14.8 / −14.7 | −10.6 / −10.6 | quiet |
| −0.72 | 1024 | +3.55 / +3.80 | −9.07 / −9.01 | −13.7 / −13.6 | ignited |
| −0.65 | 512 | +7.09 / +6.18 | −17.4 / −15.9 | −12.9 / −13.1 | ignited |
| −0.55 | 512 | +23.1 / +22.0 | | | ignited |
| −0.40 | 512 | +43.5 / +46.3 | | | ignited |

- The decay rates below the threshold agree to 1%, the growth rates above it to 5–13%.
- The threshold depends on the box as predicted: at −0.72 the 512 box stays quiet and the
  1024 box ignites.
- The same theory, with `∫ 2γ dt` along the sweep, gives the detuning at which the sidebands of
  the stored wide-window sweeps leave the noise: −0.22 to −0.73 `Δ_th` observed from the
  fastest (`Zp`) to the slowest (`ZA40`), within 0.04–0.15 of the prediction for all eleven.

*After ignition.* The absorbed power in the holds (late part, in `10⁻⁶ ω_p W_*`):

| Hold [`ζ_ref`] | −1.0, −0.75, −0.72 | −0.65 | −0.55 | −0.40 | −0.25 |
|---|---|---|---|---|---|
| Power | 0.0 ± 0.1 | 0.4 ± 0.1 | 0.41 ± 0.01 | 4.2 ± 0.4 | 5.2 ± 0.4 |

- At −0.65 and −0.55 the plasma gives one burst of about `4×10⁴/ω_p` and then freezes into a
  state with constant pump and sideband energies that absorbs ten times less. This is the
  "weak state" into which the hot run at −0.5 faded.
- Sustained absorption starts between −0.55 and −0.40 `ζ_ref`. The ignition point of check C8
  (−0.55) is therefore about right in the 512 box, for a reason other than the one given.

*The limit* (`check_slow_sweep_limit.py`). Quiet below the threshold, the hold powers between
the threshold and the resonance, and above it the hot branch with the three long-run values:

| Profile | `f_∞`, 2D |
|---|---|
| Holds, ignition at the box threshold (−0.685) | 0.56 ± 0.06 |
| Holds, ignition at the infinite-plasma threshold (−0.78) | 0.56 ± 0.06 |
| Stored (cold branch below, hot above) | 0.567 ± 0.124 |
| Slowest sweeps (`Z2d-w3e-9`, `Z2d-w1e-9`, `ZA40`) | 0.540, 0.578, 0.573 |

The slow-sweep limit is 0.56 ± 0.06. The stored 0.567 is right, partly by compensation: the
beat adds to it, and the missing scan points between −0.5 and 0, where the absorption turns
on, subtract. The error is set by the hot branch above the resonance (0.45 ± 0.06 of the
total), not by the approach side.

Not done: the same holds in 3D, and holds above the resonance for the reversed sweep (there
the adiabatic pump is unstable at every detuning, so a slow reversed sweep ignites early).

Suggested correction: replace the cold branch of `detune_scan.py` by ramp-and-hold runs, quote
`f_∞ = 0.56 ± 0.06`, and state the ignition threshold `(E_DP/8)^(2/3)` in check C8.

### 4. The deposit at the bounds: the number holds, its derivation does not (low, revised)

`SUMMARY.md` (item 5 of "What is new") reads the fall of `f` along the "`A ≈ 6`" series, from
0.70 at `E_DP = 3e-5` to 0.56 at 1e-6, as "a mild decline, `f ∝ E^{0.044}`", and extrapolates
it to `f ≈ 0.54` at the drives of the bounds.

The first version of this review went further: it multiplied that trend by the ratio of slow
to fast sweeps (0.83) and by a kinetic deficit (0.75–0.89) and arrived at 0.35–0.5. The tests
below show that this double-counts. **That estimate is withdrawn.**

**What sets `f`** (`check_deposit_classes.py`). Across drives the nominal adiabaticity does
not decide how a sweep behaves; the energy the pump stores before the plasma ignites does.
Fluid runs with `E_DP ≤ 1e-4`:

| Pump peak [`Q_lin`] | Runs | `f` |
|---|---|---|
| 0.15–0.19 | `Zp` family, `Zw3e-5-A6` (13 runs) | 0.679 ± 0.031 |
| 0.13 | `Zw1e-5-A6`; three new sweeps with the late start | 0.639 ± 0.018 |
| 0.07 | three new sweeps with seed noise 10⁶ times stronger | 0.619 ± 0.056 |
| below 0.03 | `Z2d-w3e-9`, `Z2d-w1e-9`, `ZA40`, `Zw3e-5-A11`, `Zw3e-6-A6`, `Zw1e-6-A6` | 0.569 ± 0.016 |

- The two weakest drives store 0.025 and 0.019 `Q_lin` in the pump and ignite at −0.53 and
  −0.59 `Δ_th`, like the slow sweeps at 1e-4 (−0.42 to −0.72). The fast sweeps at 1e-4 and
  3e-5 store 0.18 and ignite at −0.05. All have the same nominal `A* = Δ_th/√ω̇` of 5–6.
- So the "decline with drive" is the passage from fast-sweep to slow-sweep behaviour at fixed
  nominal `A`, not a property of the slow-sweep value.

**The slow-sweep value, drive by drive** (pump peak below 0.03 `Q_lin`):

| `E_DP` | 3e-4 | 1e-4 | 3e-5 | 3e-6 | 1e-6 |
|---|---|---|---|---|---|
| `f` | 0.590 ± 0.048 (6) | 0.564 ± 0.020 (3) | 0.584 | 0.578 | 0.563 |

There is no trend over two and a half decades. With the limit of finding 3 (0.56 ± 0.06) the
fluid value at the bounds is 0.57 ± 0.02, and the weakening of the bound is `f^{-1/2}` = 1.32.
`SUMMARY.md`'s 1.3 stands.

**New runs** (`run_sweep_start.py`, the `Zp` sweep at `E_DP = 1e-4`, `ω̇ = 1e-8`):

| Variant | Ignition [`Δ_th`] | Pump peak [`Q_lin`] | `f` |
|---|---|---|---|
| Control, as `Zp` | −0.04 | 0.179 | 0.694 |
| Window starts at −1.5 `Δ_th`, as the two weakest runs (3 seeds) | −0.11 | 0.13 | 0.628, 0.662, 0.621 |
| Seed noise 1e-6 instead of 1e-12 (3 seeds) | | 0.07 | 0.682, 0.600, 0.575 |

- Earlier ignition lowers `f` at a fixed sweep rate, towards the slow-sweep value.
- The late start of the window is not the main reason the weakest runs ignite early. Their
  sidebands leave the noise at −0.64 and −0.79 `Δ_th`, against −0.22 for `Zp`; the late
  start at 1e-4 moves this only to −0.27…−0.33. Linear theory predicts part of the shift
  (the sidebands grow faster relative to `Δ_th` at weak drive: −0.36 at 1e-4, −0.50 at
  1e-6); the rest is unexplained.

**Kinetic against fluid.** `P1` (0.604) has a pump peak of 0.016: particle noise ignites it
early. Against fluid runs of the same class (0.564 ± 0.020) it is not low; the apparent
deficit of 0.89 came from comparing it with the fast `Zp` family (0.673). A deficit remains
only at `E_DP = 3e-4`: `H3` 0.504 and `H3-cool` 0.454 against 0.590 ± 0.048, at −1.8 and
−2.9 standard deviations of single runs.

**What remains open.**

- The values at 1e-5, 3e-6 and 1e-6 are single seeds, and no sweep slower than `A* ≈ 6` exists
  below 3e-5. A sweep four times slower at 3e-6 would test the plateau directly (about 8
  node-hours).
- The adiabaticity at the bounds is 2–3×10⁴, three decades beyond the slowest sweep.
  Finding 3 supports the extrapolation at `E_DP = 1e-4`.
- No kinetic run exists below `E_DP = 1e-4`.

Suggested correction: drop the fit `f ∝ E^{0.044}`; plot `f` against the pump peak (or the
ignition detuning) and quote the slow-sweep value 0.57 ± 0.02 for all drives. Label the weak-
drive runs by their class, not by `A ≈ 6`.

### 5. Transverse sidebands are excluded (medium, untested)

The Zakharov model keeps only the longitudinal projection `P_L(νE)`, and the PIC code is
electrostatic. For the `k = 0` pump the full Zakharov equation also has transverse sidebands,
with frequency mismatch `c²k²/2ω_p` in place of `(3/2)k²v_th²/ω_p`. They are the only
sidebands for `k ⟂ E_0` (check V5 confirms that the electrostatic model has none there).

- Their modulational instability has the same peak growth rate at wavelengths longer by
  `c/(√3 v_th)`, which is 27–490 before recombination (`T/m_e c² = 1.4e-6` to 4.6e-4).
- The boxes (512–4096 `λ_De`) are sized to hold about two unstable electrostatic wavelengths,
  so they hold none of the transverse ones.
- Neither HHS (1D) nor Li et al. (longitudinal projection) include this channel either. The
  Entity production runs that would test it were held.

I do not expect it to remove the absorption, since it is a further route by which the pump
breaks up. It could change the linewidth, its shift and therefore `f` and the self-detuning.
It belongs in the list of open items.

### 6. The comparison with HHS's own figures (medium)

Checked against the paper (arXiv:2510.13956 v1): the setup, the drives of both figures, the
quoted sentences, the cap (`O(1–100)` thermal energies, `10⁻⁸ ρ_γ`), the factors 3000 to 10⁷
and the ramp are as the repository states. The ramp is inconsistent in the paper itself:
`ω(t) = 0.8 ω_p + 0.1 ω_p t/5000` in App. B against "120% at `t = 10⁴`" and a resonance
"around `ω_p t = 5000`" in App. C. The literal reading used in `lzT3`/`lzT4` matches App. C;
the integrated one matches their `ω_p/H ≈ 7×10⁴`.

Two caveats on what the comparison shows:

- **Fig. 2.** "Entity reproduces HHS Fig. 2" holds after halving HHS's electron and ion
  curves. Without the halving Entity is 0.6 of HHS. The data README asserts that the published
  curves "miss a factor 1/2" but gives no evidence. HHS define the plotted energy as
  `n k_B T/2` (their Eq. 43). State what in their figure shows the factor, or quote the
  agreement as "within a factor 2".
- **Fig. 3.** Entity deposits 133 thermal energies where HHS report less than 2. Until that is
  explained, step (iv) of "Where the argument of HHS breaks down" is a hypothesis about their
  runs, and the relativistic explanation is tested only between two Entity runs
  (`f = 0.34` and 0.71), single seeds, with fewer particles than the fixed runs.

The Entity `Q_lin` normalisation (`T0/2` per particle in 1V) and the factor 2 of the literal
ramp are correct.

### 7. The linewidth exponent (low)

- `p = 0.709 ± 0.007` is the fit error over four runs. The run at `1e-4` is still drifting
  (`|ζ|` over its last three quarters: 6.77, 6.64, 6.06e-4), and the long run on the smaller box
  gives 4.94e-4. With that point `p = 0.645 ± 0.035`; without any `1e-4` point 0.705 ± 0.014;
  from the power, `P_ss ∝ E^{2−p}`, 0.715 ± 0.011.
- A fair statement is `p = 0.70 ± 0.05`, so `f = 1 − p/2 = 0.65 ± 0.03`.
- The 3D exponent is 0.686 from the linewidth and 0.646 from the power, from two drives, the
  stronger of which peaks at `W_0 = 1.36 W_*`. This does not exclude Li's 4/7 = 0.571.
- The closed form `f = (1+q)/(1+2q)` is correct (checked by an independent quadrature), and so
  are the two corrections to Sec. II A in `sec_analytic_notes.tex`.

### 8. One dimension (low)

- "1D fails (`f = 0.10–0.25`)" is a statement about the 1D fluid model. Its three slow sweeps
  are still absorbing when the window ends (4% of `Q_lin` in the last tenth), so their `f` is
  truncated.
- The only kinetic 1D sweeps in the repository (`HHS1D`, `HHS1D-noise`, strong drive) deposit
  0.53–0.58, against 0.64 in 2D.
- That a kinetic 1D plasma at weak drive fails to follow the sweep is plausible from the
  fixed-resonance Entity runs, but it is not shown.

### 9. `SUMMARY.md` against its own notebooks (low)

| Statement in `SUMMARY.md` | Notebook value |
|---|---|
| "Cosmological `A` is `10²–10⁴`" | `A_nl = 2.2–3.1×10⁴` at the bounds (notebook 09); 84–296 is the collisional line |
| "`f ≈ 0.5–0.75` … in 2D and 3D and in the kinetic simulation" | kinetic: 0.454, 0.504, 0.604 |
| "Compton cooling removes the heat at least 150× faster than it arrives" for `z ≳ 10⁵` (now 110×) | 148 (112 corrected) is the minimum over all redshifts of deposit time over relaxation time, reached at `z = 3×10³`; at `z = 10⁵` the plasma still heats by `ΔT/T = 0.46` (0.60 corrected) and the shift is 2.1 (2.4) linewidths |
| "an analytic deposit … 0.59, against the measured 0.57" | see finding 3: the ignition inputs are beat values |

Further small points:

- `n_e = n_b` ignores helium (6% in `ω_p`, 3% in `ε`).
- `quasi_static_deposit` calibrates `K` with `f_∞ = 0.567` but integrates the clipped profile,
  whose own integral is 0.601.
- Notebook 10 estimates the shift of the 1V Entity runs with the 3V coefficient
  `(5/4) T/m_e c²`. In 1V it is `(3/4) T/m_e c²`, so the quoted shifts are 5/3 too large.
- The sweeps start abruptly at the window edge, which leaves a free oscillation of amplitude
  `E/2X` (20% of the pump amplitude at ignition for `Zp` and `ZA40`). The effect on `f` is
  below 3%.

## Checked and sound

| Item | Test | Result |
|---|---|---|
| Sweep phase and work diagnostic, Zakharov | Undamped linear sweep on four production windows against the Fresnel integral (`test_zakharov_linear.py`, T1) | agrees to 1e-6; `dt = 2` identical |
| "A damped linear oscillator absorbs `Q_lin` for any width" | Damped linear sweep on the `Zh` window (T2) | 0.998, 0.969, 0.711 for `γ = 0.01, 0.1, 1 |ζ_0|`, equal to the truncated Lorentzian; `Zcoll-1` (0.711) is exactly this linear value |
| Nonlinear terms and normalisation | Static 1D soliton (T3) | frequency exact to 5 digits, shape to 4e-12 |
| Existing Zakharov validation | `validate_zakharov.py` rerun, output redirected to `out/zakharov_validation_rerun.json` | 6/6 pass, same values as the stored record (MI rate within 0.01% in 1D and 2D) |
| PIC drive, leapfrog resonance, `P_in`, `Q_in`, `W0` | Linear sweep against the exact oscillator (`test_espic_linear.py`) | 1.026–1.028 against 1.0305, inside the 0.8% noise term, at `dt = 0.1` and 0.2 |
| Deposit fractions | All 66 sweeps recomputed from `data/tables`; `Q_in(end)` against the trapezoid of the stored `P_in` | every value quoted in the notebooks is reproduced; the two integrals agree to 0.5% in all 66 |
| Window truncation | Absorption in the last tenth of each window | below 0.5% of `Q_lin` in every 2D and 3D turbulent sweep |
| Plateau in `A` | `f` at `E_DP = 1e-4` | 0.54, 0.58, 0.57 at `A` = 12, 20, 35: flat within the seed scatter |
| Sideband instability of the driven pump | Dispersion relation with detuning against seven ramp-and-hold runs (`check_ignition_threshold.py`) | decay rates to 1%, growth rates to 5–13%; threshold and its box dependence as predicted |
| Slow-sweep limit | Holds below the resonance, long runs above (`check_slow_sweep_limit.py`) | 0.56 ± 0.06, against 0.54–0.58 in the three slowest sweeps |
| Zakharov normalisation | Ponderomotive coefficient, `ν = −|E|²/4β²`, drive `E_DP/2` | standard form; matches Li et al. Eq. 3 |
| `Q_lin` | Envelope solution; `P_LZ = π ε² m/(3H)` | equals HHS Eq. 2 |
| Relativistic shift | `ω_p² ∝ 1 − 5T/2m_e c²` | standard; depends only on the mean kinetic energy, so tails do not matter |
| Compton balance | `ΔT/T = q/(2 ν_C ε_th)` | correct |
| Literature curves | sha256 against the pinned AxionLimits commit | all four identical |
| Attributions to Li et al. | arXiv:2611.40902 v1 | Eq. 14 coefficients, `t_res = (H ω_p)^{-1/2} = (1.5/ω̇)^{1/2}`, the bound, "weaker than linear-response", undriven PIC: all as stated |
| Attributions to HHS | arXiv:2510.13956 v1 | as stated (finding 6) |

Two attributions differ in detail: Li et al.'s loss term is `α_D (W_0 + W_s)^{1+D/2}`, not
`α_D W_s^{1+D/2}` (equivalent for `W_s ≫ W_0`, the limit they take), and they give no value
for the ion-acoustic damping, as `zakharov.py` already notes.

## Proposed follow-ups (not run)

1. Fix `H0`, add helium, rerun notebooks 07–09 (no simulation needed).
2. Ramp-and-hold runs in 3D and above the resonance (done here in 2D below it); rerun C8
   with the threshold `(E_DP/8)^(2/3)`.
3. A sweep four times slower than `Zw3e-6-A6`, to measure the slow-sweep value at weak drive
   directly (finding 4; about 8 node-hours).
4. A second and third seed of `H3`, to resolve the kinetic deficit at `E_DP = 3e-4`.
5. Accumulated-heat sweeps at `R = 100` in a window extended to +6 linewidths, and a
   detuning scan with long runs between +2 and +6, to fix the far wing that sets the Lyman-α
   bound (finding 1). A relativistic kinetic sweep at weak drive would test the shift itself.
6. The held Entity runs, or an electromagnetic Zakharov term, in a box of several `c/ω_p`
   (finding 5).

## Files in this folder

| File | Content | Run time |
|---|---|---|
| `check_cosmology.py` | Constants, the Hubble-rate correction, a first rough Lyman-α estimate (superseded by `check_accumulated_shift.py`) | seconds |
| `check_detuning_scan.py` | Beat test of the scan points, corrected `f_∞`, long-run summary | seconds |
| `test_zakharov_linear.py` | Fresnel, damped-line and soliton tests | 30 min, CPU |
| `test_espic_linear.py` | Linear sweep of the PIC code | 1 min, GPU |
| `run_offresonance_long.py` | Scan points repeated for `3×10⁵/ω_p` (`LONG_BRANCH`, `LONG_X`) | 40 min each, GPU |
| `run_adiabatic_hold.py` | Slow ramp to a detuning below resonance, then hold (`HOLD_X`) | 60 min each, GPU |
| `check_accumulated_shift.py` | Finding 1: inputs at `z = 2–6`, the model `f(R)`, the bound, comparison with the `acc_*` runs and the Entity pair | seconds |
| `run_accumulated_shift.py` | 2D sweep with accumulated heat and relativistic shift (`ACC_POINT`, `ACC_R`, `ACC_SEED`); checkpointed | 2–3 h each, GPU |
| `submit_step3.sh` | Slurm script for the four `Zw3e-5` and `ZhA25` runs (submit from `review/`) | 2.9 h, one shared GPU |
| `rerun_notebooks_h0.py` | Finding 2: notebooks 00, 07–09 executed in memory with the module's and the corrected `H0`; lists the changed lines | 5 min, CPU |
| `check_ignition_threshold.py` | Finding 3: dispersion relation of the driven pump, thresholds, comparison with the holds and with the ignition of the stored sweeps | 1 min |
| `run_ramp_hold.py` | Two-stage ramp to a detuning below resonance, then hold, with mode energies (`RH_X`, `RH_T`, `RH_L`) | 1.2–2.4 h each, GPU |
| `check_slow_sweep_limit.py` | Finding 3: `f_∞` from the holds and the long runs | seconds |
| `run_sweep_start.py` | Finding 4: the `Zp` sweep with a late start or stronger seed noise (`SW_START`, `SW_WS0`, `SW_SEED`) | 0.8–1 h each, GPU |
| `check_deposit_classes.py` | Finding 4: `f` against pump peak and ignition for all sweeps; plateau by drive; kinetic against fluid | seconds |
| `out/` | Outputs and logs of the runs above | |

All scripts run from the repository root after `module load python/3.13-26.11.0`, for example
`python review/check_cosmology.py`.
