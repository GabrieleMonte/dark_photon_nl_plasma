# Review 3: the bound 1/2 < f ≤ 1 and the Lyman-α self-limited heating estimate

Independent check, by an agent given no prior context, of two subsections of
`sec_analytic_notes.tex`: "A general bound" (`sec:f_bound`) and "Self-limited heating and the
Lyman-α bound" (`sec:lya_bound`). Its scripts are in `review/round3/`:

- `fbound*.py`, `fode.py`: stationary `f` for many closures, in the θ form and the Δ form.
- `fhyst.py`: damping that decreases with `W`.
- `fshift.py`: closures with a frequency shift.
- `lya*.py`: the Lyman-α numbers.

## Verdict

- **Bound.** The theorem stands for the stationary mean-field model.
  - The stationary relation, the factor-4 correction, uniqueness of `W(Δ)`, the θ identity, the
    inequality `ds ≤ tanθ dθ`, the weighted formula and its reduction to `1 − p/2` are all correct.
  - Eight monotone closures at three drives give `f` in [1/2, 1]. The θ and Δ forms agree to 1e-4.
- **Lyman-α.** The method stands.
  - Eq. `fR`, the saturation law, Eq. `F_lya` and the monotone-`c` inequality are correct.
  - Using `c(R_test ≤ R_b)` does bound the weakening from above.
  - The numbers needed correcting.

## Findings and how they were applied

| # | Finding | Change in the notes |
|---|---|---|
| 1 | The effective detuning is `Δ − δω`, given the convention of Eq. `gamma_domega` | Fixed |
| 2 | Failure (c) was misclassified: accumulated heat keeps `Δ_eff` monotonic but makes the shift history-dependent. Folds can push `f` below 1/2 or above 1 (`γ = W^1.218`, shift ±8W or ±30W gives `f` 0.04–3.6) | Rewritten |
| 3 | The lower bound needs only that `W` decreases along the wing, the upper bound only that `γ` does. `γ ∝ W^{-1/4}` gives `f = 3/2` | Added |
| 4 | `f > 1/2` holds strictly for single-valued `γ(W)`. The value 1/2 is approached only by a step closure with `γ ≥ E_DP/(2√W_th)` | Fixed: title, Eq. `f_half` and text |
| 5 | `f_∞ = 0.559 ± 0.055` lies only 1.6σ below 0.645, so the gap cannot be assigned mainly to the quiet approach (the closure also violates "γ depends on W alone") | Fixed |
| 6 | The closure range depends on the set tried | Range 0.50–0.87, with the closures named |
| 7 | 21.6 mixed `R_lin` (p = 0.70) with 1/p (p = 0.709) | Now uses p = 0.70 throughout: ≤ 22, 38× below Li |
| 8 | The narrowing should use ΔT_e/T_0 = 0.95 (1 eV per baryon, X_e = 0.82, T = 0.86 eV) | Factor 1.21 |
| 9 | The combined conservative value is ≈ 48 (p = 0.75, c = 1.9), not ≲ 45 | Fixed; 36 at p = 0.70 and 25 at p = 0.65 |
| 10 | The p range is narrower than the note's own systematics. Since `p ≤ 1`, the weakening is ≤ 130, still ≥ 6.5× below Li | Added |
| 11 | `c = 1.9` should rest on the core-profile quasi-static values `c(30) = 1.94`, `c(R_b) = 2.5` | Fixed |
| 12 | The linewidth is needed only at the bound's own drive, ≈ 1e-8, two decades below 1e-6, not 3.4 decades | Fixed |
| 13 | Unstated assumptions: isotropic heating (heating along the pump alone gives 9/4, ×2.3 in the weakening), `T_e/T_i → 2`, 2D calibration, equilibration evaluated at the bound (2–8 crossings) | Added |
| 14 | "On the same footing as Li" is an overstatement: Li extrapolates half a decade, our estimate about two | Rewritten |
| 15 | Far-wing values depend on the profile variant (`c(10³)` 6.4–8.6). The sweep-rate independence is only approximate | Range 6–9 and "nearly independent" |

Numbers after the corrections, electrons only, z = 2–6 (Li's bound is 860 ε_lin):

| Case | ε/ε_lin | Below Li by |
|---|---|---|
| measured c(30) = 2.3, p = 0.70 | ≤ 22 | 38× |
| c = 1.9, narrowing 1.21, p = 0.65 / 0.70 / 0.75 | 25 / 36 / 48 | 34× / 24× / 18× |
| any p ≤ 1, c = 1.9, narrowing | ≤ 130 | ≥ 6.5× |
