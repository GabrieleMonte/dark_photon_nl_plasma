# Review 4: answer to the external review `suggestions.md` (constraint calculation)

The external review (`suggestions.md`, 2026-12-29) ranks eight critiques. This round fixes the
ones that change numbers in the constraint calculation: §1 (normalization of each curve, and one
linewidth exponent), §3 (the clipped "lower limit") and §5c (root resolution of the quasi-static
model). §4 (response profile) is context only. §2, §5a–b, §6–8 are not addressed here.

Code: `python/analysis.py` (quasi-static block), `python/prerecomb_estimates.py`. Notebooks 07,
09, 00 and 10 re-executed; figure `09_firas_bound_v2` (`_v1` kept).

## §1. Each curve at its own normalization

Each published FIRAS curve maps `Q_lin(ε_lin)` into its observable. With self-detuning `f`
depends on the drive, so `f(ε) ε² = ε_lin²` has to be solved at that curve's own `ε_lin(m)`. With
`k = ε_lin,pub/ε_lin,I2` this is the review's `D0 → D0 k^{2−p}`, `ζ0 → ζ0 k^p` (`θ0` unchanged),
equivalent to evaluating `pe.compton_table` at `ε = ε_lin,pub/f_∞^{1/2}`.

- `pe.compton_table(..., eps_lin=None)`: optional published `ε_lin` per redshift (default
  unchanged: our own budget).
- `an.self_detuned_bound(ms, eps_lins, ...)`: the solve along a published curve, warm-started
  from the previous mass; returns `F`, `F_clip`, `D`, shift/linewidth, status and `k`.
- Notebook 09 (I3) and 00 use it for both curves. McDermott & Witte have `k = 0.97–1.53`,
  Arias `k = 0.48–1.47`.

The review's numbers at `z = 1e5` are reproduced by the old code (`p = 0.70`): budget 2.170,
McDermott & Witte 2.230, Arias 1.734. With the new solver they are 2.178, 2.241, 1.727 at
`p = 0.70`, and 2.279, 2.342, 1.819 at `p = 0.709` (adopted).

| `ε/ε_lin` | before (shared factor) | McDermott & Witte | Arias |
|---|---|---|---|
| `z = 1e6`, `3e5` | 1.34, 1.33 | 1.34, 1.33 | 1.34, 1.33 |
| `z = 1e5` (5.9e-7 eV) | 2.17 | **2.34** | **1.82** |
| `z = 3e4` (9.7e-8 eV), model only | 4.75 (`≥ 4.29`) | **5.38** (clipped 4.58) | **4.03** (clipped 3.93) |
| `z = 1e4` (1.9e-8 eV), not applicable | `≥ 5.19` (model 14.2) | clipped 5.19 (model 16.1) | clipped 5.19 (model 10.2) |
| tested | 1.33–3.30, `m ≥ 2.4e-7` | 1.33–3.28, `m ≥ 3.2e-7` | 1.33–3.52, `m ≥ 1.4e-7` |
| model only | 3.37–6.54 | 3.36–6.44 | 3.58–6.19 |
| not applicable (clipped model) | `≥ 5.05–5.19` | 5.04–5.20 (to 6.6e-8 eV) | 5.08–5.20 (to 3.7e-8 eV) |

The mean heating at `z = 3e4` is `D ≈ 70` (McDermott & Witte) and 15 (Arias), not 43. At our own
budget `z = 1e5` gives 2.28; the heated run `heat-z1e5` (at the REVIEW_2 solution) gives 2.27.

## §1. One linewidth exponent

`pe.ZETA_EXP` is now 0.709, the 2D fit of `an.zeta_power_law()` (0.709 ± 0.007), and the
only source: `an._qs_profile`, notebook 07 (G4/G6) and notebook 09 read it, and `_qs_profile`
raises if the fit and `pe.ZETA_EXP` differ by more than 5e-4. The systematic range 0.65–0.75
(3D 0.69–0.72) is kept wherever the text quotes it.

The Lyman-α estimate also moves to 0.709. The 0.70 was `pe`'s rounding of the fit, not a chosen
central value, REVIEW_3 #7 already required one exponent, and `≤ 22` is not conservative at the
measured `p`. The ±0.05 variation covers both values.

| quantity | `p = 0.70` | `p = 0.709` |
|---|---|---|
| `R_lin` (`z = 2–6`) | 20.1–20.4 | 22.5–22.8 |
| `ε/ε_lin`, measured `c = 2.3`; below Li | `≤ 22`; 38× | `≤ 25`; 34× |
| conservative, `p` = 0.65 / central / 0.75 | 25 / 36 / 48 | 27 / 40 / 51 |
| below Li | 34–18× | 32–17× |
| `p ≤ 1` cap; below Li | `≤ 130`; 6.5× | `≤ 140`; 6.2× |
| `R_b`, `A_eff` at the bound, `R_piv` | 1.2e3, 140, 0.079 | 1.5e3, 125, 0.083 |
| notebook 09, core profile: electrons only; ions share | 19.6–19.9; 8.2–8.3 | 22.0–22.3; 9.1–9.2 |
| Li's `ε` over the electrons-only bound | 32–61 | 30–58 |

Other numbers that move: G1 `ΔT_e/T_γ` 0.61 → 0.64 at `z = 1e5`, 8.5–1577 → 9.0–1665 below;
relaxation times per deposit `≥ 112 → ≥ 106`; electron–ion exchanges (notebook 10)
7.2e3–3.7e4 → 6.9e3–3.5e4, and `≥ 29 → ≥ 26` at `z = 1e4` with heating. G4 (+11, +41, +51,
+51%) and G6 (model/run 0.99, 1.05, 1.26) are unchanged.

Two numbers of `sec:lya_bound` do not follow from `review/round3`'s scripts: the drive at the
bound (0.6–1.4)e-8 and the wing-profile weakening "6–7". They are recomputed as `E_lin F` for
the measured and conservative cases, (0.9–1.8)e-8, and as the self-consistent wing-profile
solve and `c = 6`, 7–8.

## §3. Clipped-model estimate, not a lower limit

- `F_lower` is renamed `F_clip` in `self_detuned_factor` (no alias; the notebooks were the only
  users). The docstring and notebook 09 state the review's counterexample, which still holds:
  `D0 = 20`, `ζ0 = 1e-3`, `θ0 = 1e-12` give `F = 1.1085 < F_clip = 1.1313`.
- On the notebook-09 path `F_clip ≤ F` at every mass outside the tested range: 76 of 76
  (McDermott & Witte), 58 of 58 (Arias); `F_clip/F ≤ 0.9996`. The notebook prints this
  check. It holds on this path only and is not a bound on the physical response.
- No `min(F, F_clip)`. "At least", "≥" and "lower limit" are replaced by "clipped-model
  estimate" (conditional on the response beyond the six tested points) in notebooks 09 and 00,
  `SUMMARY.md` and the I3 summary rows. The Lyman-α `p ≤ 1` cap stays an inequality, because it
  follows from the bound `1/2 < f ≤ 1`, not from clipping.

## §5c. Root resolution

`an.quasi_static_deposit` now (1) samples `y = θ − 1` on `[0]` plus 8 decades in log below
`1.01 y_max`, where `y_max` solves `K g_max (1+y)^a = y`, (2) brackets every sign change and
exact zero, (3) refines all of them at once with `scipy.optimize.elementwise.find_root`, and
(4) follows the branch explicitly. From the previous root it moves to the nearest root above if
`h > 0`, and to the nearest one below if `h < 0`. A local `brentq` is the fallback for a root
lost between grid points. It returns the largest number of roots, the count of multi-root
points and the folds.

| check | before | after |
|---|---|---|
| `D = 0.1`, `σ = 250` (review): notebook grid; default; 4× θ | 0.04491; 0.05633; 0.05912 | 0.05956–0.05958 from 2001×2001 to 8001×8001 (3 roots, fold at `x ≈ −1`) |
| path, `an.QS_GRID` against a finer grid, quoted `F` (tested, model only) | 2.5e-2 | 6.3e-4 (16001×4001) |
| same, `F_clip` | – | 3.5e-4 |
| model-alone `F` beyond the tested shift (not quoted) | – | 4.7% (`x` resolution, first order; `z = 1e4`: 16.10, 16.79, 16.90, 16.96 at 2001–32001 in `x`) |

Grids 1001×2001, 2001×4001 and 4001×8001 along the McDermott & Witte path agree to 0.08% in
quoted `F` and `F_clip`. Other deposits change by at most 3e-4, except at `D = 2000`, where `x`
resolution dominates. The default `an.QS_GRID` is now `(2001, 2001, 1e8)` instead of
`(7001, 8001, 1e8)`: about 0.1 s per evaluation, 8 evaluations per mass. This is a behavior
change of the default; results at the old grid agree within the numbers above.

## Open

- Each curve is solved with our single-budget heating model at its own `ε_lin`. That is an
  intermediate step: neither distortion calculation is rerun (§1, §2).
- `next_runs/RUN_PLAN.md` still quotes `D = 43` and `F = 4.75` for `z = 3e4`, and
  `next_runs/README.md` says "lower limit". They were left to the agent working there.
