# Summary: what a slow dark-photon resonance crossing deposits in a nonlinear plasma

> **Status (2026-12-20): work in progress, not for circulation.**
> - All planned runs are done, including the weak-drive test below the ion-acoustic line
>   (`E_DP = 1e-6`, check H3).
> - The argument that collisions do not change the result before recombination has not been
>   made; it affects notebooks 07 and 09 only.
> - Every number quoted below is recomputed in the notebooks named next to it.

## The question

A dark photon of mass `m_A'` converts resonantly into plasma waves where the plasma frequency
`ω_p` equals `m_A'`. As the Universe expands, `ω_p` falls, so the resonance is crossed at a
slow sweep rate `ω̇`. For a linear plasma the energy deposited per crossing is the Landau–Zener
value `Q_lin = π E_DP²/(2 ω̇)` (in our units), independent of the damping. Here
`E_DP = v_q/v_th` measures the drive.

The plasma is not linear. On resonance the driven oscillation turns into Langmuir collapse
turbulence. Li, Lin, Xing & Zhang (arXiv:2611.40902, "Li") estimate the deposit as the
turbulent power at fixed resonance times the linear resonance time,
`Q_Li = P_ss (1.5/ω̇)^{1/2}`. They derive a Lyman-α bound `ε ≲ 2.6e-12` for
`m_A' ≈ (0.9–3.2)e-13 eV` from it. Hook, Huang & Shalaby (arXiv:2510.13956) found in 1D, at
strong drive and fixed frequency, that the absorption shuts itself off.

We measure `f = Q_in/Q_lin` directly. Sweeps are driven through resonance in a driven Zakharov
model (1D, 2D, 3D) and in a 2D electrostatic particle-in-cell code (ES PIC).

## The answer

| Result | Notebook |
|---|---|
| A slow sweep deposits `f ≈ 0.5–0.75` of `Q_lin` in 2D and 3D, fluid and kinetic. | 03, 05 |
| `f` depends on the adiabaticity `A = |ζ|/ω̇^{1/2}`, not on the drive. Its slow-sweep limit is `f_∞ ≈ 0.57` in both 2D and 3D. | 03, 05 |
| 1D does not follow the sweep (`f = 0.10–0.25`): collapse needs two or more dimensions. | 03 |
| Li's estimate is low by `κ A f` with `κ ≈ 3`, a factor of 8–76 in our collapse-first runs and growing with `A`. Their mechanism is right and their bound is safe; with `f ≈ 0.6` it moves to within ~1.3 of their own linear-response curve. | 03, 09 |
| The condition: collapse must start before the crossing. If it starts after, the pump stores the linear deposit and dumps it (`f ≈ 1`). Cosmological sweeps are deep in the collapse-first class. | 04 |
| The turbulent absorption does not fade with time: 2D fluid to `10⁷ ω_p⁻¹`, kinetic to `10⁶`. The kinetic run grows strong electron tails and still absorbs at the same rate. | 06 |
| Heating the electrons 4.6× during a crossing does not shut the absorption off (effect `0 ± ~15%`). | 07 |
| `f` holds below the line where the turbulence turns subsonic: `f ≈ 0.56` at `E_DP = 1e-6`, within 2–5× of the drives that set the bounds. | 08 |

## What it rests on, and what is open

- **Extrapolation in drive strength** (notebook 08). The runs span `E_DP = 1e-6–3e-4`; the
  bounds need `2–6e-7`. `f` declines mildly towards weak drive. No single step is resolved,
  but a fit over all drives prefers the decline; extrapolated to the bounds it gives
  `f ≈ 0.54`, which moves `ε` by ~5%.
- **Extrapolation in `A`** (03, 05). It is tested to `A ≈ 35`, and the slow-sweep limit from
  fixed-detuning scans covers `A → ∞`. Cosmological `A` is `10²–10⁴`.
- **Statistics** (05). A single run scatters by 6–12% in `f`; differences below ~15% between
  single runs are not resolved. ES PIC runs are single-seed.
- **Before recombination** (07, 09). The bound sketched in notebook 09 needs Compton coupling
  (estimated: harmless) and collisions (not done).
- **Numerical settings** (01). Time step, grid spacing and box size move `f` by less than ~5%.

## How to read the notebooks

Start with `notebooks/00_overview.ipynb`: the 34 checks, the headline figure, the run
inventory. Then go to the notebook of each class.

Each notebook ends with a table comparing its recomputed values with those of our working
write-up, "the note" (`DPDM_SWEPT_RESONANCE.md`, not included here). The note's values are in
each notebook's `NOTE` dict. Where they differ, the notebook gives the reason; `00_overview`
collects all of these.
