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

## What is new

Before this work, Li et al. and HHS both treated the plasma at fixed resonance and multiplied
by an assumed duration. HHS, and our own earlier work after them, concluded that the absorption
shuts off. Nobody had simulated what matters cosmologically: a weak drive swept slowly through
resonance.

1. **First direct measurement of the swept deposit in a nonlinear plasma.**
   - `f ≈ 0.5–0.75` across 2D and 3D, fluid and kinetic, drives from `1e-6` to `3e-4`, and seven
     model-parameter variants.
   - Its slow-sweep limit `f_∞ ≈ 0.57` is the same in 2D and 3D. It comes independently from
     fixed-detuning scans and agrees with a real sweep at `A ≈ 35`.
   - The physical picture: the turbulent line is wide and keeps absorbing while the drive is
     inside it, so the total approaches the linear answer although the plasma is strongly
     nonlinear at every instant.
2. **Li et al.'s bound is safe but conservative, by a computable factor.**
   - Their deposit is low by `κ A f`, with `κ = πE²/(√6 |ζ| P_ss) ≈ 3` fixed by the
     fixed-resonance run. That is 8–76 in our runs and grows with `A` (`10²–10⁴` in cosmology).
   - Their bound moves to within `f^{-1/2} ≈ 1.3` of their own linear-response curve. Read off
     their figures (not recomputed here), that is ~300–1000× tighter in `ε` than their quoted
     bound.
   - The only route by which their bound could be unsafe, a fading of the turbulent absorption
     over the long time before the crossing, is closed. There is no fading to `10⁷ ω_p⁻¹` (2D
     fluid) or `10⁶` (kinetic).
3. **A regime condition that reconciles the earlier pictures.**
   - `f ≈ 0.6` requires the collapse to start before the crossing; otherwise the pump stores
     the linear deposit and dumps it (`f ≈ 1`).
   - Empirically, onset time × `ω̇^{1/2}` is ≤ 1.4 in every sweep in the band and ≥ 2.0 in every
     one outside it. Cosmological sweeps are deep in the collapse-first class.
   - 1D fails (`f = 0.10–0.25`): without transverse collapse the line shuts itself off, so 1D
     simulations cannot answer this question.
4. **Kinetic and heating robustness.**
   - The kinetic plasma grows the strong electron tails behind HHS's shutoff (0.35% of electrons
     carry 57% of the electron energy) and keeps absorbing at an undiminished rate.
   - Electrons heated 4.6× during a crossing, with `T_e/T_i ≈ 4.5`, change `f` by `0 ± ~15%`;
     a reduction above ~22% is excluded at 2σ.
   - Compton drag is negligible at every redshift; Compton coupling holds `T_e` for
     `z ≳ 10⁵`, and below that the question reduces to heating.
5. **The weak-drive extrapolation survives a regime change.**
   - Towards the drives of the bounds the collapse turns from supersonic to subsonic near
     `E_DP ≈ 5e-6`.
   - At `3e-6` (at the line) and `1e-6` (below it), `f = 0.578` and `0.563`.
   - A mild decline, `f ∝ E^{0.044}`, gives `f ≈ 0.54` at the bounds' drives: ~5% in `ε`.
6. **A pre-recombination constraint region reopens.** The fixed-resonance framework made the
   resonant spectral-distortion constraints look dead. With the measured `f`, a crude
   distortion budget is met at `ε ≈ 1.5e-12` (`z = 3×10³`) to `1e-10` (`z = 10⁶`). This is
   conditional on the collision argument (open) and on a proper distortion calculation.
7. **Tools.**
   - A driven Zakharov code with a swept drive (1D/2D/3D, GPU). It is validated against
     analytic growth rates and closes its energy budget to `10⁻⁴–10⁻⁹`.
   - A 2D electrostatic PIC code built for this problem: resonance-centred leapfrog drive,
     shape-compensated field solve chosen by a filter scan, and an electron thermostat that
     mimics Compton drag.
   - This repository: 62 runs, ten notebooks that recompute every number, and an Entity build
     recipe for electromagnetic PIC follow-ups.

**Confirmation rather than new.**
- Li's fixed-resonance turbulent state: the shape of their Eq. 14, with amplitude 3.0–3.5×
  higher.
- The linewidth scaling `|ζ| ∝ E^{0.71}`.
- HHS's strong-drive shutoff: not overturned, but shown to belong to a different regime from
  the one that sets bounds.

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
