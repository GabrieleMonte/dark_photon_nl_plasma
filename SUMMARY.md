# Summary: what a slow dark-photon resonance crossing deposits in a nonlinear plasma

> **Status (2026-12-21): work in progress, not for circulation.**
> - All planned runs are done: the weak-drive test below the ion-acoustic line (`E_DP = 1e-6`,
>   check H3) and the pre-recombination checks of heating and collisions (G4, G5).
> - Open: a proper spectral-distortion calculation (notebook 09 uses a crude energy budget).
> - Every number quoted below is recomputed in the notebooks named next to it.

## The question

A dark photon of mass `m_A'` converts resonantly into plasma waves where the plasma frequency
`ω_p` equals `m_A'`. As the Universe expands, `ω_p` falls, so the resonance is crossed at a
slow sweep rate `ω̇`. For a linear plasma the energy deposited per crossing is the Landau–Zener
value `Q_lin = π E_DP²/(2 ω̇)` (in our units), independent of the damping. Here
`E_DP = v_q/v_th` measures the drive.

The plasma is not linear, and two recent papers disagree about what that does: Hook, Huang &
Shalaby (arXiv:2510.13956, "HHS") and Li, Lin, Xing & Zhang (arXiv:2611.40902, "Li"). The next
section compares them with this work.

We measure `f = Q_in/Q_lin` directly. Sweeps are driven through resonance in a driven Zakharov
model (1D, 2D, 3D) and in a 2D electrostatic particle-in-cell code (ES PIC).

## HHS, Li et al. and this work

All three agree on the first step. Long before the linear deposit has built up, the growing
plasma waves perturb the density, shift the local plasma frequency and break the coherent
resonant growth: the field saturates early. They differ on what happens after that.

| | HHS | Li et al. | This work |
|---|---|---|---|
| Simulations | 1D3V PIC, fixed resonance and one fast sweep, strong drive (`v_q/v_th = 1e-3–1`) | 2D Zakharov at fixed resonance; one undriven 2D PIC collapse | Slow sweeps at weak drive (`E_DP = 1e-6–3e-4`): Zakharov in 1D, 2D, 3D, and 2D ES PIC |
| After saturation | Absorption shuts off once the deposit is about the electron thermal energy, `O(1–100) ε_th` | Absorption continues: a steady turbulent state in which the drive keeps feeding collapse, which dissipates the energy. HHS miss it because this channel is absent in 1D | Confirms Li: steady absorption in 2D and 3D, absent in 1D, with no fading over time |
| Deposit per crossing | Capped near the thermal energy | `Q_Li = P_ss (1.5/ω̇)^{1/2}`: the steady power times the **linear** resonance time; by their own statement below linear response | `f Q_lin` with `f ≈ 0.57`, i.e. `κ A f ≈ 8–76` times `Q_Li`: the drive stays inside the wide turbulent line for `~A` linear resonance times |
| Lyman-α (`z = 2–6`; budget ~1 eV per baryon, comparable to the thermal energy) | No constraint | `ε ≲ 2.6e-12` at `m_A' ≈ (0.9–3.2)e-13 eV` | Li's bound is safe and conservative: it moves to within ~1.3 of their own linear-response curve |
| Pre-recombination spectral distortions (budget ~`10⁵` thermal energies) | Dead: the cap falls 3–4 orders of magnitude short | Not discussed | Reopened: no shutoff with heat removed by Compton cooling (`z ≳ 10⁵`) or with the plasma heated 6–35× (tested; `z ≲ 3×10⁴` needs 7–1200×); heating raises `f` |

In one line: HHS read field saturation as the end of absorption. Li showed that absorption goes
on, but counted it only over the linear resonance time. We measure it over the whole sweep and
find it close to the linear answer.

**Why this matters before recombination.** HHS's cap is set by how much heat the plasma can
hold. For `z ≳ 10⁵` Compton cooling removes the heat at least 150× faster than it arrives, so the
plasma never holds more than a fraction of its thermal energy. Our thermostatted kinetic run
reproduces this setup and absorbs steadily with no shutoff. For `z ≲ 3×10⁴` the plasma must
itself heat 7–1200× during the crossing. That is HHS's question head-on. A fluid model whose
temperature follows the absorbed energy answers it up to 6–35× heating: the absorption does not
shut off, it rises by about a third (notebook 07, G4). Collisions at their pre-recombination
strength leave `f` unchanged within the run-to-run scatter (G5).

### Where the argument of HHS breaks down

The argument of HHS proceeds in four steps, and we find that the first is correct while the
remaining three fail for the weak, slowly swept drive that sets cosmological bounds. We summarize
each step below together with the measurement that tests it, since the conclusion that resonant
conversion is unconstrained rests on all four.

**(i) Nonlinearities saturate the coherent resonant growth early.** We agree. As the uniform
Langmuir mode grows, the ponderomotive force drives density perturbations that shift the local
plasma frequency, so that the coherent response to the uniform dark-photon field saturates long
before the linear deposit has built up. In every 2D and 3D sweep in the collapse-first class the
pump stores at most 25% of `Q_lin` at its peak, and in the weakest drives only 2% (notebooks 04
and 08), confirming that saturation occurs well before the crossing, as HHS and Li et al. both
describe.

**(ii) Once detuned, the plasma stops absorbing.** This is the central step of HHS, and it is
where the physics departs from their picture. The density perturbations do not move the
resonance away from the drive but rather broaden it: a turbulent plasma contains a distribution
of local plasma frequencies, so that it responds over a band of width `|ζ|` instead of at a single
frequency, and a drive slightly detuned from the unperturbed `ω_p` remains resonant with part of
the plasma. We measure this band directly by holding the drive at fixed detunings, finding steady
absorption from roughly `−0.5|ζ|` to `+1.5|ζ|` in both 2D and 3D (notebooks 03 and 05). Held
exactly on resonance, the same plasma absorbs at a constant rate up to `ω_p t = 10⁷` in the fluid
model and `10⁶` in the kinetic simulation (notebook 06), at least two orders of magnitude beyond
the longest run of HHS (`ω_p t ≈ 8×10⁴`), establishing that a saturated plasma keeps absorbing
rather than shutting off.

**(iii) The time spent on resonance is too short to deposit the energy required by a bound.** In a
slow sweep, broadening the line lowers the absorbed power but lengthens the time spent inside it,
from the linear time `ω̇^{-1/2}` to `|ζ|/ω̇`, a factor `A` longer. The two effects cancel, as in the
textbook Landau–Zener problem, where a damped linear oscillator swept slowly absorbs the same
total energy for any width of its line. Nonlinear broadening therefore increases rather than
reduces the time on resonance, and the total deposit approaches the linear value: we find
`f = Q_in/Q_lin ≈ 0.5–0.75` across drives from `10⁻⁶` to `3×10⁻⁴`, in 2D and 3D and in the
kinetic simulation, with a slow-sweep limit `f_∞ ≈ 0.57` (notebooks 03 and 05). This cancellation
holds only if the broadened line keeps dissipating what it absorbs, which is where dimension
enters.

**(iv) One spatial dimension captures the dynamics.** It does not, and this explains why the
simulations of HHS show a shutoff. In one dimension the modulational instability produces stable
Langmuir solitons, which trap the absorbed energy in coherent structures without dissipating it,
so that the line stops absorbing. In two and three dimensions wave packets instead collapse to
small scales, where Landau damping removes their energy, providing a continuous sink that
sustains a steady absorbing state. The same Zakharov solver at identical parameters gives
`f = 0.10–0.25` in 1D and `f = 0.54–0.75` in 2D and 3D (notebook 03), isolating dimension as the
origin of the shutoff. A direct test with the same particle-in-cell code at the sweep parameters
of HHS, quasi-1D against 2D, is in progress.

Together, these steps account for the difference between the cap of HHS and our result. The
`10⁻⁸` of the radiation energy that HHS identify as the maximum injection is roughly the thermal
energy of the electrons relative to the radiation, and would act as a ceiling only if the plasma
had to retain the absorbed energy or stopped absorbing once heated. Instead, the energy flows
through the plasma, from the waves into heat and, via Compton scattering, into the photons, so
that the total deposit is the absorbed power integrated over the time spent in the broadened
line, which is `f ≈ 0.6` of the linear deposit. The `10⁻⁴` required by FIRAS is therefore reached
at a coupling only `f^{-1/2} ≈ 1.1–1.4` times larger than in the linear analysis (notebook 09, I3),
rather than the factor of at least 3000 quoted by HHS.

### Which constraints this restores

The factor `f` rescales the deposited energy, so that a bound on the coupling weakens only by
`f^{-1/2}`, i.e., by `1.1–1.4` for `f ≈ 0.5–0.85`, wherever the bound arises from the heating of a
homogeneous, ionized plasma by a weak and slowly swept drive and the deposit is linear in `ε²` at
the bound. This covers the two cases we have checked explicitly: the pre-recombination FIRAS
bounds of Arias et al. (arXiv:1201.5902) and McDermott & Witte (arXiv:1911.05086) between
`10⁻⁹` and `5×10⁻⁵ eV` (notebook 09, I3), and the Lyman-α bound of Li et al. at `z = 2–6`, which
becomes stronger rather than weaker since their deposit falls below ours by `κ A f`. While it is
tempting to conclude that every resonant-conversion bound survives up to this rescaling, several
classes lie outside what we have tested. Specifically, (i) bounds from the dark ages between
recombination and reionization, such as those from CMB anisotropies and 21-cm observations,
involve a plasma ionized at the `10⁻⁴` level, where electron–neutral collisions and the low
plasma frequency may modify the collapse dynamics, (ii) bounds from an inhomogeneous medium
involve several crossings per line of sight in regions of different density, and (iii) above
`~5×10⁻⁵ eV` the conversion probability at the bound approaches unity, so that the deposit is no
longer linear in `ε²`. We expect the mechanism identified here to operate in these cases as
well, but establishing this requires dedicated simulations, which we leave to future work.

## The answer

| Result | Notebook |
|---|---|
| A slow sweep deposits `f ≈ 0.5–0.75` of `Q_lin` in 2D and 3D, fluid and kinetic. | 03, 05 |
| `f` depends on the adiabaticity `A = |ζ|/ω̇^{1/2}`, not on the drive. Its slow-sweep limit is `f_∞ ≈ 0.57` in both 2D and 3D. | 03, 05 |
| 1D does not follow the sweep (`f = 0.10–0.25`): collapse needs two or more dimensions. | 03 |
| Li's estimate is low by `κ A f` with `κ ≈ 3`, a factor of 8–76 in our collapse-first runs and growing with `A`. Their mechanism is right and their bound is safe; with `f ≈ 0.6` it moves to within ~1.3 of their own linear-response curve. | 03, 09 |
| The condition: collapse must start before the crossing. If it starts after, the pump stores the linear deposit and dumps it (`f ≈ 1`). Cosmological sweeps are deep in the collapse-first class. | 04 |
| The turbulent absorption does not fade with time: 2D fluid to `10⁷ ω_p⁻¹`, kinetic to `10⁶`. The kinetic run grows strong electron tails and still absorbs at the same rate. | 06 |
| Heating does not shut the absorption off. Kinetic, electrons heated 4.6×: effect `0 ± ~15%`. Fluid, plasma heated 6–35× as before recombination (Compton-balanced, two seeds): `f` rises by ~1/3. | 07 |
| Coulomb collisions at their pre-recombination strength (damping ~1% of the turbulent linewidth) do not change `f` beyond the run-to-run scatter; strong collisions only push it towards the linear value. | 07 |
| `f` holds below the line where the turbulence turns subsonic: `f ≈ 0.56` at `E_DP = 1e-6`, within 2–5× of the drives that set the bounds. | 08 |

## What is new

Before this work, HHS and Li et al. both simulated the plasma at fixed resonance (HHS also ran
one fast, strong-drive sweep in 1D) and turned the result into a deposit through an assumed
duration. Nobody had simulated what matters cosmologically: a weak drive swept slowly through
resonance, in two or three dimensions.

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
6. **A pre-recombination constraint region reopens, in part.** HHS's argument made the resonant
   spectral-distortion constraints look dead, and our own earlier work agreed. With the
   measured `f`, a crude distortion budget is met at `ε ≈ 1e-10` (`z = 10⁶`) to `1.5e-12`
   (`z = 3×10³`). Two regimes differ:
   - `z ≳ 10⁵` (`m ≳ 6e-7 eV`): Compton cooling carries the heat away, and the thermostatted
     kinetic run supports steady absorption. Coulomb collisions, absent from all these
     simulations (and from HHS's and Li's), damp the waves by only ~1% of the turbulent
     linewidth; adding them leaves `f` unchanged within the scatter.
   - `z ≲ 3×10⁴` (`m ≲ 1e-7 eV`): the plasma must heat 7–1200× during the crossing, which is
     where HHS's shutoff could have applied. In a fluid model whose temperature follows the
     absorbed energy, heating by 6–35× raises `f` by about a third instead (two seeds), and a
     quasi-static model built on the measured line shape, which matches the runs, keeps that
     trend to 1200×. At ~30× the simulation boxes are already marginal and beyond it too
     small, so the largest heating rests on that model.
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
- **Before recombination** (07, 09). A proper distortion calculation (Green's function, FIRAS
  `μ` and `y`, helium recombination in the mass–redshift map) to turn the deposit into a bound.
  Heating beyond ~35× rests on a quasi-static model. The heated fluid runs use a reduced heat
  capacity (faster heating than nature: a harsher test) and lack the kinetic tails, which
  collisions would erase before recombination anyway.
- **Numerical settings** (01). Time step, grid spacing and box size move `f` by less than ~5%.

## How to read the notebooks

Start with `notebooks/00_overview.ipynb`: the 34 checks, the headline figure, the run
inventory. Then go to the notebook of each class.

Each notebook ends with a table comparing its recomputed values with those of our working
write-up, "the note" (`DPDM_SWEPT_RESONANCE.md`, not included here). The note's values are in
each notebook's `NOTE` dict. Where they differ, the notebook gives the reason; `00_overview`
collects all of these.
