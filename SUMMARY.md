# Summary: what a slow dark-photon resonance crossing deposits in a nonlinear plasma

> **Status (2026-12-23): work in progress, not for circulation.**
> - All planned runs are done, including the pre-recombination checks of heating, collisions and
>   relativistic self-detuning (G4–G6) and a direct comparison with HHS's own setup (notebook 10).
> - Open: a proper spectral-distortion calculation (notebook 09 rescales the published linear
>   bounds), and the cause of HHS's swept (Landau–Zener) result, their Fig. 3, which we do not
>   reproduce; their fixed-resonance runs (Fig. 2) do reproduce.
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
| Simulations | 1D1V PIC at `T0 = 10⁻³ m_e c²`, fixed resonance and one fast sweep, strong drive (`v_q/v_th = 1e-3–1`) | 2D Zakharov at fixed resonance; one undriven 2D PIC collapse | Slow sweeps at weak drive (`E_DP = 1e-6–3e-4`): Zakharov in 1D, 2D, 3D, and 2D ES PIC |
| After saturation | Absorption shuts off once the deposit is about the electron thermal energy, `O(1–100) ε_th` | Absorption continues: a steady turbulent state in which the drive keeps feeding collapse, which dissipates the energy. HHS miss it because this channel is absent in 1D | Confirms Li: steady absorption in 2D and 3D, absent in 1D, with no fading over time |
| Deposit per crossing | Capped near the thermal energy | `Q_Li = P_ss (1.5/ω̇)^{1/2}`: the steady power times the **linear** resonance time; by their own statement below linear response | `f Q_lin` with `f ≈ 0.57`, i.e. `κ A f ≈ 8–76` times `Q_Li`: the drive stays inside the wide turbulent line for `~A` linear resonance times |
| Lyman-α (`z = 2–6`; budget ~1 eV per baryon, comparable to the thermal energy) | No constraint | `ε ≲ 2.6e-12` at `m_A' ≈ (0.9–3.2)e-13 eV` | Li's bound is safe and conservative: it moves to within ~1.3 of their own linear-response curve |
| Pre-recombination spectral distortions (budget ~`10⁵` thermal energies) | Dead: the cap falls 3–4 orders of magnitude short (`ε` weakened ≥ 3000×) | Not discussed | Alive: `ε` weakened by `1.3×` for `m ≳ 3×10⁻⁶ eV`, growing to `~7×` at `3×10⁻⁹ eV` and `~10×` at `10⁻⁹ eV` as relativistic self-detuning sets in at low redshift |

In one line: HHS read field saturation as the end of absorption. Li showed that absorption goes
on, but counted it only over the linear resonance time. We measure it over the whole sweep and
find it close to the linear answer.

**Why this matters before recombination.** HHS's cap is set by how much heat the plasma can
hold. For `z ≳ 10⁵` Compton cooling removes the heat at least 110× faster than it arrives, so the
plasma never holds more than a fraction of its thermal energy, and our thermostatted kinetic run,
which reproduces this setup, absorbs steadily with no shutoff. At lower redshift the plasma must
itself heat during the crossing, by `9–1600×` at `z = 3×10⁴–3×10³` before self-limitation, and
heating matters through one channel that we initially overlooked: a hotter plasma has a lower
plasma frequency, `ω_p,eff ≈ ω_p [1 − (5/4) T/m_e c²]`. While the temperature itself only
relabels the resonance redshift, its change during the crossing shifts the resonance by
`(5/4) ΔT/m_e c²`, which is tiny in absolute terms but must be compared with the turbulent
linewidth `|ζ| ~ 10⁻⁵ ω_p`. Since heating lowers `ω_p,eff` in the same direction as the
cosmological sweep, the plasma slides through its own line faster and limits its own heating
(notebook 07, G6). A fluid model with this shift, validated against simulations at shift-to-
linewidth ratios of 2, 10 and 50 (deposit reduced to 0.41, 0.15 and 0.05 of the unheated value),
gives a bound on `ε` weaker than the linear one by `1.3×` for `z ≳ 3×10⁵`, `1.7×` at `z = 10⁵`,
and `2.6×`, `3.9×` and `6.9×` at `z = 3×10⁴`, `10⁴` and `3×10³`, reaching `~10×` at the lowest
mass of the FIRAS range, `10⁻⁹ eV` (notebook 09, I3). Without the
shift, heating by `6–35×` raises `f` by about a third (G4), which applies only where the shift
stays well below the linewidth. Collisions at their pre-recombination strength leave `f`
unchanged within the run-to-run scatter (G5).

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

**(iv) The simulations of HHS capture the cosmological dynamics.** HHS present two sets of
simulations, and we reproduce their setup directly for both (notebook 10). Their fixed-resonance
runs (their Fig. 2, at `v_q/v_th = 3×10⁻²` and `10⁻³`) reproduce qualitatively with the
relativistic code Entity, which if anything puts somewhat less energy than HHS into the `k ≠ 0`
electron and ion channels, so that in one dimension, at fixed resonance and these drives, the
coherent field saturates and the absorption slows to a crawl, as they describe. Their swept,
Landau–Zener runs (their Fig. 3, at `v_q/v_th = 1` and `0.1`), on which the conclusion for a
crossing rests, do not reproduce. Already in our September reproduction Entity heated the
electrons by roughly `960×` at `v_q/v_th = 1`, against their statement that the electron kinetic
energy "is not even changed by a factor of 2". These runs fail to describe the cosmological
crossing for two reasons. First, dimension: at
the weak, slow drives that set bounds, the modulational instability in one dimension produces
stable Langmuir solitons that trap the absorbed energy, whereas in two and three dimensions wave
packets collapse to scales where Landau damping removes it, and the same Zakharov solver gives
`f = 0.10–0.25` in 1D against `0.54–0.75` in 2D and 3D (notebook 03). Second, and dominant in
their own swept runs, relativity: HHS start from `T0 = 10⁻³ m_e c²` and drive strongly, so the
electrons heat to a sizeable fraction of `m_e c²` and the plasma detunes itself. Specifically,
Entity at the parameters of their swept runs gives `f = 0.34` at `T0 = 10⁻³ m_e c²` against
`f = 0.71` at `T0 = 10⁻⁴ m_e c²` for `v_q/v_th = 0.1`, and `f ≈ 0.01–0.02` for `v_q/v_th = 1`,
whereas our non-relativistic PIC agrees with Entity once relativity is negligible. Even so,
Entity does not reproduce the absence of any transfer in the `v_q/v_th = 0.1` panel of their
Fig. 3, which it exceeds by roughly two orders of magnitude, and the description of their
frequency ramp is internally inconsistent, so that the origin of their swept-case result remains
open. Before recombination the same relativistic mechanism enters
only through heating, at a strength set by the ratio of the heating-induced shift to `|ζ|`, which
yields the mass-dependent weakening given above rather than the suppression seen in their runs.

Together, these steps account for the difference between the cap of HHS and our result. The
`10⁻⁸` of the radiation energy that HHS identify as the maximum injection is roughly the thermal
energy of the electrons relative to the radiation, and would act as a ceiling only if the plasma
had to retain the absorbed energy or stopped absorbing once heated. Instead, the energy flows
through the plasma, from the waves into heat and, via Compton scattering, into the photons, so
that the total deposit is the absorbed power integrated over the time spent in the broadened
line, which is `f ≈ 0.6` of the linear deposit where heating is negligible. The `10⁻⁴` required by
FIRAS is therefore reached at a coupling `1.3×` larger than in the linear analysis at high mass,
and up to `~10×` larger at the lowest masses where relativistic self-detuning reduces `f`
(notebook 09, I3), rather than the factor of at least 3000 quoted by HHS.

### Which constraints this restores

The factor `f` rescales the deposited energy, so that a bound on the coupling weakens by
`f^{-1/2}` wherever the bound arises from the heating of a homogeneous, ionized plasma by a weak
and slowly swept drive and the deposit is linear in `ε²` at the bound. This covers the two cases
we have checked explicitly. For the pre-recombination FIRAS bounds of Arias et al.
(arXiv:1201.5902) and McDermott & Witte (arXiv:1911.05086), the weakening is `1.3×` between
`3×10⁻⁶` and `5×10⁻⁵ eV` and grows towards lower masses, to `~10×` at `10⁻⁹ eV`, as relativistic
self-detuning reduces `f` (notebook 09, I3). The Lyman-α bound of Li et al. at `z = 2–6` instead
becomes stronger, since their deposit falls below ours by `κ A f` and the heating-induced shift
there stays below the linewidth. While it is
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
| 1D does not follow the sweep (`f = 0.10–0.25`). At resonance the 1D nonlinearity is almost purely a frequency shift (damping/linewidth 0.07, against 0.7–0.94 in 2D and 3D): solitons store energy instead of collapsing and dissipating it. | 03 |
| An analytic deposit. The mean-field closure gives `f = 1 − p/2` for a linewidth `|ζ| ∝ E^p`; the measured `p ≈ 0.7` in both 2D and 3D gives 0.645, and the quiet approach before the turbulence ignites lowers it to 0.59, against the measured 0.57. The same model gives 0.34 for a reversed sweep, as measured (0.337); the cosmological direction is the favourable one. | 03 |
| Li's estimate is low by `κ A f` with `κ ≈ 3`, a factor of 8–76 in our collapse-first runs and growing with `A`. Their mechanism is right and their bound is safe; with `f ≈ 0.6` it moves to within ~1.3 of their own linear-response curve. | 03, 09 |
| The condition: collapse must start before the crossing. If it starts after, the pump stores the linear deposit and dumps it (`f ≈ 1`). Cosmological sweeps are deep in the collapse-first class. | 04 |
| The turbulent absorption does not fade with time: 2D fluid to `10⁷ ω_p⁻¹`, kinetic to `10⁶`. The kinetic run grows strong electron tails and still absorbs at the same rate. | 06 |
| Heating does not shut the absorption off. Kinetic, electrons heated 4.6×: effect `0 ± ~15%`. Fluid, plasma heated 6–35× as before recombination (Compton-balanced, two seeds): `f` rises by ~1/3. | 07 |
| Relativistic self-detuning: heating lowers `ω_p,eff` by `(5/4) ΔT/m_e c²`; once this exceeds the turbulent linewidth the plasma slides off its line, reducing `f` to 0.41, 0.15, 0.05 of the unheated value at shift/linewidth 2, 10, 50, as a quasi-static model predicts. Before recombination this matters for `z ≲ 10⁵`. | 07 |
| HHS's setup reproduced. Fixed resonance (their Fig. 2, `v_q/v_th = 3×10⁻²`, `10⁻³`): agrees qualitatively with Entity, which puts somewhat less energy into the `k ≠ 0` channels. Swept case (their Fig. 3, `v_q/v_th = 1`, `0.1`): their shutoff does not reproduce (Entity at `0.1`: `f = 0.34` at their `T0`, `0.71` with relativity reduced), and relativity, not dimension, dominates those runs. | 10 |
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
   measured `f`, a crude distortion budget is met at `ε ≈ 1.2e-10` (`z = 10⁶`) to `1.9e-12`
   (`z = 3×10³`). Two regimes differ:
   - `z ≳ 10⁵` (`m ≳ 6e-7 eV`): Compton cooling carries the heat away, and the thermostatted
     kinetic run supports steady absorption. Coulomb collisions, absent from all these
     simulations (and from HHS's and Li's), damp the waves by only ~1% of the turbulent
     linewidth; adding them leaves `f` unchanged within the scatter.
   - `z ≲ 10⁵` (`m ≲ 6e-7 eV`): the plasma heats during the crossing, and the heating-induced
     relativistic shift of the plasma frequency exceeds the turbulent linewidth, so the plasma
     detunes itself and `f` falls. A fluid model with this shift, validated against simulations
     at shift-to-linewidth ratios of 2–50, gives `ε` weaker than the linear bound by `1.7×` at
     `z = 10⁵`, `2.6×` at `3×10⁴`, `3.9×` at `10⁴`, `6.9×` at `3×10³` and `~10×` at the lowest
     mass of the FIRAS range, `10⁻⁹ eV`.
7. **An analytic understanding of `f`.**
   - The mean-field derivation (Li's closure) gives `f = (2+D)/(4+D)`; it generalizes to
     `f = 1 − p/2` for any linewidth scaling `|ζ| ∝ E^p`, so the linear line (`p = 0`)
     deposits everything and a line that narrows at weaker drive loses part of its wings.
   - A second 3D drive gives `p_3D = 0.69–0.72`, the same as 2D (0.709) and not Li's 3D
     closure (4/7). This is why the 3D slow-sweep limit equals the 2D one.
   - A single-valued frequency shift leaves `f` unchanged, but the plasma arrives quiet and
     the turbulence ignites only near the resonance. With the measured shift of the
     turbulent line (`+0.54|ζ|`) and ignition point (`∓0.55|ζ|`), the model gives 0.59 for
     the forward sweep (measured 0.57) and 0.34 for the reversed one (measured 0.337, both
     1D and 2D halve on reversal). The shift and the ignition point are measured, not yet
     derived.
   - 1D and relativistic self-detuning are the same failure: a frequency shift that
     exceeds the damping (14× in 1D).
8. **Tools.**
   - A driven Zakharov code with a swept drive (1D/2D/3D, GPU). It is validated against
     analytic growth rates and closes its energy budget to `10⁻⁴–10⁻⁹`.
   - A 2D electrostatic PIC code built for this problem: resonance-centred leapfrog drive,
     shape-compensated field solve chosen by a filter scan, and an electron thermostat that
     mimics Compton drag.
   - This repository: 87 runs, eleven notebooks that recompute every number, and an Entity build
     recipe for electromagnetic PIC follow-ups.

**Confirmation rather than new.**
- Li's fixed-resonance turbulent state: the shape of their Eq. 14, with amplitude 3.0–3.5×
  higher.
- The linewidth scaling `|ζ| ∝ E^{0.71}`.
- HHS's fixed-resonance results (their Fig. 2), reproduced qualitatively with Entity. Their
  swept-case shutoff (their Fig. 3) is not reproduced, at either drive; in their setup
  relativistic detuning dominates, a real effect that enters cosmology only at low redshift and
  much more weakly.

## What it rests on, and what is open

- **Extrapolation in drive strength** (notebook 08). The runs span `E_DP = 1e-6–3e-4`; the
  bounds need `2–8e-7`. `f` declines mildly towards weak drive. No single step is resolved,
  but a fit over all drives prefers the decline; extrapolated to the bounds it gives
  `f ≈ 0.54`, which moves `ε` by ~5%.
- **Extrapolation in `A`** (03, 05). It is tested to `A ≈ 35`, and the slow-sweep limit from
  fixed-detuning scans covers `A → ∞`. Cosmological `A` is `10²–10⁴`.
- **Statistics** (05). A single run scatters by 6–12% in `f`; differences below ~15% between
  single runs are not resolved. ES PIC runs are single-seed.
- **Before recombination** (07, 09). A proper distortion calculation (Green's function, FIRAS
  `μ` and `y`, helium recombination in the mass–redshift map) to turn the deposit into a bound.
  The low-mass weakening rests on a quasi-static model with relativistic self-detuning,
  validated against fluid simulations at shift/linewidth 2–50 (agreement within a few percent at
  2 and 10; the model is optimistic by ~25% at 50) but not in a kinetic, relativistic code at the
  cosmological ratio of drive to temperature. The heated fluid runs use a reduced heat capacity
  and lack the kinetic tails, which collisions would erase before recombination anyway.
- **The analytic model** (03). `f = 1 − p/2` with an ignition point reproduces both sweep
  directions, but two of its inputs are measured from the detuning scan, not derived: the
  upward shift of the turbulent line (the reactive part of the closure) and the ignition
  point (modulational growth against damping, sweep time and noise level). The reversed
  prediction is sensitive to these inputs (0.34–0.43). The 3D exponent rests on two drives
  from two different seeds, and the reversed sweeps are single runs at `A ≈ 5`.
- **Numerical settings** (01). Time step, grid spacing and box size move `f` by less than ~5%.

## How to read the notebooks

Start with `notebooks/00_overview.ipynb`: all checks, the headline figure, the run inventory.
Then go to the notebook of each class; `10_hhs_comparison` compares directly with HHS's setup.

Each notebook ends with a table comparing its recomputed values with those of our working
write-up, "the note" (`DPDM_SWEPT_RESONANCE.md`, not included here). The note's values are in
each notebook's `NOTE` dict. Where they differ, the notebook gives the reason; `00_overview`
collects all of these.
