# Summary: what a slow dark-photon resonance crossing deposits in a nonlinear plasma

> **Status (2026-12-29): work in progress, not for circulation.**
> - All planned runs are done, including the pre-recombination checks of heating, collisions and
>   relativistic self-detuning (G4–G6) and a direct comparison with HHS's own setup (notebook 10).
> - Two adversarial reviews (`review/REVIEW.md`, `review/REVIEW_2.md`) found one wrong constant
>   (`H0`), one analysis bug (the self-detuning solve), and several conclusions stronger than
>   their evidence. A third (`review/REVIEW_3.md`) checked the general bound `1/2 < f ≤ 1` and
>   the self-limited Lyman-α estimate of `sec_analytic_notes.tex`. This version applies all
>   their corrections; the main changes are listed in "Corrections after review" at the end.
> - An external review (`suggestions.md`, answered in `review/REVIEW_4.md`) fixed the
>   normalization of the rescaled FIRAS curves, the root finding of the self-detuning model and
>   the "lower limit" wording, and set one linewidth exponent (`p = 0.709`) throughout.
> - A plan for the paper is in "Paper plan", before the notebook guide.
> - Open: a proper spectral-distortion calculation (notebook 09 rescales the published linear
>   bounds), and the cause of HHS's swept result at `v_q/v_th = 0.1` (their Fig. 3), which we do
>   not reproduce; their fixed-resonance runs and their swept run at `v_q/v_th = 1` do.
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
| Simulations | 1D1V PIC at `T0 = 10⁻³ m_e c²`, fixed resonance and fast sweeps, strong drive (`v_q/v_th = 1e-3–1`) | 2D Zakharov at fixed resonance; one undriven 2D PIC collapse | Slow sweeps at weak drive (`E_DP = 1e-6–3e-4`): Zakharov in 1D, 2D, 3D, and 2D ES PIC |
| After saturation | Absorption shuts off once the deposit is about the electron thermal energy, `O(1–100) ε_th` | Absorption continues: a steady turbulent state in which the drive keeps feeding collapse, which dissipates the energy. HHS miss it because this channel is absent in 1D | Confirms Li: steady absorption in 2D and 3D with no fading over time. Completed 1D sweeps absorb as well, later in the sweep |
| Deposit per crossing | Capped near the thermal energy | `Q_Li = P_ss (1.5/ω̇)^{1/2}`: the steady power times the **linear** resonance time; by their own statement below linear response | `f Q_lin` with `f ≈ 0.56`, i.e. `κ A f ≈ 8–76` times `Q_Li`: the drive stays inside the wide turbulent line for `~A` linear resonance times |
| Lyman-α (`z = 2–6`; budget ~1 eV per baryon, comparable to the thermal energy) | No constraint | `ε ≲ 2.6e-12` at `m_A' ≈ (0.9–3.2)e-13 eV` | Li's bound is safe and conservative. The heat that accumulates in the electrons during the crossing detunes the plasma, which absorbs only until it has slid across its own line. The bound sits `≤ 25×` above their linear-response curve with the measured slide, `27–51×` with conservative corrections and `≤ 140×` for any linewidth exponent `p ≤ 1`, i.e. `34×`, `17–32×` and `≥ 6.2×` below their quoted bound |
| Pre-recombination spectral distortions (budget ~`10⁵` thermal energies) | Dead: the cap falls 3–4 orders of magnitude short (`ε` weakened ≥ 3000×) | Not discussed | Alive: `ε` weakened by `1.3×` for `m ≳ 3×10⁻⁶ eV`, `1.8–2.3×` at `6×10⁻⁷ eV` (`z = 10⁵`; Arias, McDermott & Witte, each at its own normalization), `4–5×` near `10⁻⁷ eV` (model only) and `≈ 5×` towards `10⁻⁸ eV` in a clipped-model estimate, as relativistic self-detuning sets in at low redshift; below `10⁻⁸ eV` the model does not apply |

In one line: HHS read field saturation as the end of absorption. Li showed that absorption goes
on, but counted it only over the linear resonance time. We measure it over the whole sweep and
find it close to the linear answer.

**Why this matters before recombination.** HHS's cap is set by how much heat the plasma can
hold. For `z ≳ 10⁵` Compton cooling removes the heat at least 100× faster than it arrives, so the
plasma never holds more than a fraction of its thermal energy. Our kinetic run held at fixed
electron energy absorbs steadily to `ω_p t = 10⁶`, though its thermostat rescales all velocities
and cools the bulk to `0.41 T0`, so it is not a Compton model. At lower redshift the plasma must
itself heat during the crossing, by `9–1700×` at `z = 3×10⁴–3×10³` before self-limitation, and
heating matters through one channel that we initially overlooked: a hotter plasma has a lower
plasma frequency, `ω_p,eff ≈ ω_p [1 − (5/4) T/m_e c²]`. While the temperature itself only
relabels the resonance redshift, its change during the crossing shifts the resonance by
`(5/4) ΔT/m_e c²`, which is tiny in absolute terms but must be compared with the turbulent
linewidth `|ζ| ~ 10⁻⁵ ω_p`. Since heating lowers `ω_p,eff` in the same direction as the
cosmological sweep, the plasma slides through its own line faster and limits its own heating
(notebook 07, G6). A quasi-static fluid model with this shift, tested against six heated sweeps
at heating `D = 0.5–7.3` and shift/linewidth `1.7–48` (model/run `0.99–1.26`), gives a bound on
`ε` weaker than the linear one by `1.3×` for `z ≳ 3×10⁵` and, at `z = 10⁵`, by `2.3×` for
McDermott & Witte and `1.8×` for Arias, each solved at its own normalization (`2.28` at our own
budget, where a heated sweep near the solved point gives `2.27`; notebook 09, I3). At
`z = 3×10⁴` the solution needs `D ≈ 15–70`, outside the tested range (`4.0–5.4×`, model only);
at `z = 10⁴` the shift also leaves the tested range, and only a clipped-model estimate (`≈ 5×`,
conditional on the model's response beyond its tested points) is quoted; below `10⁻⁸ eV`
(`z ≲ 6000`) recombination and helium ionization, absent from
the model, prevent any quantitative statement. Without the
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
before the linear deposit has built up. In the 2D and 3D sweeps of the collapse-first class the pump
stores at most 25% of `Q_lin` at its peak (the threshold that defines the class), and in the weakest
drives only 2% (notebooks 04 and 08), confirming that saturation occurs well before the crossing, as
HHS and Li et al. both describe.

**(ii) Once detuned, the plasma stops absorbing.** This is the central step of HHS, and it is
where the physics departs from their picture. The density perturbations do not move the
resonance away from the drive but rather broaden it: a turbulent plasma contains a distribution
of local plasma frequencies, so that it responds over a band of width `|ζ|` instead of at a single
frequency, and a drive slightly detuned from the unperturbed `ω_p` remains resonant with part of
the plasma. We measure this band directly by holding the drive at fixed detunings: a turbulent
2D plasma absorbs steadily from about `−0.5|ζ|` to `+1.5|ζ|` (notebook 03); in 3D only the
detunings at and above resonance have been held. Held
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
`f = Q_in/Q_lin ≈ 0.5–0.75` in 2D and 3D fluid sweeps across drives from `10⁻⁶` to `3×10⁻⁴`
and `0.45–0.64` in the kinetic simulation (single seed), with a 2D slow-sweep limit
`f_∞ = 0.56 ± 0.06` (notebooks 03 and 05). The cancellation is not exact because the turbulent
line narrows at weaker drive: for a linewidth `|ζ| ∝ E^p` a mean-field closure gives
`f = 1 − p/2 = 0.65`, close to but above the measured limit.

**(iv) The simulations of HHS capture the cosmological dynamics.** HHS present two sets of
simulations, and we reproduce their setup directly for both (notebook 10). Their fixed-resonance
runs (their Fig. 2, at `v_q/v_th = 3×10⁻²` and `10⁻³`) reproduce qualitatively with the
relativistic code Entity, which if anything puts somewhat less energy than HHS into the `k ≠ 0`
electron and ion channels. Their swept run at `v_q/v_th = 1` also reproduces qualitatively: read
numerically, their own figure shows the electrons ending at `0.09 m_e c²` (about 180 thermal
energies), and their statement that the electron energy "is not even changed by a factor of 2"
describes the change across the crossing, `+8%` in their run and `+8%` in Entity, which heats
about four times more in total. Their swept run at `v_q/v_th = 0.1` does not reproduce: the
codes agree to `ω_p t = 3000`, after which Entity climbs about 390-fold while HHS stay flat, and
neither code's behaviour there is explained. Relativity dominates the Entity runs (`f = 0.34` at
`T0 = 10⁻³` against `0.71` at `10⁻⁴ m_e c²`, single seeds), but not HHS's own: their electrons end
at `1.34 T0`, a shift 25 times below their sweep width. Dimension does not explain the difference
either: completed slow 1D fluid sweeps deposit `f = 0.65–0.99`, no less than 2D, although the 1D
deposit arrives later, 7–15 linewidths past the crossing (notebook 03, C2). What does not carry
over to cosmology is the reason HHS give for a lasting shutoff, undamped ion sound at
`T_e/T_i > 30`: before recombination electrons and ions exchange energy `7×10³–4×10⁴` times
during the deposit (at least 26 times for `z ≥ 10⁴` even with heating), so the plasma cannot
reach that state. Before recombination the relativistic mechanism enters only through heating,
at a strength set by the ratio of the heating-induced shift to `|ζ|`, which yields the
mass-dependent weakening given above rather than the suppression seen in their runs.

Together, these steps account for the difference between the cap of HHS and our result. The
`10⁻⁸` of the radiation energy that HHS identify as the maximum injection is roughly the thermal
energy of the electrons relative to the radiation, and would act as a ceiling only if the plasma
had to retain the absorbed energy or stopped absorbing once heated. Instead, the energy flows
through the plasma, from the waves into heat and, via Compton scattering, into the photons, so
that the total deposit is the absorbed power integrated over the time spent in the broadened
line, which is `f ≈ 0.6` of the linear deposit where heating is negligible. The `10⁻⁴` required by
FIRAS is therefore reached at a coupling `1.3×` larger than in the linear analysis at high mass,
`1.8–2.3×` at `z = 10⁵` and, in a clipped-model estimate, about `5×` towards `10⁻⁸ eV`, where
relativistic self-detuning reduces `f` (notebook 09, I3), rather than the factor of at least 3000
quoted by HHS.

### Which constraints this restores

The factor `f` rescales the deposited energy, so that a bound on the coupling weakens by
`f^{-1/2}` wherever the bound arises from the heating of a homogeneous, ionized plasma by a weak
and slowly swept drive and the deposit is linear in `ε²` at the bound. This covers the two cases
we have checked explicitly. For the pre-recombination FIRAS bounds of Arias et al.
(arXiv:1201.5902) and McDermott & Witte (arXiv:1911.05086), the weakening is `1.3×` between
`3×10⁻⁶` and `5×10⁻⁵ eV` and grows towards lower masses, to `2.3×` (McDermott & Witte) and `1.8×`
(Arias) at `6×10⁻⁷ eV`, each curve solved at its own normalization, and to about `5×` towards
`10⁻⁸ eV` in a clipped-model estimate, as relativistic self-detuning reduces `f` (notebook 09,
I3); below
`10⁻⁸ eV` the model does not apply. The Lyman-α bound of Li et al. at `z = 2–6` stays safe: their
deposit falls below ours by `κ A f`, but the electrons, which do not share their heat with the
ions within the crossing, detune the plasma until it has slid across its own line, about 2.3
linewidths. The bound then sits `≤ 25×` above their linear-response curve, `27–51×` with
conservative corrections and `≤ 140×` for any linewidth exponent `p ≤ 1`, i.e. 34, 17–32 and at
least 6.2 times below their quoted value (`sec_analytic_notes.tex`; the linewidth is extrapolated
about two decades below the weakest run, against half a decade for Li's own bound). While it is
tempting to conclude that every resonant-conversion bound survives up to this rescaling, several
classes lie outside what we have tested. Specifically, (i) bounds from the dark ages between
recombination and reionization, such as those from CMB anisotropies and 21-cm observations,
involve a plasma ionized at the `10⁻⁴` level, where electron–neutral collisions and the low
plasma frequency may modify the collapse dynamics, (ii) bounds from an inhomogeneous medium
involve several crossings per line of sight in regions of different density, and (iii) above
`~5×10⁻⁵ eV` the conversion probability at the bound approaches unity, so that the deposit is no
longer linear in `ε²`, and (iv) transverse electromagnetic sidebands, at wavelengths larger than
all our boxes, and magnetic fields (which split the pump line above `0.07–0.5 pG` comoving),
are absent from every simulation here.
We expect the mechanism identified here to operate in these cases as
well, but establishing this requires dedicated simulations, which we leave to future work.

## The answer

| Result | Notebook |
|---|---|
| A slow sweep deposits `f ≈ 0.5–0.75` of `Q_lin` in 2D and 3D fluid; the kinetic ES PIC gives `0.45–0.64` (single seed, each below its fluid twin). | 03, 05 |
| `f` depends on the adiabaticity `A = |ζ|/ω̇^{1/2}`. Its 2D slow-sweep limit is `f_∞ = 0.56 ± 0.06`, rebuilt from adiabatic holds (a state and box systematic of about `+0.05/−0.07`). The one 3D sweep (`0.61`) is transitional, and the 3D scan limit `0.53 ± 0.05` has no turbulent point below resonance. | 03, 05 |
| 1D completes late: the slow 1D sweeps deposit `f = 0.65–0.99` once run past `+9×10⁻³ ω_p`, most of it 7–15 linewidths after the crossing (the stored `0.10–0.25` were cut short). At fixed resonance the 1D nonlinearity is mostly a frequency shift (damping/linewidth 0.07, against 0.7–0.94 in 2D and 3D). | 03 |
| An analytic deposit: for any closure with `|ζ| ∝ E^p` the mean-field model gives `f = 1 − p/2`, i.e. 0.645 with the 2D `p = 0.709`, consistent with the measured 0.56 at 1.6σ. For any damping that does not decrease with amplitude, `1/2 < f ≤ 1` (`f = 1` only for constant damping, the Landau–Zener case). The 3D `p` (0.69–0.72) rests on two drives, so Li's `4/7` is not excluded. | 03, notes |
| Sweep direction matters only for `A ≲ 12`: reversed 2D sweeps give 0.337, 0.440, 0.556 at `A ≈ 5–20`, against forward 0.63–0.72, 0.540, 0.578. At cosmological `A ~ 2–3×10⁴` both directions give the same deposit. An ignition-point model reproduces this only qualitatively. | 03 |
| Li's estimate is low by `κ A f` with `κ ≈ 3`, a factor of 8–76 in our collapse-first runs and growing with `A`. Their mechanism is right and their bound is safe; with self-detuning by the accumulated heat it sits `≤ 25×` above their own linear-response curve (`27–51×` conservative, `≤ 140×` for any `p ≤ 1`), i.e. 6.2–34× below their quoted bound. | 03, 09, notes |
| The condition: collapse must start before the crossing. If it starts after, the pump stores the linear deposit and dumps it (`f ≈ 1`). The sweeps' ignition times separate the two classes; cosmological sweeps are deep in the collapse-first class. | 04 |
| The turbulent absorption does not fade with time: 2D fluid to `10⁷ ω_p⁻¹`, kinetic to `10⁶`. The kinetic run, held at fixed electron energy by a thermostat that rescales all velocities, grows strong tails over a cooled core and still absorbs at the same rate. | 06 |
| Heating does not shut the absorption off. Kinetic, electrons heated 4.6× (the bulk only 2×, `T_e/T_i = 4.4`): `+11% ± 16%`, a weak test (2σ-equivalent `−63%` to `+85%`). Fluid, plasma heated 6–35× as before recombination (Compton-balanced, two seeds): `f` rises by ~1/3. | 07 |
| Relativistic self-detuning: heating lowers `ω_p,eff` by `(5/4) ΔT/m_e c²`; once this exceeds the turbulent linewidth the plasma slides off its line, reducing `f` to 0.41, 0.15, 0.05 of the unheated value at shift/linewidth 2, 10, 50. A quasi-static model follows six such runs (model/run 0.99–1.26; 0.61–0.93 without wing points consistent with zero) and is untested beyond heating `D = 7.3`. Before recombination this matters for `z ≲ 10⁵`. | 07, 09 |
| HHS's setup. Fixed resonance (their Fig. 2): reproduced qualitatively, with Entity putting somewhat less energy into the `k ≠ 0` channels. Swept at `v_q/v_th = 1`: reproduced qualitatively (`+8%` across the crossing in both; Entity heats ~4× more). Swept at `0.1`: agreement to `ω_p t = 3000`, then a factor ~390, unexplained. Relativity dominates the Entity runs, not HHS's own. | 10 |
| Coulomb collisions at their pre-recombination strength (damping ~1% of the turbulent linewidth) do not change `f` beyond the run-to-run scatter; strong collisions only push it towards the linear value. | 07 |
| `f` holds below the line where the turbulence turns subsonic: `f ≈ 0.56` at `E_DP = 1e-6`, within 1.2–4.3× of the drives that set the bounds (`2.3–8.2×10⁻⁷` at `f_∞`). `f` follows the pump peak (`r = 0.86`); with it included, `f` shows no trend with drive (slope `0.001 ± 0.012`). | 08 |

## What is new

Before this work, HHS and Li et al. both simulated the plasma at fixed resonance (HHS also ran
one fast, strong-drive sweep in 1D) and turned the result into a deposit through an assumed
duration. Nobody had simulated what matters cosmologically: a weak drive swept slowly through
resonance, in two or three dimensions.

1. **First direct measurement of the swept deposit in a nonlinear plasma.**
   - `f ≈ 0.5–0.75` across 2D and 3D fluid, drives from `1e-6` to `3e-4`, and seven
     model-parameter variants; `0.45–0.64` in the kinetic ES PIC (single seed).
   - Its 2D slow-sweep limit `f_∞ = 0.56 ± 0.06` comes from adiabatic holds at fixed detuning
     and agrees with a real sweep at `A ≈ 35` (0.573). The single 3D sweep is consistent with it
     but transitional.
   - The physical picture: the turbulent line is wide and keeps absorbing while the drive is
     inside it, so the total approaches the linear answer although the plasma is strongly
     nonlinear at every instant.
2. **Li et al.'s bound is safe but conservative, by a computable factor.**
   - Their deposit is low by `κ A f`, with `κ = πE²/(√6 |ζ| P_ss) ≈ 3` fixed by the
     fixed-resonance run. That is 8–76 in our runs and grows with `A` (`2–3×10⁴` in cosmology).
   - With the self-detuning by the heat accumulated during the crossing (electrons only, since
     the heating is over long before electron–ion equilibration), the plasma absorbs only until
     its shift has carried it across its line, `c ≈ 2.3` linewidths in the `R = 30` runs. The
     electron heating per crossing then saturates at `ΔT_e = (4/5) c (|ζ|/ω_p) m_e c²`, and the
     bound sits `ε/ε_lin = (R_lin/c)^{1/p} ≤ 25` above their linear-response curve (notebook 09,
     on the core line profile: 22.0–22.3; 9× if ions shared the heat), with the 2D
     `p = 0.709` (0.70 gave `≤ 22`).
   - Conservative choices (`c = 1.9`, line narrowing with temperature, `p` from 0.65 to 0.75)
     give `27–51×`. Since `p ≤ 1` for any damping that does not decrease with amplitude, the
     weakening is at most `~140×`. Li's quoted bound (`860 ε_lin`) thus stays conservative by a
     factor 6.2–34.
   - The linewidth is needed only at the bound's own drive (`≈ 1e-8`, two decades below the
     weakest run, both normalization and profile from 2D). The estimate assumes isotropic
     electrons (heating along the pump alone would raise the weakening by 2.3) and an unchanged
     line shape as `T_e/T_i → 2`.
   - The only route by which their bound could be unsafe, a fading of the turbulent absorption
     over the long time before the crossing, is closed. There is no fading to `10⁷ ω_p⁻¹` (2D
     fluid) or `10⁶` (kinetic).
3. **A regime condition that reconciles the earlier pictures.**
   - `f ≈ 0.6` requires the collapse to start before the crossing; otherwise the pump stores
     the linear deposit and dumps it (`f ≈ 1`).
   - The sweeps' own ignition times separate the two classes. Cosmological sweeps are deep in
     the collapse-first class.
   - 1D completes late rather than failing: slow 1D sweeps deposit `0.65–0.99` once followed to
     `+9×10⁻³ ω_p`, most of it 7–15 linewidths after the crossing, through an absorption band the
     2D runs do not have.
4. **Kinetic and heating robustness.**
   - The kinetic plasma grows the strong electron tails behind HHS's shutoff (0.35% of electrons
     carry 57% of the electron energy) and keeps absorbing at an undiminished rate to
     `ω_p t = 10⁶`, with a thermostat that rescales all velocities (not a Compton model).
   - Electrons heated 4.6× during a crossing (bulk 2×, `T_e/T_i = 4.4`) change `f` by
     `+11% ± 16%`; with a scatter from three fluid seeds this bounds the effect only weakly
     (2σ-equivalent `−63%` to `+85%`). All 11 PIC runs use one seed and one resolution.
   - Compton drag is negligible at every redshift; Compton coupling holds `T_e` for
     `z ≳ 10⁵`, and below that the question reduces to heating.
5. **The weak-drive extrapolation survives a regime change.**
   - Towards the drives of the bounds the collapse turns from supersonic to subsonic near
     `E_DP ≈ 5e-6`.
   - At `3e-6` (at the line) and `1e-6` (below it), `f = 0.578` and `0.563`.
   - The apparent decline `f ∝ E^{0.044}` is a mix of regimes: with the pump peak included the slope
     is `0.001 ± 0.012`. One run each at `3e-5`, `3e-6`, `1e-6` (none at `1e-5`) supports a constant
     `f`, and the `E^{0.044}` trend is disfavoured at 1.8–3.3σ, not excluded; the cosmological
     corner (`E_DP ≲ 10⁻⁶`, `A ≫ 20`) has no run.
6. **A pre-recombination constraint region reopens, in part.** HHS's argument made the resonant
   spectral-distortion constraints look dead, and our own earlier work agreed. With the
   measured `f`, a crude distortion budget is met at `ε ≈ 1.2e-10` at `z = 10⁶`. Two regimes
   differ:
   - `z ≳ 10⁵` (`m ≳ 6e-7 eV`): Compton cooling carries the heat away; the held kinetic run
     absorbs steadily in a collisionless plasma with tails, though its thermostat is not a
     Compton model. Coulomb collisions, absent from all these
     simulations (and from HHS's and Li's), damp the waves by only ~1% of the turbulent
     linewidth; adding them leaves `f` unchanged within the scatter.
   - `z ≲ 10⁵` (`m ≲ 6e-7 eV`): the plasma heats during the crossing, and the heating-induced
     relativistic shift of the plasma frequency exceeds the turbulent linewidth, so the plasma
     detunes itself and `f` falls. A fluid model with this shift, tested at heating `D ≤ 7.3`
     and shift/linewidth `≤ 48`, gives `ε` weaker than the linear bound by `1.8–2.3×` at
     `z = 10⁵` (Arias, McDermott & Witte, each at its own normalization; a heated run near that
     point: `2.27`), `4.0–5.4×` at `3×10⁴` (model only), and a clipped-model estimate of `≈ 5×`
     at `10⁴`, conditional on the model's response beyond its tested range. Below `10⁻⁸ eV`
     (`z ≲ 6000`) recombination and helium ionization, absent from
     the model, leave the weakening unknown.
7. **An analytic understanding of `f`.**
   - The mean-field derivation (Li's closure) gives `f = (2+D)/(4+D)`; it generalizes to
     `f = 1 − p/2` for any linewidth scaling `|ζ| ∝ E^p`, so the linear line (`p = 0`)
     deposits everything and a line that narrows at weaker drive loses part of its wings.
     With the 2D `p = 0.709` it gives 0.645, above the measured 0.56 (1.6σ).
   - A general bound: for any damping that does not decrease with the pump amplitude, the
     adiabatic mean-field deposit is `f = 1 − (2/π) ∫ p(θ) sin²θ dθ`, a wing-weighted average of
     the local linewidth exponent, so that `1/2 < f ≤ 1`. It fails only through a quiet approach
     (late ignition, fast sweep), energy stored and released after the crossing, or a shift set
     by accumulated heat or folding the response, and the simulations exhibit each case.
   - A second 3D drive gives `p_3D = 0.69–0.72`, but from two drives only; the same pair in 2D
     gives 0.63 or 0.86 depending on the box, so Li's 3D `4/7` is not excluded.
   - A single-valued frequency shift leaves `f` unchanged. The sweep direction matters only
     for `A ≲ 12` (reversed 2D: 0.337, 0.440, 0.556 at `A ≈ 5–20`); an ignition-point model
     reproduces this trend only qualitatively, and off resonance the closure overestimates the
     damping by factors of 2–4.5.
8. **Tools.**
   - A driven Zakharov code with a swept drive (1D/2D/3D, GPU). It is validated against
     analytic growth rates and closes its energy budget to a median `5.5×10⁻⁴` of `Q_in`
     (`~10⁻⁵` in 1D, `6×10⁻⁵–6×10⁻⁴` in 2D, `2×10⁻³` in 3D).
   - A 2D electrostatic PIC code built for this problem: resonance-centred leapfrog drive,
     shape-compensated field solve chosen by a filter scan, and an electron thermostat that
     rescales all velocities to a fixed energy (a stand-in for Compton cooling).
   - This repository: 87 runs, eleven notebooks that recompute every number, and an Entity build
     recipe for electromagnetic PIC follow-ups.

**Confirmation rather than new.**
- Li's fixed-resonance turbulent state: the shape of their Eq. 14, with amplitude 3.0–3.5×
  higher.
- The linewidth scaling `|ζ| ∝ E^{0.71}`.
- HHS's fixed-resonance results (their Fig. 2) and their swept run at `v_q/v_th = 1`,
  reproduced qualitatively with Entity. Their swept run at `0.1` is not reproduced (a factor
  ~390 after `ω_p t = 3000`, unexplained).

## What it rests on, and what is open

- **Extrapolation in drive strength** (notebook 08). The runs span `E_DP = 1e-6–3e-4`; the bounds
  need `2.3–8.2e-7`. With the pump peak included, `f` shows no trend with drive; the earlier
  `E^{0.044}` decline (`f ≈ 0.54` at the bounds) mixed regimes. The weak drives have one run each,
  and every sweep starts abruptly from zero field. Notebook 08 now shows `f` against the pump peak
  and the slow class against drive; the bounds use `f_∞`.
- **Extrapolation in `A`** (03, 05). It is tested to `A ≈ 35`, and the slow-sweep limit from
  adiabatic holds covers `A → ∞` in 2D at one drive. Cosmological `A` is `2–3×10⁴`.
- **Statistics** (05). A single run scatters by 6–12% in `f`; differences below ~15% between
  single runs are not resolved. All 11 ES PIC runs use seed 0, one particle count, grid and box;
  kinetic error bars are the fluid-seed scatter.
- **Before recombination** (07, 09). A proper distortion calculation (Green's function, FIRAS
  `μ` and `y`, helium recombination in the mass–redshift map) to turn the deposit into a bound.
  The low-mass weakening rests on a quasi-static model with relativistic self-detuning,
  tested against six heated fluid sweeps at `D = 0.5–7.3` and shift/linewidth 1.7–48
  (model/run 0.99–1.26, above 1 at five of six, so the weakening is if anything understated),
  untested at `D > 7.3` where the solutions for `z ≤ 3×10⁴` lie, and never in a kinetic,
  relativistic code at the cosmological ratio of drive to temperature. Below `10⁻⁸ eV` the
  model omits recombination and helium ionization. The heated fluid runs use a reduced heat capacity
  and lack the kinetic tails, which collisions would erase before recombination anyway.
- **The analytic model** (03, `sec_analytic_notes.tex`). `f = 1 − p/2` is exact for a power-law
  closure and `1/2 < f ≤ 1` for any non-decreasing damping, but both assume a closure in `W`
  alone, which overestimates the off-resonance damping of the 2D scan by 2–4.5×. Why the 2D
  limit sits below 0.645, and what sets the late 1D absorption band, are open. The 3D exponent
  rests on two drives from two different seeds.
- **Lyman-α** (09, `sec_analytic_notes.tex`). The slide `c` is measured at `R = 30` and
  `A_eff ≈ 3`, against `R ≈ 1.2×10³` and `A_eff ≈ 125` at the bound; the linewidth and line profile
  are 2D and extrapolated two decades in drive; isotropic electron heating and an unchanged line
  shape at `T_e/T_i ≈ 2` are assumed. The `p ≤ 1` cap (`≤ 140×`) removes the dependence on the
  exponent but not on the normalization.
- **Three dimensions** (03). One 3D sweep, in the transitional class, and a 3D scan with no
  turbulent point below resonance: that `f_∞` is the same in 2D and 3D is not established.
- **Missing physics.** Transverse electromagnetic sidebands (wavelengths 15–410 times our
  largest box) and magnetic fields (the pump line splits once the field exceeds
  `0.07–0.5 pG` comoving; not simulated).
- **Numerical settings** (01). Time step, grid spacing and box size move `f` by less than ~5%.

## Corrections after review

Two adversarial reviews (`review/REVIEW.md`, 2026-12-24; `review/REVIEW_2.md`, 2026-12-25/26,
with verification runs) changed the following.
- `H0` in `prerecomb_estimates.py` was too small by 1.52; dependent numbers moved by up to ~35%.
- The self-detuning solve fed the model the heating at fixed deposit rather than at the bound,
  low by `(F/F0)²`. Corrected, the weakening at `z = 10⁵` is 2.2 (confirmed by a run), and below
  `z ≈ 3×10⁴` the model leaves its tested range.
- The 1D sweeps were cut short while still absorbing; completed, they deposit 0.65–0.99, so
  "1D fails" and the dimension argument against HHS are withdrawn.
- The sweep-direction effect is a finite-`A` effect, gone by `A ≈ 20`; the earlier quantitative
  agreement of the ignition model used ignition points read off beat values of the scan.
- The quiet points of the detuning scan are a linear beat, not a steady state; the slow-sweep
  limit, rebuilt from adiabatic holds, is `0.56 ± 0.06`.
- Lyman-α: self-detuning by the accumulated heat is large; the bound sits ~20× above Li's
  linear curve, not 1.3×.
- Third review (`review/REVIEW_3.md`, 2026-12-29) of the general bound and the self-limited
  Lyman-α estimate: the proof holds. The bound is strict (`f > 1/2`), accumulated heating breaks
  it through history rather than folding, and the gap from 0.645 is only 1.6σ. In the estimate,
  one exponent is now used throughout (`≤ 22`, not 21.6), the narrowing is 1.21 at the real
  budget, the conservative value is 48, the `p ≤ 1` cap (`≤ 130`) is added, and the
  extrapolation is two decades, not 3.4 (with `p = 0.709`, below: 25, 51 and 140).
- External review (`suggestions.md`, 2026-12-29; `review/REVIEW_4.md`): the self-detuning
  solve is now done at each FIRAS curve's own `ε_lin` (`an.self_detuned_bound`), not at our
  budget, which at `z = 10⁵` gives 2.3 for McDermott & Witte and 1.8 for Arias instead of 2.2
  for both. `F_lower` is renamed `F_clip`, a clipped-model estimate: the model's `f` can rise
  with heating, so it is not a lower limit. The quasi-static model brackets and refines every
  temperature root (a narrow branch near `θ = 1` was under-resolved). One linewidth exponent,
  the 2D fit `p = 0.709`, is used everywhere, including the Lyman-α estimate (`≤ 22` → `≤ 25`).
- HHS's swept run at `v_q/v_th = 1` is reproduced; only the one at 0.1 is not.
- Kinetic statements are single-seed and the thermostat is not a Compton model.

## Paper plan

Main claim: nonlinearity does not prevent resonant absorption. A slowly swept plasma still
absorbs an order-one fraction of the Landau–Zener energy, `1/2 < f ≤ 1` in the adiabatic limit
and `f ≈ 0.56` measured, so that resonant dark-photon bounds survive up to a modest,
computable rescaling. Runs marked "needed" are planned, not done. GPU-h are single A100s on the
shared queue. Parameters, reference runs and open choices for every run are in
`next_runs/RUN_PLAN.md`.

1. **Introduction.**
   - Resonant conversion and the linear Landau–Zener deposit; the bounds at stake (FIRAS before
     recombination, Lyman-α at `z = 2–6`).
   - HHS: saturation caps the deposit, all resonant bounds die. Li et al.: absorption continues,
     but counted over the linear resonance time.
   - This work: the deposit over the whole sweep, analytically and in simulations.
2. **Analytic deposit.**
   - Landau–Zener insensitivity: a slow sweep of a damped linear oscillator deposits `Q_lin`
     whatever the damping, because a broader line absorbs less power for longer.
   - Mean-field model of the driven Zakharov pump; `f = 1 − p/2` for a power-law closure,
     recovering Li's `(2+D)/(4+D)`.
   - General bound `1/2 < f ≤ 1` for any non-decreasing damping, with
     `f = 1 − (2/π) ∫ p(θ) sin²θ dθ`; a single-valued shift leaves `f` unchanged.
   - The three ways the bound fails: quiet approach, storage and release, history-dependent or
     folding shift. Each becomes a test in Sec. 3 or 4.
3. **Simulations as tests.**
   - Fixed resonance: Li's turbulent state, `|ζ| ∝ E^p` with `p_2D = 0.709`, damping against
     shift (1D 0.07, 2D/3D 0.7–0.94).
   - Swept 2D: `f_∞ = 0.56 ± 0.06` from adiabatic holds, against a real sweep at `A ≈ 35`
     (0.573); dependence on `A`; drive dependence down to `E_DP = 1e-6`.
   - 3D: one transitional sweep (0.61) and `p_3D` from two drives. **Needed (B, ~57
     GPU-h):** six 3D holds and two long hot runs; optional: one 3D sweep at `ω̇ = 3e-9`
     (`A ≈ 8.5`) and a third 3D drive.
   - Failure modes observed: reversed sweeps at `A ≲ 12` (quiet approach), crossing-first
     sweeps with `f ≈ 1` (storage), 1D with no collapse sink completing late (0.65–0.99).
   - Kinetic ES PIC: 0.45–0.64 and no fading to `10⁶ ω_p⁻¹`. The 4.9% energy residual of `P1`
     is slow numerical heating (`1.2e-7 W* ω_p`), not lost absorption; the accounting now
     closes to `4e-4` (E0, job 64160186) and `Q_in`, hence `f`, is unchanged. **Needed (E, ~65
     GPU-h):** seeds of `P1` and `H3`; a single PIC run scatters strongly (two repeats of a
     small test box gave 0.58 and 0.85); optional: a convergence test (+38).
   - **Needed (A, ~30 GPU-h):** seeds at `A ≈ 35` and a gradual switch-on of the drive, to make
     `f_∞` a sweep measurement rather than a hold reconstruction.
4. **Heating and self-detuning.**
   - Relativistic shift `ω_p,eff = ω_p [1 − (5/4) T_e/m_e c²]` moves the detuning along the
     sweep; `f(R)` from the line profile, tested in twelve accumulated-heat runs (`R ≤ 30`).
   - Compton-balanced regime before recombination: quasi-static model, tested to `D = 7.3`.
     **Needed (D, ~29 GPU-h):** heated runs at `D ≈ 15` and 68 for `z ≤ 3×10⁴`
     (Arias, McDermott & Witte).
   - Self-limited regime at Lyman-α: the slide `c` and the saturated heating per crossing.
     **Needed (L1, 21–41 GPU-h):** accumulated-heat runs in which the heating alone drives the
     plasma across its line (`R → ∞`), at `A_eff = 10`, 30 and possibly 100, to measure `c`.
     **Optional (L2, ~120 GPU-h):** fixed-resonance runs at
     `E_DP = 1e-6` and `3e-7` to shorten the linewidth extrapolation.
   - Heating without shift (`f` up by ~1/3) and collisions (no effect at their strength).
5. **Constraints.**
   - FIRAS: `ε` weakened by `1.3×` at high mass, `1.8–2.3×` at `z = 10⁵` (each curve at its own
     normalization), `≈ 5×` towards `10⁻⁸ eV` as a clipped-model estimate; nothing claimed
     below. Against HHS's `≥ 3000×`.
   - Lyman-α: `≤ 25×` above the linear curve, `27–51×` conservative, `≤ 140×` for any `p ≤ 1`;
     Li's bound is safe by 6.2–34×.
   - Two tiers throughout: a conservative bound (lowest `f`, steepest `p`, electrons only) and a
     central estimate. A proper distortion calculation (Green's function, `μ` and `y`) replaces
     the rescaling of published linear bounds.
6. **Comparison with HHS and Li et al.**
   - HHS's setup with Entity: Fig. 2 and the `v_q/v_th = 1` sweep reproduced; why saturation is
     not shutoff; the ion-sound shutoff needs `T_e/T_i > 30`, which collisions prevent before
     recombination. The `0.1` sweep discrepancy stated as open.
   - Li et al.: right mechanism, deposit low by `κ A f` (8–76 in our runs, growing with `A`).
7. **Limitations.**
   - Transverse electromagnetic sidebands (wavelengths beyond all boxes); magnetic fields above
     `0.07–0.5 pG` comoving (Landau–Zener applied line by line); inhomogeneity and multiple
     crossings; the dark ages at `10⁻⁴` ionization; masses below `10⁻⁸ eV`; masses above
     `~5×10⁻⁵ eV`, where the conversion is no longer linear in `ε²`.
8. **Conclusions.** The order-one absorption, the restored bounds, and the tests that would
   change them.
- **Appendices.** Numerical convergence (time step, grid, box: `< 5%`); energy budget (median
  `5.5×10⁻⁴`); the ES PIC code and the Entity setup; the proof of the bound in full.
- **Run budget** (`next_runs/RUN_PLAN.md`). Recommended minimum: L1, B (holds and long runs),
  D and E (seeds; the energy accounting E0 is done), 174–194 GPU-h (44–49 node-hours); with A
  and C (C: weak drive `3e-6` and `1e-5` at `A ≈ 12`, ~50 GPU-h), 254–274 GPU-h.

## How to read the notebooks

Start with `notebooks/00_overview.ipynb`: all checks, the headline figure, the run inventory.
Then go to the notebook of each class; `10_hhs_comparison` compares directly with HHS's setup.

Each notebook ends with a table comparing its recomputed values with those of our working
write-up, "the note" (`DPDM_SWEPT_RESONANCE.md`, not included here). The note's values are in
each notebook's `NOTE` dict. Where they differ, the notebook gives the reason; `00_overview`
collects all of these.
