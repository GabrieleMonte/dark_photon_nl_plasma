> Historical assessment of commit `791afea`; several findings were corrected in `99e5f3b`. Read [the context guide](../../README.md) before interpreting these as current defects.

# Technical assessment of the updated scientific pipeline

Companion to [REVIEW.md](../../../../data/EXTERNAL_ARTIFACTS.md). Source links refer to the pinned current snapshot, not a moving checkout. Unchanged code is assessed together with the [previous detailed implementation review](../../../../data/EXTERNAL_ARTIFACTS.md); this document states which conclusions carry forward and which change.

## 1. Equations, units and what the diagnostic measures

The [Zakharov implementation](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/zakharov.py) uses initial Debye lengths, initial inverse plasma frequency, μ = me/mi and W* = n0 Te0/2. Its fast field has longitudinal finite-k projection, mean-mode forcing, Langmuir dispersion and a prescribed high-k sink. Its density response contains acoustic propagation, ponderomotive forcing and specified acoustic damping. Schematically,

\[
\dot{\widehat{\mathbf E}}=-\tfrac{3i}{2}k^2\widehat{\mathbf E}
-\tfrac i2\mathcal P_L\widehat{\nu\mathbf E}
-\tfrac{iE_{DP}}2e^{-i\phi}\mathbf e_x\delta_{k0}-\Gamma_k\widehat{\mathbf E},
\]
\[
\dot\nu=u,\quad \dot u=-2\nu_s\omega_su-\mu\beta^2k^2\nu
-\tfrac\mu4k^2\widehat{|\mathbf E|^2},\qquad \beta^2=1+3T_i/T_e.
\]

The integrated chirp has the required half in its quadratic phase. Integrating-factor RK4 advances the field; Fourier normalization, longitudinal projection and componentwise two-thirds filtering are consistent with the stated model. Our earlier independent ODE and exact finite-crossing checks remain applicable because this source is unchanged. They test implementation of these equations, not the physical adequacy of the closure through collapse.

The source-work diagnostic satisfies

\[
P_{in}=E_{DP}\,\mathrm{Im}(E_{0x}^*e^{-i\phi}),\quad
P_{loss}=2\sum_k\Gamma_k|\widehat E_k|^2,\quad
\dot W=P_{in}-P_{loss}.
\]

Powers are accumulated at every timestep, not reconstructed from sparse diagnostics. Thus our campaign's sparse-output aliasing concern is not an explanation of Gab's headline work integral. The discrete accumulated-work rule is trapezoidal and has a different formal order from the field step. Positive and negative work are retained.

This is a wave-action/leading Langmuir-energy ledger. It is not a complete microscopic heat, acoustic Hamiltonian, entropy or species-partition ledger. A high fraction reaching a chosen wave sink establishes dissipation in that model; it does not independently prove the electron/photon energy deposited in a cosmological observable.

The previous model-validity concern also remains: small density RMS does not bound pointwise cavities. A saved fixed-run sample reached a 34% perturbation despite RMS ≈ 0.014. This exceeds our campaign's conservative 10% perturbative gate, although its density remains positive. That observation cannot be transferred to every unsaved state or to ZA40, and it does not automatically invalidate Gab's broader model domain. It explains why a campaign history stopped at 10% and a continued production history are not equivalent validity claims.

## 2. Heated fluid and kinetic implementations

[HeatedZakharov](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/zakharov.py) retains initial-temperature units and evolves θ = T/T0. Dispersion, cutoff and acoustic coefficients respond to θ; optional collisional damping scales as θ^(-3/2). The relativistic frequency-shift term has the sign that makes heating accelerate a forward crossing. The implemented balance is

\[
C\dot\theta=P_{loss}-C\nu_r(\theta-1).
\]

The wave update is followed by an Euler temperature update with coefficient refresh at a relative θ tolerance. Our independent coupled-ODE test previously confirmed first-order convergence. That fact is unchanged. The new heated production runs use the same mechanism, at reduced heat capacities chosen to make a tractable dimensionless experiment. They add useful physical-model coverage; they are not a new production timestep/coefficient-refresh convergence study. Fixed Ti/Te, prescribed thermalization and Maxwellian shift coefficients remain assumptions.

The [electrostatic PIC code](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/espic.py) evolves mean Ampere response separately from finite-k Poisson fields, with particle push, deposition/gather, filtering and a centered kinetic-energy diagnostic. The pre-existing short linear/drive controls remain relevant. There are no new kinetic production runs or convergence ensembles in these three commits.

For a filtered Poisson multiplier Fk, the ordinary field diagnostic scales as Fk² |ρk|²/k², whereas the interaction metric ρ*φ scales as Fk |ρk|²/k². Neither merely noting this distinction nor replacing one expression proves the exact discrete particle work identity. The observed P1 residual of about 4.9% remains a reason to qualify kinetic precision, not a measured 4.9% bias that should be subtracted from f. That warning is independent of the accuracy of the current Hubble conversion.

The thermostat rescales electron velocities around their mean. It preserves the coherent motion while constraining a random second moment; it does not enforce a Maxwellian core, Coulomb exchange or Compton diffusion. The long thermostatted distribution has a cold core and energetic tails. New wording acknowledges this. Sustained absorption in that experiment is useful evidence against a rapid generic shutdown; it is not a direct high-redshift Compton-cooled kinetic experiment.

Entity's problem generator, inputs and build recipe are unchanged. The updated HHS comparison changes extraction and interpretation of archived outputs. A reproducible upstream build pin is not a per-output executable hash. Temperature-pair comparisons also change physical timestep through fixed CFL; species degrees of freedom and particle loading matter. The unavailable original SHARP implementation prevents assigning a specific HHS code error.

## 3. New data handling and completion checks

New routines in [analysis.py](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/analysis.py) expose extended 1D runs, continued/reversed 2D runs, adiabatic holds and long fixed-detuning runs. The verification index deliberately points to copies of review products. SHA checks establish copy identity; they must not be counted as replication.

Our raw reconstruction verifies all 13 indexed crossing series, using rates stored in headers/settings rather than rounded filenames. In the five rerun 1D cases with matching production settings, comparison at **identical archived times** gives a maximum difference of 3.18e-9 in f, consistent with production text export. Interpolating dissimilar output cadences, especially outside their common initial interval, would give a misleadingly larger discrepancy. Both continued 2D cases have consistent rate, dt, seed, grid, box and crossing time. Their first new diagnostic is 20 time units after the last old one; the tiny work increments are consistent with an ordinary output gap, not a hidden normalization jump.

All 51 distinct added time-series products have finite numerical arrays and strictly increasing time. One unheated control intentionally stores infinite heat capacity as a scalar parameter; that is not a non-finite trajectory. The maximum absolute reported final wave-budget residual among these products is 9.18e-4 of input. That does not erase the larger residuals in some unchanged older tables or certify each timestep's error.

At the extended 1D endpoints the final detuning interval of width 1e-3 contributes at most about 0.00262 Qlin in the slow forward cases and 9.6e-5 in the reversed case. At the slowest new reversed 2D endpoint it contributes 0.00458 Qlin. These support practical endpoint completion in the sampled windows; they are not proofs of zero response at arbitrarily remote detuning. The striking 1D dt/seed variation requires an ensemble convergence question, not just an endpoint budget check.

Two implementation details deserve routine repair before general reuse of the loader: `_splice_production` uses NumPy's default absolute tolerance for tiny physical parameters and does not itself compare dt or seed; the new loaders chiefly test Q_in finiteness rather than every series and time ordering. Our stricter checks find no mismatch in the current files. These are validation gaps in the interface, not discovered corruption of the supplied data.

## 4. Stationarity, statistics and analytical interpretation

The original quiet-detuning scan's late-half power can be reproduced by the exact coherent response

\[
\overline P=E_{DP}^2\frac{\cos(\Delta T/2)-\cos(\Delta T)}{\Delta^2T}.
\]

It can be nonzero with no irreversible dissipation. Gab's recognition of this materially improves the analysis. The new holds ramp to a detuning, remove an ignition/settling interval and average the remaining power. This is much closer to the requested continuation test, though it remains a finite collection of prepared histories.

The hold-profile area is reconstructed from negative ignited holds, an assumed sharp onset at x = -0.685, the long resonant run, two long positive-detuning runs and the older outer scan points. The threshold's power/error is copied from the nearest ignited hold. Those two errors are correlated; including that covariance changes the total error from 0.0546969 to 0.0546977, negligible here. The important uncertainties are the shape, long-lived states, box dependence and noisy wings, not this bookkeeping detail.

Our independently measured last-quarter changes and the L = 512/1024 onset contrast substantiate the state/box qualifications in the second internal review. A final sideband-energy threshold only labels excitation; it is not a stationarity criterion. For example, a residual sideband population can coexist with mean power consistent with zero. Use power trends, actual sink transfer and longer holds when making a stationary-response claim.

The area identity f = 1 - p/2 remains correct for its stated stationary single-valued power-law closure. A folded or unstable branch, history-dependent shift, finite ignition delay, altered damping law or accumulated heating can violate its applicability without contradicting the algebra. The updated [analytic note](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/sec_analytic_notes.tex) now says the old forward/reverse agreement was coincidental and identifies the late 1D band and 3D asymptote as open. This is a substantial conceptual correction.

The revised weak-drive notebook controls for peak coherent storage when examining a slope versus drive. The former trend was confounded by regime. A consistent coefficient near zero after that control is not evidence that physical f is drive-independent across all untested amplitudes and noise prescriptions. The combinations A ≥ 20 at the weakest drive, slow 3D and converged weak kinetic evolution remain absent. Formal fit errors, block errors, between-fluid-seed scatter and physical-model uncertainty should be reported separately.

## 5. The constraint mapping and current residual findings

The [cosmology module](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/prerecomb_estimates.py) implements the internally consistent local dictionary

\[
E_{DP}^2=\frac{2\epsilon^2\rho_{DM}}{n_eT_e},\qquad
\dot\omega=\frac{3H}{2\omega_p},\qquad
Q_{lin}W_* = \frac{\pi\epsilon^2\omega_p}{3H}\rho_{DM}.
\]

The corrected H0 is 2.1842992e-18 s^-1; direct conversion gives approximately 2.18428524e-18. The source tables do not change. The f = 1 scalar-budget curve now differs from the supplied McDermott–Witte curve by ratios 0.82–1.03 and from Arias by 1.59–2.14 over the notebook's selected redshifts. Agreement in scale is useful, but is not validation of an observational likelihood or identical energy-injection history.

### A. Normalization of a nonlinear correction

Let k = εlin,published / εlin,budget. In the same local approximation the corresponding energy budget scales as k². Since linewidth ∝ E^p, the reference quantities must change as D0 → D0 k^(2-p) and ζ0 → ζ0 k^p **before** solving for F. Notebook 09 still multiplies both literature curves by a shared F. The diagnostic at z = 1e5 gives 2.230 for McDermott–Witte and 1.734 for Arias, compared with the shared 2.170. See [anchor evidence](../evidence/bound_anchor_sensitivity.json).

The exponent in the helper is derived from its fitted p ≈ 0.709, while the cosmology module uses 0.70. This small convention mismatch is worth unifying, but cannot explain the 20% anchor effect. A proper visibility/history calculation can differ from even the re-anchored scalar model; our diagnostic does not repair that missing calculation.

### B. Profile shape and numerical resolution

The unheated absolute coefficient now comes from the holds, while the heated response uses the older clipped scan. A common multiplicative rescaling of both its profile and its reference normalization cancels from the response ratio; changing the shape does not. With default fine quadrature, removing uncertain wings changes R at (D, shift) = (7.3, 25) from 0.09411 to 0.05672 and at (7.3, 48) from 0.06763 to 0.03273. A jump-preserving hold profile gives 0.07982 and 0.05689. These alternatives change both the preparation model and, in the hold case, its reference normalization; they are sensitivity scenarios requiring recalibration, not replacements adopted as truth. See [refined profile calculation](../evidence/profile_sensitivity_refined.json).

Our exploratory coarse-grid monotonicity violations mostly disappear under refinement. They must **not** be reported as verified physical non-monotonicity. At D = 0.1, shift = 25, however, f changes from 0.04491 on the notebook grid to 0.05633 on the default grid and 0.05912 with four times as many temperature samples. Narrow roots near θ = 1 can therefore be under-resolved by a globally logarithmic grid. This point is outside the six calibration cases and is not a demonstration that a plotted cosmological row is wrong. The notebook's own root-grid comparison changes F by as much as 2.5% at its sampled redshifts. Refinement should follow the actual intended parameter path, including branch selection. See [grid evidence](../evidence/monotonicity_refinement.json).

### C. Meaning of the clipped “lower limit”

`self_detuned_factor` clips D and σD to the largest calibrated values when it computes F_lower. The docstring appeals to global monotonic suppression. But for negligible shift the model itself has enhanced absorption as heating rises. With valid positive inputs D0 = 20, ζ0 = 1e-3, θ0 = 1e-12, the default fine-grid API returns **F = 1.10880 and F_lower = 1.13132**. Thus the unconditional “lower” guarantee is false even within the implemented mathematical model. This is a deliberately chosen API counterexample, **not a cosmological case in the notebook**. All five cosmological rows tested here have F_lower ≤ F.

Even if ordering is proved along a chosen cosmological path, the physical lower-bound claim additionally needs a justified bound on the real response outside calibration. Agreement at six sparse points, usually with the model overestimating absorption, supplies no such theorem. Use a conditional model label until the comparison domain and extrapolation are justified. [Counterexample](../evidence/clipping_api_counterexample.json).

### D. Lyman-alpha thermal sensitivity

The updated notebook includes accumulated relativistic shift and distinguishes electrons-only from shared heat. Its closed-form integral assumes a profile with fixed temperature-dependent coefficients during accumulation. Independently evolving the same prescribed profile at z = 4 reproduces F ≈ 19.9 when those coefficients are frozen; allowing its linewidth law to follow θ gives F ≈ 25.1. The refined ODE evaluation closes the budget to about 3e-8. This isolates a model sensitivity rather than a particle-physics or observational validation. [ODE evidence](../evidence/lya_model_check.json).

The linear-curve drive is about 3.6e-10, roughly 3.4 decades below the weakest direct fluid drive; at the shifted bound it is larger, but still far below the simulations. The accumulated-shift parameter required by the notebook is around 1000, versus 30 in those verification runs. The low-redshift electron–ion exchange argument uses a Maxwellian rate and a particular crossing-time estimate. Real thermal distributions, density histories, helium ionization and IGM observables remain additional dependencies.

## 6. Operational and physical qualifications carried forward

Production drivers catch individual run failures and can still return a successful process exit. The new verification driver is better structured about completion, but success messages do not prove every scientific condition or archived provenance. Checkpoint and partial diagnostics are individually atomic files, not one transactional pair; a crash between their writes can leave inconsistent restart products. The available new time series show no such join problem, but the operational hazard remains before future production runs.

The Git archive contains reduced tables, selected distributions and selected snapshots, not the full external `data/raw` checkpoint archive. Hash validation proves the reviewed reduced objects match the commit. It cannot prove the complete raw-to-table chain for unavailable files or certify a historic executable from a present-day script alone.

The summary is much more cautious than before, but some phrases still overreach. Its “at least two orders of magnitude beyond HHS” duration applies to the 1e7 fluid run; the 1e6 kinetic run is only 12.5 times 8e4. “Only A below about 12 matters for direction,” “constraints restored,” and unconditional clipped lower bounds should remain qualified. The older `notes.tex` equations and estimates remain exploratory; read their explicit corrections in `sec_analytic_notes.tex` and the current notebooks instead of silently combining conventions.

## 7. Highest-value next checks

| Question to resolve | Specific useful action | What it would establish |
|---|---|---|
| A consistently normalized illustrative bound | Solve the feedback at the chosen linear anchor; expose profile, grid and thermal alternatives; then use the selected observable's energy-history response. | A reviewable pipeline, with assumptions visible and no shared-F ambiguity. |
| Precision of thermal suppression | At one relevant heated crossing, vary dt and coefficient-refresh tolerance with the same physical parameters; distinguish numerical scatter from seeds. | Numerical uncertainty of the correction actually used. |
| Kinetic persistence and partition | A matched fluid/kinetic configuration with seed/particle/grid controls and a derived discrete work ledger. | Whether f and the relevant heated channel agree quantitatively. |
| 3D slow limit | A deliberately slow 3D crossing and approach-side holds, after a throughput pilot. | Whether the 2D asymptote transfers to 3D. |
| Late 1D band and state selection | Diagnose its modes and density states; refine an ensemble at the rate showing dt sensitivity; compare a relevant kinetic case. | A mechanism and uncertainty rather than another single completed trajectory. |
| HHS weak swept discrepancy | Obtain exact source phase, loading, timestep and diagnostics, then execute one truly matched case. | Attribution of the disagreement; another approximate overlay will not do it. |

No new expensive run is needed merely to rediscover the completed-window correction or the unchanged core solver identities. The choice among these next checks should follow the physical configuration selected for task #4.
