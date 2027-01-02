> Historical assessment of commit `791afea`; several findings were corrected in `99e5f3b`. Read [the context guide](../README.md) before interpreting these as current defects.

# Remaining critiques of Gab’s work: priorities, evidence, and notebook guide

**Assessment date:** December 29, 2026. **Reviewed commit:** `791afea404646b6ce4be9aabfbc6479b198e0389`. This document consolidates the December 29 re-review and its recorded checks; it does not report a new simulation campaign. Notebook and source links in this handoff are pinned to the reviewed Git commit; the small supporting evidence is copied locally. The original full materialized snapshot remains on project storage.

**The conclusion is not “we found no mistakes.”** There is a demonstrable inconsistency in the nonlinear constraint normalization, an invalid general guarantee attached to the clipped “lower limit,” and several numerical and operational issues worth fixing. There are also larger physical uncertainties that are not established mistakes. These distinctions matter: the evidence for substantial absorption in the tested fluid models is considerably stronger than the evidence for the quantitative cosmological constraints inferred from them.

Gab has already corrected the Hubble normalization and the missing drive-squared dependence in the heating used by the implicit bound solve. Extended crossings also invalidate the old interpretation of low 1D deposits as final results. Those should not remain on the list of current errors.

## How the critiques are ranked

The numbered sections are ordered primarily by importance for interpreting or extending the constraint calculation. Robustness is assessed separately: confidence that a code behavior or sensitivity exists is not confidence in its eventual effect on the real plasma or an observational bound. The ordering is a research priority judgment, not a numerical severity score.

| Priority | Critique | Importance | Robustness of the criticism |
|---|---|---|---|
| 1 | A common nonlinear correction is applied to differently normalized published limits | High: directly affects the plotted mixing limits | **Established within the implemented model.** The normalization inconsistency and its numerical effect are reproducible. |
| 2 | Source work and modeled dissipation are carried toward physical heating and constraints without a fully qualified kinetic, dimensional, and observable calculation | Very high potential impact: determines what the plots mean physically | **Established limitation; unknown physical bias.** The missing coverage is clear, but its eventual correction is not measured. |
| 3 | Clipping response-model inputs is called a lower bound without a valid general guarantee | High: affects claims of conservativeness | **Established counterexample to the general mathematical claim.** No reversal was found in the sampled cosmological rows. |
| 4 | The heated correction depends on an uncertain empirical profile and its wings | High where thermal detuning matters | **Reproducible model sensitivity.** The physically preferred profile remains uncertain. |
| 5 | Several relevant numerical calculations lack sufficient convergence qualification | High for precision claims; case dependent | **Observed differences and known algorithmic order.** A universal systematic bias is not established. |
| 6 | The Lyman-alpha calculation freezes thermal coefficients while accumulating heat-induced detuning | High for that particular constraint | **Reproducible model sensitivity.** It is not an independently validated replacement bound. |
| 7 | Some interpretations of the HHS comparison and analytic extrapolations remain too broad | Medium to high for the scientific narrative | **The comparison’s limits are clear.** The cause of the weak swept discrepancy is unresolved. |
| 8 | Failure reporting, restart pairing, loaders, and provenance need stronger safeguards | Medium for current conclusions; important before further production | **Directly identifiable implementation or archival limitations.** No resulting corruption of the reviewed new data was found. |

**If ordered strictly by evidential robustness:** the explicit inconsistency in §1, mathematical counterexample in §3, and source-level behaviors in §8 are the strongest kinds of findings. The measured numerical differences in §5 are also firm, although their interpretation as systematic errors is not. Sections 4 and 6 establish conditional sensitivity, not the correct physical answer. Sections 2 and 7 establish limits to what can currently be claimed; they do not establish the magnitude or sign of an unmodeled physical effect. This is why a very certain engineering defect can rank below an unresolved physical question in scientific importance.

## Notebook reading map and notation

For the end-to-end argument, read **03 → 07 → 09** first. Use the other notebooks to assess how broadly that argument has been tested. Section labels below are the notebook’s own labels; search for them in the notebook rather than relying on cell numbers.

| Notebook | Relevant sections | What to extract |
|---|---|---|
| [03_swept_deposit.ipynb][nb03] | C2, C4–C9 | Completed crossings; hold-derived response; direct slow crossing; comparison with Li; analytic closure and sweep direction. |
| [07_heating_and_compton.ipynb][nb07] | G1–G6, especially G4 and G6 | What heating, cooling, collisions, and relativistic detuning actually mean in the simulations and reduced model. |
| [09_consequences_for_bounds.ipynb][nb09] | I1–I3 | How the measured/model response becomes a mixing-limit estimate; where normalization and extrapolation enter. |
| [01_code_validation.ipynb][nb01] | A1–A4 | Solver validation and numerical settings, including PIC filtering and the thermostat. |
| [05_robustness.ipynb][nb05] | E1–E5 | Parameter changes, kinetic comparison, 3D coverage, and seed scatter. |
| [06_long_time_behaviour.ipynb][nb06] | F1–F4 | Sustained absorption and the actual kinetic distributions and simulated durations. |
| [08_weak_drive.ipynb][nb08] | H1–H4 | Weak-drive coverage, preparation, and the revised interpretation of the apparent drive trend. |
| [10_hhs_comparison.ipynb][nb10] | J1–J3 | What is and is not reproduced in the Hook–Huang–Shalaby comparison. |

The main quantities are:

- $f=Q_{\rm in}/Q_{\rm lin}$: cumulative **source work**, normalized to the linear crossing reference. It is not automatically a microscopic heat fraction or the fraction of the total dark-matter reservoir converted.
- $F=\epsilon_{\rm limit}/\epsilon_{\rm lin}$: the mixing-limit weakening factor. A larger $F$ permits larger mixing.
- $R_{\rm dep}$: the heated response divided by its own unheated reference response. The implicit model solves $f_\infty R_{\rm dep}F^2=1$.
- $D$: the reduced model’s mean heating parameter without the relativistic shift; $\sigma D$ characterizes the shift in linewidth units. Neither is automatically the actual maximum temperature rise in a run.
- $p$: the fitted linewidth exponent, $|\zeta|\propto E_{\rm DP}^{p}$, approximately 0.70.

## 1. Recompute nonlinear feedback at the normalization of each constraint

**Read:** [Notebook 09][nb09], I2 and I3, particularly **“Rescaled bounds.”** The implementation is in [`self_detuned_factor` in analysis.py][analysis] and [prerecomb_estimates.py][cosmology].

Notebook 09 obtains a nonlinear weakening factor from its own scalar distortion budget and then multiplies two differently normalized literature curves by that same factor. This would be harmless for a truly constant deposited fraction. Here the response depends on the trial mixing: increasing the drive changes the heating, linewidth, and detuning. A correction computed at one reference mixing therefore cannot generally be transferred unchanged to another.

Let $k=\epsilon_{\rm lin,published}/\epsilon_{\rm lin,budget}$. Within the same local response model, changing the reference normalization requires

$$
D_0\longrightarrow D_0 k^{2-p},\qquad
\zeta_0\longrightarrow\zeta_0 k^p
$$

before solving for $F$. Our [recorded normalization check](evidence/bound_anchor_sensitivity.json) at $z=10^5$ gives:

| Reference used for the solve | $F$ | Change from the shared factor |
|---|---:|---:|
| Notebook’s generic budget | 2.170 | — |
| McDermott–Witte normalization | 2.230 | +2.8% |
| Arias normalization | 1.734 | −20.1% |

**What is robust:** the shared-factor operation is inconsistent with the model’s own drive dependence. **What is not established:** these numbers are not repaired literature likelihoods. Different published limits may encode different visibility functions or injection histories, so even a consistent scalar-budget calculation is only an intermediate approximation.

**Improvement:** solve the feedback at the chosen reference normalization, state the observable and budget used, and eventually calculate that observable’s response to the resulting energy history. Also unify the linewidth exponent: the fitted helper uses approximately 0.709, while the cosmology module uses 0.70. That smaller convention difference does not explain the roughly 20% normalization effect above.

## 2. Qualify the physical route from source work to an observational exclusion

**Read:** [Notebook 03][nb03], C1/C5; [Notebook 05][nb05], E2–E5; [Notebook 06][nb06], F2/F3; [Notebook 07][nb07], G1–G6; [Notebook 08][nb08], H4; and [Notebook 09][nb09], I1–I3.

The fluid calculation has a useful wave-energy ledger: source work, retained wave energy, and transfer to a prescribed sink. Its source power is accumulated every timestep; sparse diagnostic output is not an explanation for the headline work integral. Nevertheless, sending energy into that sink does not by itself determine electron versus ion heating, the evolving particle distribution, photon heating, or an IGM temperature history. A small wave-budget residual verifies that particular ledger, not all those downstream steps.

The existing kinetic and dimensional checks support the qualitative picture but do not establish a universal physical $f\simeq0.56$:

- The kinetic comparisons have limited seeds and refinement. The P1 energy residual is about 4.9%; filtering also makes the ordinary field-energy diagnostic differ from the interaction-energy metric. This needs a consistent discrete work accounting. It is not evidence for a known 4.9% correction to $f$.
- The thermostat preserves coherent motion while controlling a random velocity second moment. The resulting cold core and energetic tails show that it does not implement full Maxwellian Compton equilibration. Fixed $T_i/T_e$, prescribed thermalization, and Maxwellian frequency-shift coefficients remain assumptions in the heated fluid model.
- One transitional 3D crossing and two 3D drives do not establish the slow 3D asymptote or rule out Li’s exponent. The combined very weak-drive, very slow, kinetically qualified 3D regime is not covered. Fluid-seed scatter cannot supply a kinetic confidence interval.
- Small density RMS does not certify weak perturbations everywhere. An archived fixed-run sample reaches a roughly 34% local perturbation despite RMS near 0.014. That exceeds our campaign’s conservative 10% gate, but it neither proves every trajectory invalid nor establishes the state of an unsaved crossing.

At the cosmological end, fully ionized homogeneous hydrogen, a prescribed monochromatic source, and simplified cooling are a particular baseline. Finite coherence, inhomogeneity, electromagnetic effects, depletion, and ionization evolution are not jointly tested. Their absence is a limitation, not proof that each must produce a large correction. The present pre-recombination mapping is explicitly abandoned below about $10^{-8}\,\mathrm{eV}$.

The observational endpoints are also different calculations: CMB spectral distortions require the redshift-dependent processing and visibility of energy release; Lyman-alpha requires an IGM thermal history and its relation to the forest; CMB anisotropy constraints require the relevant ionization and recombination response. Rescaling an epsilon axis does not perform any of these steps.

**Improvement:** for one selected configuration, document the full chain from drive and sweep through source work, physical energy partition and relaxation, to one specified observable. A matched fluid/kinetic case with numerical controls and a defensible energy ledger would be more informative than a larger scan using the same unqualified mapping. Report numerical, seed, closure, and astrophysical uncertainties separately.

## 3. Replace the unconditional clipped “lower limit” claim

**Read:** [Notebook 09][nb09], I3, **“Relativistic self-detuning along the mass range”** and **“Rescaled bounds”**; [Notebook 07][nb07], G6, for the calibration. Inspect [`self_detuned_factor`][analysis] for the guarantee being asserted.

Outside the declared calibration envelope, the helper clips the heating to $D\leq7.3$ and the shift to $\sigma D\leq50$, solves again, and labels the result `F_lower`. The argument is that clipping always increases absorption and hence decreases the inferred weakening. That monotonicity does not hold unconditionally in the implemented model: with negligible relativistic shift, heating can enhance absorption.

Our [positive-input API counterexample](evidence/clipping_api_counterexample.json), using the default fine grid and `D0=20`, `zeta0=0.001`, `theta0=1e-12`, returns

$$
F=1.10880,\qquad F_{\rm lower}=1.13132>F.
$$

Here `theta0` is the API’s background $T/(m_ec^2)$, not the evolving temperature ratio. **This is a deliberately chosen mathematical counterexample, not a sampled cosmological configuration.** All five cosmological rows checked in the review retained $F_{\rm lower}\leq F$.

There are two separate requirements. Ordering must hold along the chosen model path; then a physical bound needs a justified statement about the real response outside calibration. Six sparse shifted simulations do not certify every point inside a rectangle, much less the continuation beyond it. The model/run ratios at those points are approximately 0.99–1.26, not a universal one-sided guarantee.

**Improvement:** call the output a **conditional clipped-model estimate**. If a lower bound is needed, establish the ordering on the relevant path and justify the physical extrapolation separately. Merely forcing the returned value to be the minimum of two estimates would hide the failed argument rather than repair it.

## 4. Establish the response profile before treating thermal corrections as precise

**Read:** [Notebook 03][nb03], C4, **“Correction: the quiet points are a linear beat, and the limit from adiabatic holds,”** then C5 and C7–C9. Continue with [Notebook 07][nb07], G4 **“Quasi-static estimate (a model, not a measurement)”** and G6 **“Quasi-static model with the shift.”** Notebook 09 I3 propagates that model into limits.

The updated absolute unheated coefficient comes from the better-motivated holds, but [`_qs_profile`][analysis] still uses the older clipped cold/hot detuning scan for the heated response. This is **not automatically a normalization error**: a common multiplicative normalization of the profile and its reference cancels. The unresolved issue is the profile’s shape, preparation, and uncertain wings.

The [refined sensitivity calculation](evidence/profile_sensitivity_refined.json) gives the following relative responses on the default fine grid:

| $D$ | Shift/linewidth | Original profile | Uncertain outer wings set to zero | Hold-shaped alternative |
|---:|---:|---:|---:|---:|
| 7.3 | 25 | 0.09411 | 0.05672 | 0.07982 |
| 7.3 | 48 | 0.06763 | 0.03273 | 0.05689 |

These are $R_{\rm dep}$, not weakening factors $F$. The alternatives are sensitivity scenarios, not measured replacements: each changes the assumed response and its own unheated reference. They need physical recalibration before adoption. Their differences nevertheless show that numerical precision in the implicit solve does not imply precision in its input physics.

The holds give $f_\infty=0.55934$ with propagated block error 0.05470. Roughly 90% of that formal variance comes from the positive-detuning wings at $x\geq1.5$. State selection and stationarity add separate uncertainties: at $x=-0.72$, the $L=512$ case stays quiet while the $L=1024$ case ignites, and some long holds continue evolving. A nonzero final sideband energy is not by itself evidence for stationary dissipative power.

The analytic identity $f=1-p/2$ is valid for the specified stationary, single-valued power-law closure. Its algebra does not establish that closure for a folded, history-dependent, heated response. The earlier apparent success of the ignition-adjusted forward/reverse prediction should not be counted as independent validation; the corrected [analytic note](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/sec_analytic_notes.tex) acknowledges the problem.

**Improvement:** measure a response prepared consistently with the intended crossing, use power trends and sink transfer to test stationarity, and target the onset and wings that dominate uncertainty. Propagate justified profile alternatives into the bound. Keep the hold-area statistical error separate from state, box, and closure uncertainty.

## 5. Demonstrate convergence of the quantities used in the conclusions

**Read:** [Notebook 01][nb01], A1–A4; [Notebook 03][nb03], C2’s completed-sweep subsection; [Notebook 07][nb07], G4/G6; and [Notebook 09][nb09], I3’s model/grid and heated-run comparisons. The three issues below require different checks.

### 5a. Completed 1D crossings show substantial timestep and seed variation

At sweep rate $3\times10^{-9}$, the [extended data](evidence/extended_sweeps.json) give $f=0.98804$ for `dt=2` and $f=0.78045$ for `dt=1`: a 21% decrease relative to the coarse result. At the different rate $10^{-8}$, three seeds give approximately 0.651, 0.802, and 0.953.

The enlarged late deposit is well established in these histories. Its precision is not. A chaotic trajectory can diverge at fixed seed as timestep changes while an ensemble observable converges, so one pair does not prove a systematic 21% bias. Conversely, endpoint completion and a small energy residual do not establish timestep convergence.

**Improvement:** compare ensembles at more than one timestep, keeping the physical setup fixed, and converge the integrated deposit and relevant state statistics. Diagnose the late absorption band before generalizing it to other dimensions or a kinetic plasma.

### 5b. The coupled heated evolution is first order

[`HeatedZakharov`][zakharov] advances the waves with integrating-factor RK4, then uses an Euler temperature update and refreshes coefficients at a relative-temperature tolerance. The earlier independent coupled-ODE check confirmed first-order convergence; this implementation is unchanged. A fourth-order wave step does not make the coupled heated system fourth order.

First order is not inherently a mistake. The gap is that the new thermal calibration runs are not a timestep/coefficient-refresh convergence study of their reported suppression factors.

**Improvement:** at one relevant heated crossing, vary timestep and `theta_tol` separately and assess the quantity actually passed to the constraint calculation. This can determine whether the existing method is adequate before investing in a higher-order coupling scheme.

### 5c. The quasi-static root grid can under-resolve narrow temperature roots

The helper searches a logarithmic temperature grid and follows the root nearest the previous temperature. At $D=0.1$, shift/linewidth $=25$, the [refinement check](evidence/monotonicity_refinement.json) changes the reduced-model deposit from 0.04491 on the notebook grid to 0.05633 on the default grid, then to 0.05912 with four times as many temperature samples. The first comparison changes several grid settings; the last isolates temperature resolution.

This test lies outside the six shifted calibration cases. It is not proof that a particular plotted cosmological row is wrong. On the notebook’s sampled cosmological path, its own grid comparison changes $F$ by up to about 2.5%. Apparent monotonicity violations in our exploratory coarse-grid scan mostly disappear under refinement and must not be reported as physical findings.

**Improvement:** refine along the actual intended parameter path, verify branch selection, and consider local root bracketing near unity. Convergence of the outer equation $f_\infty R_{\rm dep}F^2=1$ is insufficient if each evaluation of $R_{\rm dep}$ remains under-resolved.

## 6. Include thermal evolution consistently in the Lyman-alpha estimate

**Read:** [Notebook 09][nb09], I1, **“Lyman-alpha: the bound with the heat accumulated during the crossing,”** alongside [Notebook 07][nb07], G4/G6, for the temperature-dependent response law.

The updated calculation correctly includes the accumulated relativistic shift and distinguishes electrons-only from shared heat. It still evaluates that accumulation with a profile whose temperature-dependent coefficients are frozen. Heating can change both the resonance position and the width and amplitude of the response.

An [independent ODE check](evidence/lya_model_check.json) at $z=4$, using the same prescribed profile, finds:

| Calculation | $F$ |
|---|---:|
| Notebook’s closed-form approximation | 19.873 |
| Independent ODE with coefficients frozen | 19.855 |
| ODE allowing the same model’s linewidth law to follow temperature | 25.097 |

Agreement in the frozen case isolates the modeling choice. Allowing that additional thermal evolution changes the weakening by about 26%; refined integration closes the model budget to about $3\times10^{-8}$. This is numerical evidence for a sensitivity within the phenomenological model, not evidence that 25.1 is the physical answer.

The extrapolation is substantial. At the linear reference curve, the dimensionless drive is about $3.6\times10^{-10}$, roughly 3.4 decades below the weakest directly simulated fluid drive. At the shifted limit the drive is larger but remains far below the simulations. The accumulated-shift parameter is around 1000, compared with 30 in the corresponding verification runs. Electron–ion exchange, nonthermal distributions, density histories, and the IGM observable remain additional dependencies.

**Improvement:** evolve the thermal coefficients together with accumulated heat and detuning for the selected configuration, then qualify that response before constructing a thermal-history constraint. A universal “at least 1.5 orders of magnitude” improvement over Li is not established by a few profile or exponent variations.

## 7. Keep the Li/HHS interpretation within what the comparisons establish

**Read:** [Notebook 03][nb03], C6/C8/C9; [Notebook 06][nb06], F1/F2; and [Notebook 10][nb10], J1–J3, especially J3’s comparison with the actual swept panels.

Gab’s improvement over Li has a plausible physical explanation: he integrates the work across the full nonlinear absorption band, whose crossing duration can exceed the linear stationary-phase duration used in Li’s estimate. That is a difference in the modeled crossing integral, not a demonstration that Gab’s solver is orders of magnitude more accurate. Extending the argument to cosmological constraints still depends on §§1–6.

For HHS, the revised strong swept comparison now shows qualitative agreement in crossing shutoff. Both curves change by about 8% during the selected crossing interval, but Entity has roughly 4.4 times the final electron gain and a different early onset. That is not a precision reproduction. In the weak swept comparison, the late gains are about $0.066\,m_ec^2$ and $1.7\times10^{-4}\,m_ec^2$, a discrepancy of roughly 385 that remains unexplained.

The strongest supported challenge is to inferring a universal ceiling on cumulative cosmological absorption from early field saturation and a limited strong/fast collisionless example. Gab’s sustained-work examples challenge that inference within their model class. They do not identify a particular bug in HHS’s original code. The original SHARP forcing, loading, and diagnostic implementation is unavailable here; HHS also discuss cooling and a possible sustained state. Claims that they simply forgot cooling, that dimensionality alone explains the disagreement, or that a forcing-phase bug has been proved go beyond the evidence.

Two smaller wording qualifications also matter. The $10^7/\omega_p$ fluid duration does not describe the $10^6/\omega_p$ kinetic run; relative to $8\times10^4/\omega_p$, the latter is only 12.5 times longer. Likewise, convergence of forward/reverse deposits in the sampled slow cases does not establish a universal threshold below which direction matters or guarantee direction independence at cosmological sweep rates.

**Improvement:** distinguish reproduction, qualitative agreement, and unresolved discrepancy in each comparison. Resolving the weak HHS case requires matched forcing phase, particle loading, timestep, and diagnostics, preferably the original implementation. Another approximately matched overlay would not establish attribution.

## 8. Repair operational safeguards and make provenance limits explicit

These criticisms are primarily about source and archives, not notebook algebra. Relevant sources are [run_zakharov.py][runzak], [run_espic.py][runpic], and the loaders in [analysis.py][analysis]. The resulting data feed particularly [Notebooks 03][nb03] and [07][nb07].

| Issue | Established behavior and risk | Useful repair |
|---|---|---|
| Successful process exit after run failures | Both production drivers catch individual exceptions and increment `n_fail` without returning a failure exit status. A scheduler success therefore need not mean all cases completed. The new verification driver is better structured. | Return a nonzero status when required cases fail; emit structured per-case completion records and validate outputs before analysis. |
| Checkpoint and diagnostics are not one transaction | The state checkpoint and partial diagnostics are written sequentially. Each file can be atomic while the pair is inconsistent after an interruption. Restart loads both without a shared generation check. | Store a common generation identifier and compatible time/step metadata; reject inconsistent pairs, or publish a complete generation atomically. |
| Loader validation is incomplete | `_splice_production` uses NumPy’s default absolute tolerance for tiny parameters and does not itself compare timestep or seed. New loaders mainly check `Q_in` finiteness. | Use parameter-specific tolerances; validate settings, all required series, ordering, and joins. Our stricter independent checks found no mismatch in the current files. |
| Archived outputs do not establish the entire historical execution chain | The snapshot includes reduced products and selected states, not the full external raw-checkpoint archive. Copied verification products are not independent replications. | Attach run settings, source/executable identity, completion metadata, and raw-to-table provenance to each result where available; label remaining archival gaps. |

**There is no demonstrated corruption from these hazards in the reviewed new data.** The 51 distinct added time-series products have finite trajectories and ordered times, and the continued 2D joins pass our stricter checks. All 175 LFS paths were verified against committed objects, and all 87 production tables match the previously reviewed versions. Those checks establish what was actually audited; they do not reconstruct unavailable raw histories.

## What remains supported, and what should change next

The Hubble fix is sound and must not be applied a second time. The extra drive-squared factor in the heating calculation is now present; our first review missed that separate error. Completed 1D crossings, slower reversed runs, and the replacement of quiet-beat scan points by holds are substantive improvements. The direct slow 2D crossing still gives approximately $f=0.573$, with almost all source work reaching the modeled sink. These support substantial absorption in that finite model independently of the disputed constraint rescaling.

For practical follow-up, the useful sequence is:

1. **Correct the analysis and labels:** solve at each chosen constraint normalization; replace the unconditional lower-bound claim; distinguish measured, calibrated, and extrapolated results.
2. **Choose one physical configuration and one observable:** make the source-work-to-heating-to-observable assumptions explicit, then assess profile, thermal, and root-grid sensitivity for that case.
3. **Run targeted checks that reduce its dominant uncertainty:** heated timestep/refresh tests, preparation-matched holds, or a matched kinetic/3D calculation as appropriate. A broad parameter scan would otherwise repeat the same uncertain assumptions.
4. **Repair production safeguards before scaling up:** failure statuses, restart consistency, and parameter-aware validation are inexpensive compared with new plasma runs.

No uncertainty percentages above should be added in quadrature as though they were independent Gaussian errors. Several are alternative model assumptions or correlated sensitivities. Confidence is high in the corrected normalization constants and the observed extended trajectories, moderately high in the substantial slow 2D fluid deposit within its stated regime, and substantially lower in universal physical values or quantitative replacement exclusion curves.

## Supporting review documents and reproducibility

This guide is self-contained, but the following retain the detailed audit trail:

- [REVIEW.md](../../../data/EXTERNAL_ARTIFACTS.md): chronological re-review, measured results, correction history, and confidence assessment.
- [TECHNICAL_ASSESSMENT.md](reports/TECHNICAL_ASSESSMENT.md): equations, solver details, statistical and physical qualifications, and the detailed current critiques.
- [CHECKS.md](reports/CHECKS.md): what was actually executed and the scope of the checks. Notebook replay executes the numerical analysis; it is not a new production simulation campaign.
- [Task #3 cross-comparison](../../../data/EXTERNAL_ARTIFACTS.md): how the updated repository changes the interpretation and priority of our independent campaign’s questions.
- [check_response_models.py](checks/check_response_models.py), [refine_response_checks.py](checks/refine_response_checks.py), and [audit_updated_data.py](checks/audit_updated_data.py): independent calculations behind the linked numerical evidence.
- Gab’s archived [first internal review](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/review/REVIEW.md) and [second internal review](https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/review/REVIEW_2.md): useful historical context. Read them alongside the current notebooks and correction history; some criticisms in those records have already been addressed.

[nb01]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/01_code_validation.ipynb
[nb03]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/03_swept_deposit.ipynb
[nb05]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/05_robustness.ipynb
[nb06]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/06_long_time_behaviour.ipynb
[nb07]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/07_heating_and_compton.ipynb
[nb08]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/08_weak_drive.ipynb
[nb09]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/09_consequences_for_bounds.ipynb
[nb10]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/notebooks/10_hhs_comparison.ipynb
[analysis]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/analysis.py
[cosmology]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/prerecomb_estimates.py
[zakharov]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/zakharov.py
[runzak]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/run_zakharov.py
[runpic]: https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/python/run_espic.py
