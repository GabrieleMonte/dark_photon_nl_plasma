# Review of Gab's update 99e5f3b

Reviewed December 29, 2026. Comparison: `9c3a9d74f89d0279cc0a0af579c471273cdcf4fc`
to `99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb`. The checkout was clean.
No new simulation jobs were submitted and no existing jobs were changed in this review.

**Assessment:** several substantive criticisms have been addressed correctly. The FIRAS
normalization correction and the rejection of a universal clipped-model lower bound are
particularly solid. E0 now explains the PIC energy discrepancy much better, but it does
not establish that numerical heating has no effect on absorption. A remains worthwhile
and unchanged; B's frozen scientific implementation is unaffected.

## Evidence and scope

I inspected the source/document diff, the changed notebook calculations and saved outputs,
the new E0 test and its original GPU log. I downloaded the **3,849,766-byte E0 result**, checked
its SHA-256 against the committed LFS pointer, and independently recomputed its diagnostic
summary. I also evaluated the updated constraint functions at two redshifts for both curves,
checked their normalization scaling, reproduced the clipped-model counterexample, and
checked the difficult root-finding example on two grids. These were bounded CPU analysis
checks, not new plasma simulations or a rerun of all notebooks/GPU tests.

Reproducible evidence here:

* [Full relevant diff](../../../../data/EXTERNAL_ARTIFACTS.md), [selected frozen sources](../../../../data/EXTERNAL_ARTIFACTS.md), [commit](../../../../data/EXTERNAL_ARTIFACTS.md).
* [Independent check script](../../../../data/EXTERNAL_ARTIFACTS.md), [results](../../../../data/EXTERNAL_ARTIFACTS.md), [log](../../../../data/EXTERNAL_ARTIFACTS.md).
* [Verified E0 data](../../../../data/EXTERNAL_ARTIFACTS.md) and [download/hash receipt](../../../../data/EXTERNAL_ARTIFACTS.md).

The checks used NumPy 2.3.5/SciPy 1.16.3 in the existing container. Analysis modules were
copied from the new commit; unchanged historical compact inputs came from our materialized
December 29 review snapshot. The script records this explicit data-path substitution.

## 1. Separate FIRAS normalizations: an important correction

Read [REVIEW_4](../../../../data/EXTERNAL_ARTIFACTS.md),
[notebook 09, I3](../../../../data/EXTERNAL_ARTIFACTS.md),
`analysis.self_detuned_bound`, and `prerecomb_estimates.compton_table`.

The old calculation applied one weakening factor to two different published linear curves.
Because heating and detuning depend on the drive, each curve instead needs its own solution
of `f(epsilon) epsilon^2 = epsilon_lin^2`. The new implementation supplies that curve's
`epsilon_lin` to the heating calculation before solving for the correction. I verified the
scaling `D0 -> D0 k^(2-p)` and `zeta0 -> zeta0 k^p` numerically; both agree to displayed precision.

Independently reproduced weakening factors `F=epsilon/epsilon_lin`:

| Redshift | McDermott–Witte F | Arias F | Interpretation |
|---|---:|---:|---|
| 100000 | 2.3417 | 1.8200 | Within the code's nominal calibration-range cuts |
| 30000 | 5.3807 | 4.0301 | Extrapolated model values, not validated constraints |

At z=30000 I obtain `(D, shift/linewidth)=(68.34,33.29)` and `(14.75,16.67)`.
This materially changes which heated simulations D should target. A common target D≈43
is no longer appropriate for both curves.

**Confidence:** high that the normalization implementation fixes the identified inconsistency;
conditional confidence in the resulting observational estimates. The calculation still uses
the same reduced heating/profile model. It does not rerun either spectral-distortion
observable calculation, reconstruct a visibility integral, or validate thermalization and
ionization assumptions. The statement that a short crossing changes only the amount of
deposited energy remains an approximation to justify physically, not something this algebra proves.

## 2. PIC E0: the 5% discrepancy is predominantly numerical heating

Read [E0's data README](../../../../data/EXTERNAL_ARTIFACTS.md),
[the original GPU log](../../../../data/EXTERNAL_ARTIFACTS.md),
[espic.py's discrete energy discussion](../../../../data/EXTERNAL_ARTIFACTS.md),
and [notebook 10](../../../../data/EXTERNAL_ARTIFACTS.md).

Gab added the work of the gathered grid field on particles, `Q_grid`, and the interaction
energy using the same filtered Green's function, `U_int`. Their imbalance
`Q_num=Q_grid+Delta U_int` measures numerical energy creation. The new residual checks the
particle/uniform-field work accounting after separating that contribution. The force
expression and external-drive work definition are unchanged; the kernel adds an accumulator.

Independent recomputation of the reduced P1 output:

| Diagnostic | Value relative to final Q_in |
|---|---:|
| Original budget residual | +0.051424 |
| Numerical heating Q_num | +0.052062 |
| New final residual | −0.00038468 |
| Maximum absolute new residual over time | 0.0021576 |
| Maximum after the stated dt² U_grid/2 centering adjustment | 0.00006248 |

The recorded decomposition of the old residual closes to **1.32e-15 in absolute energy
units**. Thus the filter-energy mismatch was not the dominant explanation in this test.
The added diagnostics give a useful distinction between drive work and energy introduced
by the numerical scheme.

**My strongest remaining criticism:** “no correction to f” is justified as a statement
about bookkeeping—there is no reason simply to subtract Q_num from the external work.
It is not a demonstration that the physically converged f is unchanged. Numerically
warming the particles can alter the subsequent damping, ignition and nonlinear response,
and therefore the work subsequently done by the drive. A small fractional temperature
change is relevant evidence, but does not bound that response error without sensitivity
or convergence checks. E0 diagnoses numerical heating; it does not remove it.

The added centering correction also deserves care. The exact per-particle kick identity
involves the gathered **total** field and species weighting. `dt² U_grid/2` is a successful
leading correction for this recorded case, not an exact universal replacement for those
terms in every driven, cooled or differently filtered case. The final residual and the
raw residual history should remain visible alongside the centered diagnostic.

### The original GPU job failed its original criterion

Job 64160186 exited 1, reporting 3/4 checks passed: the maximum residual exceeded its
original all-times 1e-3 threshold. The revised test checks the final residual and the
centered history; **both revised conditions pass on the saved output**, as independently
confirmed here. This is a documented change in the acceptance test after inspecting the
data, not a second successful GPU run. It is reasonable as an accounting explanation,
but the original failure and the mathematical scope of the centering adjustment should
stay in the provenance.

### Large realization sensitivity, not a measured distribution yet

The two reduced-box runs give **f=0.582318 and 0.854371**, a 46.7% difference relative to
the first. They differ in code version as well as GPU atomic summation history; the
same-input single-step comparison supports the explanation that tiny arithmetic/deposit
differences are amplified. They are not a controlled ensemble establishing the variance
or statistical independence of realizations. Nor does their spread determine the error
bar of the larger L=512 production box.

E1–E3 remain useful. If their spread is large, additional realizations are needed before
deciding whether PIC and fluid absorption differ. A systematic numerical-heating study
requires changing resolution/particle count/timestep or another controlled numerical
parameter, not merely adding seeds. The E0 results should not be used to certify old
P1/H3 work ledgers retroactively: their unsaved Q_grid cannot be recovered from a final
checkpoint, and the reduced-case filter correction is not a measured correction for
every old run.

## 3. Clipping, exponent consistency and numerical root finding

**Clipped estimates:** the old `F_lower` is now `F_clip`, with explicit acknowledgment
that it is not a general lower bound. I reproduced the counterexample:
`F=1.108500`, `F_clip=1.131341`. Ordering along the particular FIRAS paths does not create
a physical lower-bound theorem. This resolves the specific misleading interpretation.

**One exponent:** `prerecomb_estimates.ZETA_EXP=0.709` now controls the central heating/
linewidth calculations, with a check against the fitted exponent. This removes the
0.70/0.709 inconsistency. Gab's revised reported Lyman-alpha factors are approximately
25 for the measured-slide estimate and 27–51 with the stated conservative variations,
rather than 22 and 25–48. These are model/extrapolation estimates; I inspected their
updated notebook/note implementation but did not independently rerun the whole Lyman-alpha
calculation. Parameter uncertainty and the choice of response profile remain material.

**Root finding:** solving in y=theta−1 and refining brackets is a real improvement over
interpolating a coarse temperature grid. Branch selection now follows the sign of the
heating-minus-cooling function. For D=0.1, sigma=250, I find three roots and a fold near
x=−1, with deposits **0.0595564** on 2001×2001 and **0.0595986** on 4001×4001 (about 0.071%
apart). This supports removal of the earlier large resolution error. The exact narrow
range quoted in REVIEW_4 is not identical to these two values; the discrepancy is small
and the numerical outputs above are the ones reproduced here.

Remaining qualification: a finite sign-change grid does not guarantee finding every
root—narrow paired roots or a tangency may be missed. Refining a detected bracket to
machine precision does not establish completeness of the brackets or convergence of
the x-grid/fold position. The local fallback helps when no root is available in the
chosen direction; it does not prove no closer pair was skipped. Treat the existing
convergence evidence as applying to the tested paths. The new code also requires a
SciPy version providing `optimize.elementwise.find_root`; pin it in analysis runtimes.

The “tested” label still means passing scalar range cuts, not validation of every point
in a rectangle from six sparse calibration cases. Physical profile, thermal solver,
observable and extrapolation concerns from the earlier critique remain open.

## 4. Consequences for our run campaign

**B:** `python/zakharov.py`, both B reference drivers, and the hot checkpoint are unchanged
between these commits. This update provides no code-based reason to restart our frozen
B jobs. This review does not refresh their scheduler status or assess their results.

**A:** the run-plan A section and A case definitions are unchanged. The initial package
remains five runs:

| Group | Runs | Main purpose |
|---|---|---|
| A1 | ZA40 seeds 1 and 2, dt=2; compare to existing seed 0 | Scatter of the slow 2D fluid sweep |
| A2 | Zp smooth start, seeds 0/1/2, dt=1, T_on=50000 | Matched comparison with abrupt-start controls |

A2 currently uses the existing sin² envelope. Its shape/duration remain explicitly
provisional in the handoff. If the change in f exceeds 0.03, the plan calls for a smooth-start
ZA40 follow-up; that is a conditional extra run, not part of the initial five. Use each
reference's own dt, seed, window and normalization; do not turn this into an A1/A2
comparison with mismatched sweep rates. Preserve full work histories and checkpoint state
and check completed deposits, seed spread, and the smooth-start effect separately.

The E0 finding concerns **PIC**, whereas A uses the **fluid** solver. It motivates careful
statistics generally but does not imply a 47% error bar for A or alter its equations.
I found no new update-specific blocker to preparing A when requested. Runtime, restart
and matched-reference qualification still belong in that preparation. **No A jobs were
launched during this review.**

**D and E:** D1 grows to N=3584, L=7168, provisional C=0.0027, targeting D≈68; D3 targets
D≈15. The shifted cases still depend on the measured twins. D costs increase from about
18 to 29 A100-hours. E0 is marked done upstream, leaving E1–E3 at about 65 hours. The
revised minimum is approximately **174–194 A100-hours**, before local overhead. None of
this changes the B budget or the A definitions.

## 5. Documentation and test-provenance corrections still worth making

* `REVIEW_4`'s final “Open” bullet says the run plan still uses D=43 and “lower limit”.
  The actual updated run plan/overview already correct those: that bullet is stale.
* The E0 plan says the 14-column PIC importer still needs adding. It is already present
  in `build_data.COLUMNS['espic']`; this is not an outstanding implementation blocker.
* `next_runs/tests/_sandbox.py` still defines “head” as **current HEAD**. After committing,
  a clean-tree rerun compares the new version to itself. For the E0 old/new comparison,
  explicitly pin the old side to **9c3a9d7**. The historical GPU log predates the commit;
  its claim should not be confused with what an unmodified test rerun would prove today.
* Retain “numerical heating identified” rather than “PIC systematic resolved” in summaries.
  Keep the original failed criterion, revised criterion and reduced-box limitations visible.

Overall confidence is high in the local algebra/accounting fixes and the reproduced
numbers, moderate in the root solver over the checked examples, and still conditional
in the physical extrapolations and observational constraints. The next A runs remain
an appropriate test of the central slow-sweep result.
