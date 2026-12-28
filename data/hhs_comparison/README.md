# hhs_comparison

Data for the comparison with Hook, Huang & Shalaby (arXiv:2510.13956, "HHS") in
`../../notebooks/10_hhs_comparison.ipynb`. Every run here is 1D1V and uses Entity, a relativistic
electromagnetic PIC code (in 1D only the longitudinal field is excited), with the DPDM problem generator
(`../../entity_scripts/pgen.hpp`), quiet start, T_e = T_i = T0, real mass ratio. Units of the
Entity files: energies per particle in m_e c², with ω_p = 1; in 1V the thermal energy is T0/2.

| File | Content | Origin |
|---|---|---|
| `fast_hhs_stats.npz`, `fast_hhs.toml` | Fixed resonance, v_q/v_th = 3.16e-2 (HHS's actual A0 = 1e-3), Nx = 2000 | earlier Entity reproduction on Lonestar6 (2026-09), `dpdm_data/` |
| `slow_s_stats.npz`, `slow_s.toml` | Fixed resonance, v_q/v_th = 1e-3 (paper-text A0) | same |
| `hhs_fig2_{fast,slow}_exact.npz` | HHS Fig. 2 curves taken from the vector paths of their PDF figures | same |
| `hhs_fig2_{fast,slow}_corrected.npz` | the same with HHS's electron and ion energies halved (their curves miss a factor 1/2) | same |
| `lz1p0_s_stats.npz`, `lz1p0_s.toml` | Swept (Landau–Zener), v_q/v_th = 1, ramp as written (ω̇ = 2e-5, crossing at ω_p t = 1e4) | same |
| `lz1p0n_stats.npz`, `lz1p0n.toml` | Same with the literal drive cos(ω(t) t): twice the sweep rate, crossing at 5000 | same |
| `lzT3_stats.csv` | Swept, v_q/v_th = 0.1, literal drive, T0 = 1e-3 m_e c² (HHS) | Perlmutter, 2026-12-22, deck `../../entity_scripts/lzT3.toml` |
| `lzT4_stats.csv` | Same with T0 = 1e-4 m_e c² (relativistic effects 10x smaller) | Perlmutter, 2026-12-22, deck `lzT4.toml` |
| `LZ3e-2_highNpc.pdf`, `LZ3e-3_highNpc.pdf` | HHS's own swept-case figures (v_q/v_th = 1 and 0.1), from their arXiv source; notebook 10 reads their curves from the vector paths (`hhs_lz_curves`) | arXiv:2510.13956 v1 |

The `.npz` files of the earlier reproduction carry keys `t, eps_E, dKE_e, dKE_i, Te_rel, ...`
(schema 4). `Te_rel = T00_1/T00_1(0)` includes the rest mass, so it is not a temperature ratio:
the energy gained per electron is `dKE_e`. The `.csv` files are Entity stats with columns
`step, time, E1^2, E2^2, E3^2, T00_1, T00_2, J.E, e_ext`; kinetic energy per electron is
`T00_1 - 1`, per ion `T00_2 - 1836`, field energy `E1^2/2`.

The matching ES PIC runs are in `../tables/` and the manifest (checks J2, J3).

Reading of HHS's swept figures (notebook 10, J3; corrected after `../../review/REVIEW_2.md`, H3).
At v_q/v_th = 1 their electrons gain about 0.05 m_e c² by ω_p t = 1000 and end near 0.09
(~180 thermal energies T0/2); their sentence that the electron energy "is not even changed by a
factor of 2" describes the change across the crossing (+8%, Entity `lz1p0n` also +8%). That run
is reproduced qualitatively, Entity heating about four times more. At v_q/v_th = 0.1 the codes
agree to ω_p t = 3000 and then differ by a factor of about 390 (unexplained). The curves are
taken as published, without the factor 1/2 applied to Fig. 2.
