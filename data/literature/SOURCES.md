# Literature limit curves: dark-photon dark matter (DPDM), cosmology

Downloaded 2026-12-21 from Ciaran O'Hare's AxionLimits repository, pinned to commit
`7d375f4879b32406a239fe48d2615a4bfd9bc0bb` (master, 2026-01-26). All four files were last changed
in commit `ca87fc8241` ("fixing cosmology limits", 2021-04-21). The source list is the repo page
`docs/dp.md`, section "Cosmological/Astrophysical bounds on Dark Photons as Dark Matter (DPDM)".
These files are data only. They have not been executed or modified.

Base URL: `https://raw.githubusercontent.com/cajohare/AxionLimits/7d375f4879b32406a239fe48d2615a4bfd9bc0bb/limit_data/DarkPhoton/`

Columns, as stated in the file headers: mass `m_A'` [eV], kinetic mixing `epsilon` [dimensionless].
Each row is the upper limit on epsilon. Some files are whitespace-delimited and one is
comma-delimited (see the table).

| File | Paper it digitises | Delimiter | Mass span in file | sha256 (first 12) |
|---|---|---|---|---|
| `Cosmology_Arias.txt` | Arias et al. 2012, arXiv:1201.5902 (Fig. "HP"; "CMB distortions" + "N_eff" + "tau_2>1" curves) | whitespace | 3.2e-13 to 7.0e5 eV | d1ea4ae54afa |
| `Cosmology_Witte_homogeneous.txt` | McDermott & Witte 2020, arXiv:1911.05086. Identical to that paper's arXiv ancillary file `DarkPhoton_DM_Constraint_Summary.dat` ("strongest constraint for each dark photon mass"). The file header cites 2003.13698, but `docs/dp.md` and the ancillary-file match point to 1911.05086. | whitespace | 1e-22 to 1e-2 eV | b2c81df54682 |
| `Cosmology_Witte_inhomogeneous.txt` | Witte, Rosauro-Alcaraz, McDermott & Poulin 2020, arXiv:2003.13698. Identical to that paper's ancillary file `DarkPhoton_DM_Constraint_Summary_Inhomogeneous_Combined.dat`. Identical to the homogeneous file for m > 2.8e-10 eV. | whitespace | 1e-22 to 1e-2 eV | e5ba7e527b63 |
| `Cosmology_Caputo_HeII.txt` | Caputo, Liu, Mishra-Sharma, Ruderman 2020, arXiv:2002.05165 (HeII-reionisation IGM heating, inhomogeneous). Post-recombination only; epsilon = 2 is a placeholder outside the constrained range. | comma (`,`) | 1e-17 to 1e-8 eV | 0585badf3c0a |

## Which segment is the pre-recombination FIRAS (mu/y) bound

These segments were read from the curve shapes. A FIRAS-limited segment scales as
epsilon proportional to m^(1/2).

- `Cosmology_Arias.txt`: FIRAS "CMB distortions" for about 9.5e-10 to 1e-4 eV
  (epsilon about 5e-13 to 1.5e-9). N_eff for m above about 1.5e-4 eV. For m below about 4.5e-10 eV,
  the curve is the tau_2>1 / DM-depletion bound. The steep drop at 4.5e-10 to 9.5e-10 eV is the
  digitised edge.
- `Cosmology_Witte_homogeneous.txt`: this is an envelope over all channels. FIRAS (Green's-function
  visibilities) applies for about 1e-9 to 1.5e-4 eV (epsilon about 1.1e-12 to 2e-9). N_eff applies
  above that. Below about 3e-10 eV, Planck/dark-ages energy-injection and Ly-alpha bounds apply.

## Deliberately not downloaded (not DPDM)

`COBEFIRAS*.txt`, `FIRAS.txt`, `FIRAS_homo.txt`, `CMB.txt` in the same folder are
gamma -> A' (CMB photon disappearance, dark photon NOT the dark matter) bounds. Their sources are
Caputo+2020, McDermott & Witte, Chluba, Cyr & Johnson 2409.12115, and Arsenadze+ 2409.12940.
`COBEFIRAS_Cyr.txt` cites 2411.13701, which is an axion paper.
