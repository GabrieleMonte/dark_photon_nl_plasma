"""Published curves against an independent f = 1 pipeline (crude budget and Green's function),
local slopes, and the Landau-Zener probability along the curves."""
import sys

import numpy as np

sys.dont_write_bytecode = True
import cosmo_independent as ci

LIT = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/literature/'
mw = np.loadtxt(LIT + 'Cosmology_Witte_homogeneous.txt', comments='#')
ar = np.loadtxt(LIT + 'Cosmology_Arias.txt', comments='#')


def n_e_of_z(z):
    """Fully ionised H; He++ above z = 6000, He+ for 2500 < z < 6000, neutral He below
    (step approximation of the Saha history); hydrogen x_e = 1 (valid for z >~ 1600)."""
    z = np.asarray(z, dtype=float)
    per = np.where(z > 6000, ci.nH0 + 2*ci.nHe0, np.where(z > 2500, ci.nH0 + ci.nHe0, ci.nH0))
    return per*(1 + z)**3


zs = np.logspace(np.log10(1500), np.log10(6e6), 4000)
ms = ci.omega_p(n_e_of_z(zs))*ci._hbar_


def eps_f1(m, budget='crude', helium=True):
    if helium:
        z = np.interp(np.log(m), np.log(ms), zs)
        n_e = n_e_of_z(z)
    else:
        z = (m/(ci.omega_p(2.503e-7)*ci._hbar_))**(2/3) - 1
        n_e = 2.503e-7*(1 + z)**3
    wp = ci.omega_p(n_e)
    H = ci.H_of_z(z)
    rdm = ci.Oc_h2*ci.rho_c_h2*(1 + z)**3
    rg = ci.rho_g0*(1 + z)**4
    b = 6e-5 if budget == 'crude' else ci.firas_budget(z)
    P1 = np.pi*wp/(3*H)
    return np.sqrt(b*rg/(P1*rdm)), z, P1


def interp_loglog(curve, m):
    return np.exp(np.interp(np.log(m), np.log(curve[:, 0]), np.log(curve[:, 1])))


print(f'{"m[eV]":>9s} {"z_res(He)":>10s} {"z_res(mod)":>10s} | {"MW":>9s} {"slope":>6s} '
      f'{"Arias":>9s} {"slope":>6s} | {"mine crude":>10s} {"mine GF":>9s} | {"crude/MW":>8s} '
      f'{"GF/MW":>6s} {"GF/Arias":>8s} | {"P_LZ@MW":>8s} {"P_LZ@1.33MW":>11s}')
for m in (5e-10, 1e-9, 1.5e-9, 2e-9, 3e-9, 5e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 2e-5,
          3e-5, 5e-5, 7e-5, 1e-4, 1.5e-4, 2e-4):
    e_mw, e_ar = interp_loglog(mw, m), interp_loglog(ar, m)
    s_mw = np.log(interp_loglog(mw, m*1.1)/interp_loglog(mw, m/1.1))/np.log(1.21)
    s_ar = np.log(interp_loglog(ar, m*1.1)/interp_loglog(ar, m/1.1))/np.log(1.21)
    if m < ms[0]:
        print(f'{m:9.1e}  (resonance after z = 1500: hydrogen recombining) MW {e_mw:.2e} slope '
              f'{s_mw:+.2f}  Arias {e_ar:.2e} slope {s_ar:+.2f}')
        continue
    e_c, z, P1 = eps_f1(m, 'crude')
    e_g, _, _ = eps_f1(m, 'gf')
    _, z_mod, _ = eps_f1(m, 'crude', helium=False)
    print(f'{m:9.1e} {z:10.3e} {z_mod:10.3e} | {e_mw:9.2e} {s_mw:+6.2f} {e_ar:9.2e} {s_ar:+6.2f} |'
          f' {e_c:10.2e} {e_g:9.2e} | {e_c/e_mw:8.2f} {e_g/e_mw:6.2f} {e_g/e_ar:8.2f} | '
          f'{P1*e_mw**2:8.1e} {P1*(1.33*e_mw)**2:11.2e}')
