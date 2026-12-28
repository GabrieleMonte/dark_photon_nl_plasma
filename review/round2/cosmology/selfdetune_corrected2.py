"""Remaining redshifts of selfdetune_corrected.py (coarser search; z given on the command
line; 'm1e-9' stands for the resonance redshift of 1e-9 eV in the module's map)."""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe
import qs_own
import selfdetune_corrected as sc

a, f_inf, F0, W = sc.a, sc.f_inf, sc.F0, sc.W
GRID_A = (1501, 3001, 1e12)
f0_A = an.quasi_static_deposit(0.0, window=W, grid=GRID_A)['f']


def R_repo(D, sig):
    return an.quasi_static_deposit(D, sig, window=W, grid=GRID_A)['f']/f0_A


def R_core(D, sig):
    return qs_own.deposit(D, sig, sc.us, sc.gs_core, a, f_inf, W, n_u=300001)['f']/sc.f0_core


arg = sys.argv[1]
z = (1e-9/sc.m_per)**(2/3) - 1 if arg == 'm1e-9' else float(arg)
t = pe.compton_table(f=f_inf, zs=[z])
D0, zeta0 = t['dT_over_T'][0], t['zeta_nl'][0]
theta0 = pe.background(z)[1]/pe.me_c2
sigma0 = 1.25*theta0/zeta0
Frepo = an.self_detuned_factor(D0, zeta0, theta0, window=W, grid=(2001, 3001, 1e8))['F']
print(f'z = {z:.4g}, m = {t["m"][0]:.2e} eV, D0 = {D0:.4g}, R0 = {D0*sigma0:.4g}, '
      f'F repo = {Frepo:.2f}', flush=True)
sC = sc.first_crossing(sc.R_runs, D0, sigma0, 2 - 2*a)
print(f'  (C) runs, power-law continuation: F = {F0*sC:.1f}; R_param = '
      f'{D0*sigma0*sC**(2 - 4*a):.3g}, D_param = {D0*sC**(2 - 2*a):.3g}, realised heating '
      f'D0 s^-2a = {D0*sC**(-2*a):.3g}', flush=True)
sB = sc.first_crossing(R_core, D0, sigma0, 2 - 2*a, ls_max=7.5, n=26)
print(f'  (B) own model, core-only profile: F = {F0*sB:.1f}' if np.isfinite(sB)
      else '  (B) own model, core-only profile: no solution up to s = e^7.5 (F > 2400)',
      flush=True)
sA = sc.first_crossing(R_repo, D0, sigma0, 2 - 2*a, ls_max=7.5, n=26)
print(f'  (A) repository function, clipped profile: F = {F0*sA:.1f}' if np.isfinite(sA)
      else '  (A) repository function, clipped profile: no solution up to s = e^7.5 (F > 2400)',
      flush=True)
